# RNA-seq GEO data ingestion module
# Replaces microarray-based download in server-metaanalysis.R and server-geoaccession.R
#
# Dataset store structure:
#   myMetaValues$dataset_store[[GEOID]] <- list(
#     counts    = matrix (genes x samples, rownames = gene symbols),
#     metadata  = data.frame (samples x covariates),
#     source    = "recount3" | "geo_supp" | "series_matrix",
#     n_genes   = integer,
#     n_samples = integer
#   )
#   myMetaValues$dataset_summary = data.frame summary shown in the Datasets tab

# ---- Utility: auto-convert ENSEMBL IDs to gene symbols ----
# Detects human (ENSG) or mouse (ENSMUSG) IDs, maps via org.*.eg.db,
# and for duplicate mappings keeps the row with the highest mean expression.
map_ensembl_to_symbol <- function(mat) {
  if (is.null(mat) || nrow(mat) == 0) return(mat)
  ids       <- rownames(mat)
  ids_clean <- sub("\\.[0-9]+$", "", ids)   # strip version suffix

  pct_human <- mean(grepl("^ENSG[0-9]",    ids_clean))
  pct_mouse <- mean(grepl("^ENSMUSG[0-9]", ids_clean))

  if (pct_human >= 0.3 && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    orgdb    <- org.Hs.eg.db::org.Hs.eg.db
    organism <- "human"
  } else if (pct_mouse >= 0.3 && requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
    orgdb    <- org.Mm.eg.db::org.Mm.eg.db
    organism <- "mouse"
  } else {
    return(mat)
  }

  symbols <- tryCatch(
    suppressMessages(
      AnnotationDbi::mapIds(orgdb, keys = ids_clean, column = "SYMBOL",
                            keytype = "ENSEMBL", multiVals = "first")
    ),
    error = function(e) NULL
  )
  if (is.null(symbols)) return(mat)

  valid <- !is.na(symbols) & nzchar(symbols)
  mat2  <- mat[valid, , drop = FALSE]
  syms  <- symbols[valid]

  # For duplicate symbols keep the row with the highest mean expression
  if (anyDuplicated(syms)) {
    row_means <- rowMeans(mat2, na.rm = TRUE)
    ord  <- order(row_means, decreasing = TRUE)
    mat2 <- mat2[ord, , drop = FALSE]
    syms <- syms[ord]
    mat2 <- mat2[!duplicated(syms), , drop = FALSE]
    syms <- syms[!duplicated(syms)]
  }

  rownames(mat2) <- syms
  message("[ensembl_map] ", organism, ": ", nrow(mat2), "/", nrow(mat),
          " ENSEMBL IDs mapped to gene symbols")
  mat2
}

# ---- Pre-create recount3 cache dir to suppress BiocFileCache interactive prompt ----
local({
  if (requireNamespace("recount3", quietly = TRUE)) {
    d <- tools::R_user_dir("recount3", which = "cache")
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
})

# ---- Cached recount3 project manifest (one fetch per session) ----
.recount3_projects_cache <- NULL

# ---- Helper: download via recount3 ----
download_recount3 <- function(GEOID) {
  tryCatch({
    if (!requireNamespace("recount3", quietly = TRUE)) return(NULL)
    if (is.null(.recount3_projects_cache)) {
      .recount3_projects_cache <<- recount3::available_projects()
    }
    proj_info <- subset(.recount3_projects_cache,
                        project == GEOID & file_source == "geo")
    if (nrow(proj_info) == 0) return(NULL)

    rse <- recount3::create_rse(proj_info[1, ], type = "gene")
    counts <- SummarizedExperiment::assay(rse, "raw_counts")

    # Use HGNC gene symbols as rownames; drop duplicates and blanks
    gene_names <- SummarizedExperiment::rowData(rse)$gene_name
    if (!is.null(gene_names) && length(gene_names) == nrow(counts)) {
      keep <- !duplicated(gene_names) & nzchar(gene_names) & !is.na(gene_names)
      counts     <- counts[keep, , drop = FALSE]
      rownames(counts) <- gene_names[keep]
    }

    # Trim metadata to useful columns only
    meta <- as.data.frame(SummarizedExperiment::colData(rse))
    useful <- c("external_id", "study", "title",
                grep("^characteristics", colnames(meta), value = TRUE),
                grep("^recount_qc\\.star\\.uniquely_mapped_reads_%",
                     colnames(meta), value = TRUE))
    useful <- intersect(useful, colnames(meta))
    if (length(useful) == 0) useful <- seq_len(min(10, ncol(meta)))
    meta <- meta[, useful, drop = FALSE]

    list(counts = counts, metadata = meta, source = "recount3")
  }, error = function(e) {
    message("[recount3] ", GEOID, ": ", conditionMessage(e))
    NULL
  })
}

# ---- Helper: keep only columns that match known sample titles ----
# Applied after ANY successful parse to strip statistical columns (pvalue,
# padj, logFC) that appear alongside expression values in processed GEO files.
filter_to_samples <- function(counts, sample_titles) {
  if (is.null(sample_titles) || length(sample_titles) < 2 || is.null(counts)) return(counts)
  col_names <- colnames(counts)
  # Strategy 1: exact match
  matched <- intersect(col_names, sample_titles)
  # Strategy 2: column name is a substring of a sample title
  #   e.g. "mock_1" found inside "KYSE450 mock_1"
  if (length(matched) < 2) {
    matched <- col_names[vapply(col_names, function(col) {
      nchar(col) >= 3 && any(grepl(col, sample_titles, fixed = TRUE))
    }, logical(1))]
  }
  if (length(matched) >= 2 && length(matched) < ncol(counts)) {
    message("[filter] Keeping ", length(matched), " of ", ncol(counts),
            " columns matching sample titles: ", paste(head(matched, 6), collapse = ", "))
    counts <- counts[, matched, drop = FALSE]
  }
  counts
}

# ---- Helper: parse Excel supplementary count file ----
# Tries every sheet in the workbook. Sheet selection priority:
#   1. First sheet where ≥2 columns match sample_titles (exact or grepl substring)
#   2. Sheet with the most numeric columns (≥2 numeric, ≥50 rows)
# Within the chosen sheet, non-sample columns (pvalue, padj, logFC …) are
# excluded by forcing them to character before numeric detection.
parse_excel_counts <- function(fp, sample_titles = NULL) {
  bn <- basename(fp)
  tryCatch({
    if (!requireNamespace("readxl", quietly = TRUE)) {
      message("[excel] ", bn, ": readxl not installed — run: install.packages('readxl')")
      return(NULL)
    }

    # Decompress if gzipped Excel
    read_path <- fp
    if (grepl("\\.gz$", fp, ignore.case = TRUE)) {
      ext     <- sub("\\.gz$", "", bn, ignore.case = TRUE)
      tmp     <- tempfile(fileext = paste0(".", tools::file_ext(ext)))
      on.exit(unlink(tmp), add = TRUE)
      con_in  <- gzfile(fp, "rb")
      con_out <- file(tmp, "wb")
      writeBin(readBin(con_in, "raw", n = 100e6), con_out)
      close(con_in); close(con_out)
      read_path <- tmp
      message("[excel] ", bn, ": decompressed to ", tmp)
    }

    # Enumerate sheets
    sheet_names <- tryCatch(readxl::excel_sheets(read_path), error = function(e) "Sheet1")
    message("[excel] ", bn, ": sheets — ", paste(sheet_names, collapse = ", "))

    # ── Score each sheet: prefer title match, then most numeric columns ────
    match_sample_cols <- function(col_names) {
      if (is.null(sample_titles) || length(sample_titles) < 2) return(character(0))
      matched <- intersect(col_names, sample_titles)
      if (length(matched) < 2)
        matched <- col_names[vapply(col_names, function(col)
          nchar(col) >= 3 && any(grepl(col, sample_titles, fixed = TRUE)),
          logical(1))]
      matched
    }

    best_sheet      <- sheet_names[1]
    best_matched    <- character(0)
    best_num_cols   <- -1L
    title_match_found <- FALSE

    for (sn in sheet_names) {
      dt_peek <- tryCatch(
        as.data.frame(readxl::read_excel(read_path, sheet = sn),
                      stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (is.null(dt_peek) || nrow(dt_peek) < 50 || ncol(dt_peek) < 2) next

      matched <- match_sample_cols(colnames(dt_peek))
      if (length(matched) >= 2) {
        message("[excel] ", bn, ": sheet '", sn, "' has ", length(matched),
                " sample-title matches — selected")
        best_sheet       <- sn
        best_matched     <- matched
        title_match_found <- TRUE
        break
      }

      # Count numeric cols as fallback score
      n_num <- sum(vapply(dt_peek, is.numeric, logical(1)))
      if (!title_match_found && n_num > best_num_cols) {
        best_num_cols <- n_num
        best_sheet    <- sn
      }
    }

    if (!title_match_found)
      message("[excel] ", bn, ": no title-match sheet found; using '", best_sheet,
              "' (most numeric cols: ", best_num_cols, ")")

    # ── Read the chosen sheet ─────────────────────────────────────────────
    dt <- as.data.frame(readxl::read_excel(read_path, sheet = best_sheet),
                        stringsAsFactors = FALSE)
    message("[excel] ", bn, " [sheet '", best_sheet, "']: ",
            nrow(dt), " rows x ", ncol(dt), " cols; ",
            "col names: ", paste(head(colnames(dt), 8), collapse = ", "))

    if (ncol(dt) < 2 || nrow(dt) < 50) {
      message("[excel] ", bn, ": too few rows/cols — skipping")
      return(NULL)
    }

    # ── Identify sample columns ──────────────────────────────────────────
    matched_sample_cols <- NULL

    if (length(best_matched) >= 2) {
      matched_sample_cols <- best_matched
      for (col in best_matched)
        dt[[col]] <- suppressWarnings(as.numeric(as.character(dt[[col]])))
      for (col in setdiff(colnames(dt), best_matched))
        dt[[col]] <- as.character(dt[[col]])
      message("[excel] ", bn, ": ", length(best_matched),
              " sample columns via series matrix titles: ",
              paste(head(best_matched, 6), collapse = ", "))
    } else if (!is.null(sample_titles) && length(sample_titles) >= 2) {
      # Sheet selected by numeric-col count — try title matching again on it
      matched <- match_sample_cols(colnames(dt))
      if (length(matched) >= 2) {
        matched_sample_cols <- matched
        for (col in matched)
          dt[[col]] <- suppressWarnings(as.numeric(as.character(dt[[col]])))
        for (col in setdiff(colnames(dt), matched))
          dt[[col]] <- as.character(dt[[col]])
        message("[excel] ", bn, ": ", length(matched),
                " sample columns via series matrix titles: ",
                paste(head(matched, 6), collapse = ", "))
      }
    }

    if (is.null(matched_sample_cols)) {
      # Generic coercion — columns where >50% of values are finite numbers
      for (j in seq_len(ncol(dt))) {
        if (is.character(dt[[j]])) {
          trial <- suppressWarnings(as.numeric(dt[[j]]))
          if (mean(is.finite(trial), na.rm = TRUE) > 0.5)
            dt[[j]] <- trial
        }
      }
    }

    # ── Build count matrix ───────────────────────────────────────────────
    num_cols  <- which(vapply(dt, is.numeric, logical(1)))
    char_cols <- setdiff(seq_len(ncol(dt)), num_cols)
    message("[excel] ", bn, ": ", length(num_cols), " numeric cols, ",
            length(char_cols), " character cols")
    if (length(num_cols) < 2) {
      message("[excel] ", bn, ": fewer than 2 numeric columns — skipping")
      return(NULL)
    }

    sym_pat <- "^(hgnc_symbol|gene_symbol|gene\\.symbol|symbol|genesymbol|gene_name|gene\\.name|genename|gene name|gene)$"
    sym_idx <- which(grepl(sym_pat, colnames(dt), ignore.case = TRUE))
    if (length(sym_idx) == 0 && length(char_cols) > 0) {
      name_pat <- "^(gene.?name|gene.?symbol|name|symbol)$"
      name_hit <- which(grepl(name_pat, colnames(dt)[char_cols], ignore.case = TRUE))
      sym_idx  <- if (length(name_hit) > 0) char_cols[name_hit[1]] else char_cols[1]
    }
    if (length(sym_idx) == 0) {
      message("[excel] ", bn, ": no gene ID column found — skipping")
      return(NULL)
    }
    message("[excel] ", bn, ": using '", colnames(dt)[sym_idx[1]], "' as gene IDs")

    id_vals <- as.character(dt[[ sym_idx[1] ]])
    valid   <- nzchar(id_vals) & !is.na(id_vals) & id_vals != "NA"
    id_vals <- id_vals[valid]
    mat     <- as.matrix(dt[valid, num_cols, drop = FALSE])
    rownames(mat) <- make.unique(id_vals)
    mat <- mat[!grepl("^__", rownames(mat)), , drop = FALSE]

    if (nrow(mat) < 50) {
      message("[excel] ", bn, ": fewer than 50 valid gene rows — skipping")
      return(NULL)
    }
    storage.mode(mat) <- "double"
    pct <- mean(is.finite(mat))
    if (pct < 0.1) {
      message("[excel] ", bn, ": only ", round(pct*100), "% finite values — skipping")
      return(NULL)
    }

    message("[excel] ", bn, ": SUCCESS — ", nrow(mat), " genes x ", ncol(mat), " samples")
    mat
  }, error = function(e) {
    message("[excel] ", bn, ": ERROR — ", conditionMessage(e))
    NULL
  })
}

# ---- Helper: download supplementary count file from GEO ----
download_geo_supp <- function(GEOID, destdir = tempdir()) {
  tryCatch({
    dir.create(file.path(destdir, GEOID), recursive = TRUE, showWarnings = FALSE)
    supp <- GEOquery::getGEOSuppFiles(GEOID, makeDirectory = TRUE, baseDir = destdir)
    if (is.null(supp) || nrow(supp) == 0) return(NULL)

    all_file_paths <- trimws(rownames(supp))

    # Separate tar and Excel archives (handled by their own parsers)
    tar_paths   <- all_file_paths[grepl("\\.tar(\\.gz)?$|\\.tar$", all_file_paths, ignore.case = TRUE)]
    excel_paths <- all_file_paths[grepl("\\.(xlsx|xls)(\\.gz)?$",  all_file_paths, ignore.case = TRUE)]

    message("[geo_supp] ", GEOID, ": found files: ", paste(basename(all_file_paths), collapse=", "),
            " | excel=", length(excel_paths), " tar=", length(tar_paths))

    # ── Fetch series matrix once — used for sample-title matching + metadata ──
    series_geo <- tryCatch({
      GEOquery::getGEO(GEO = GEOID, GSEMatrix = TRUE, getGPL = FALSE, destdir = destdir)
    }, error = function(e) NULL)
    series_meta   <- if (!is.null(series_geo) && length(series_geo) > 0)
                       tryCatch(Biobase::pData(series_geo[[1]]), error = function(e) NULL)
                     else NULL
    # Extract !Sample_title values — these typically match Excel column headers
    sample_titles <- if (!is.null(series_meta) && "title" %in% colnames(series_meta))
                       trimws(as.character(series_meta$title))
                     else NULL
    if (!is.null(sample_titles))
      message("[geo_supp] ", GEOID, ": sample titles from series matrix: ",
              paste(head(sample_titles, 6), collapse=", "))

    # ── Try Excel files first — authors often deposit a clean matrix here ──
    if (length(excel_paths) > 0 && !requireNamespace("readxl", quietly = TRUE)) {
      message("[geo_supp] ", GEOID, ": Excel file(s) found but 'readxl' is not installed. ",
              "Run: install.packages('readxl')  then restart the app.")
    }
    for (fp in excel_paths) {
      counts <- parse_excel_counts(fp, sample_titles = sample_titles)
      if (!is.null(counts)) {
        counts <- map_ensembl_to_symbol(counts)
        return(list(counts = counts, metadata = series_meta, source = "geo_excel"))
      }
    }

    # Skip raw reads and other unreadable formats (tar + excel handled above)
    skip_pat  <- "\\.(fastq|bam|sam|sra|cram|bed|bigwig|bw|cel|xlsx|xls|tar)(\\.gz)?$"
    file_paths <- all_file_paths
    all_files  <- basename(file_paths)
    file_paths <- file_paths[!grepl(skip_pat, file_paths, ignore.case = TRUE)]
    if (length(file_paths) == 0 && length(tar_paths) == 0) {
      if (length(excel_paths) == 0)
        message("[geo_supp] ", GEOID, ": no parseable supplementary files: ",
                paste(all_files, collapse = ", "))
      else
        message("[geo_supp] ", GEOID, ": only Excel file(s) found and parsing failed — ",
                "ensure readxl is installed and restart the app")
      return(NULL)
    }

    # Prioritise files whose names suggest count matrices
    count_pat <- "count|raw|matrix|expr|htseq|featurecount"
    priority  <- grepl(count_pat, basename(file_paths), ignore.case = TRUE)
    file_paths <- c(file_paths[priority], file_paths[!priority])

    for (fp in head(file_paths, 4)) {
      counts <- tryCatch({
        # -------------------------------------------------------------------
        # Detect leading comment lines (featureCounts emits "# Program:...")
        # -------------------------------------------------------------------
        n_skip <- tryCatch({
          con <- if (grepl("\\.gz$", fp, ignore.case = TRUE)) gzfile(fp) else file(fp, "r")
          on.exit(try(close(con), silent = TRUE), add = TRUE)
          peek <- readLines(con, n = 30, warn = FALSE)
          sum(grepl("^[#!]", peek))
        }, error = function(e) 0L)

        # -------------------------------------------------------------------
        # Parse with fread; if column names are all auto-generated (V1, V2 …)
        # it means the comment line was used as header and the real header row
        # became data. Retry with one extra skip line.
        # -------------------------------------------------------------------
        fread_args <- list(header = TRUE, sep = "auto", data.table = FALSE,
                           check.names = FALSE, showProgress = FALSE, fill = TRUE)

        dt <- do.call(data.table::fread, c(list(file = fp, skip = n_skip), fread_args))

        # Auto-generated V<n> names signal the real header was missed
        if (all(grepl("^V[0-9]+$", colnames(dt)))) {
          message("[geo_supp] ", basename(fp),
                  ": auto-column names detected (comment line used as header), retrying with skip=", n_skip + 1L)
          dt <- do.call(data.table::fread,
                        c(list(file = fp, skip = n_skip + 1L), fread_args))
        }

        # Non-comment title row detection: first data row looks like column headers
        # (e.g. "Geneid" in col 1 means row 1 was a plain-text title, not a gene ID)
        header_keywords <- "^(geneid|gene_id|gene|id|feature|probe|transcript|ensembl|symbol|gene_name|row\\.names)$"
        if (nrow(dt) > 0 && grepl(header_keywords, as.character(dt[1, 1]), ignore.case = TRUE)) {
          message("[geo_supp] ", basename(fp), ": title row detected in data, retrying with skip=", n_skip + 1L)
          dt <- do.call(data.table::fread, c(list(file = fp, skip = n_skip + 1L), fread_args))
        }

        # Drop empty/whitespace-only column names (artifact of trailing commas)
        empty_cols <- !nzchar(trimws(colnames(dt)))
        if (any(empty_cols)) dt <- dt[, !empty_cols, drop = FALSE]

        if (ncol(dt) < 2 || nrow(dt) < 2) return(NULL)

        # Drop featureCounts annotation columns (Chr, Start, End, Strand, Length)
        annot_pat <- "^(chr|chrom|chromosome|start|end|strand|length|width|exonid)$"
        drop_cols <- grepl(annot_pat, colnames(dt), ignore.case = TRUE)
        dt <- dt[, !drop_cols, drop = FALSE]
        if (ncol(dt) < 2) return(NULL)

        # Drop HTSeq summary rows (__no_feature, __ambiguous, etc.)
        id_vals <- as.character(dt[[1]])
        dt <- dt[!grepl("^__", id_vals), , drop = FALSE]
        if (nrow(dt) < 100) return(NULL)

        # Prefer gene symbol column as row IDs (required for module analysis)
        # Falls back to first column (ENSG IDs) when no symbol column is present
        sym_pat <- "^(hgnc_symbol|gene_symbol|gene\\.symbol|symbol|genesymbol|gene_name|gene\\.name|genename)$"
        sym_idx <- which(grepl(sym_pat, colnames(dt), ignore.case = TRUE))
        if (length(sym_idx) > 0) {
          sym_vals <- as.character(dt[[sym_idx[1]]])
          valid_sym <- nzchar(sym_vals) & !is.na(sym_vals) & sym_vals != "NA"
          if (sum(valid_sym) > 100) {
            dt      <- dt[valid_sym, , drop = FALSE]
            id_vals <- sym_vals[valid_sym]
            message("[geo_supp] ", basename(fp),
                    ": using '", colnames(dt)[sym_idx[1]], "' as row IDs (", sum(valid_sym), " genes)")
          } else {
            id_vals <- as.character(dt[[1]])
          }
        } else {
          id_vals <- as.character(dt[[1]])
        }

        # Numeric columns after the gene-ID column are the sample counts.
        # Exclude auto-named V[0-9]+ columns (trailing-comma artifacts).
        num_cols <- which(vapply(dt[-1], is.numeric, logical(1))) + 1L
        num_cols <- num_cols[!grepl("^V[0-9]+$", colnames(dt)[num_cols])]
        if (length(num_cols) == 0) {
          message("[geo_supp] ", basename(fp), ": no numeric columns found — file may still be mis-parsed")
          return(NULL)
        }

        mat <- as.matrix(dt[, num_cols, drop = FALSE])
        rownames(mat) <- make.unique(id_vals)

        # featureCounts stores full BAM paths as column headers; keep only the
        # filename stem so sample names are readable (e.g. "SRR12345" not "/path/SRR12345.bam")
        colnames(mat) <- make.unique(
          tools::file_path_sans_ext(basename(colnames(mat)))
        )

        storage.mode(mat) <- "double"

        # Sanity check: reject if >90% of values are NA (likely a parsing failure)
        pct_finite <- mean(is.finite(mat))
        if (pct_finite < 0.1) {
          message("[geo_supp] ", basename(fp), ": only ", round(pct_finite * 100),
                  "% finite values after parsing — skipping")
          return(NULL)
        }

        mat
      }, error = function(e) {
        message("[geo_supp] ", basename(fp), ": ", conditionMessage(e))
        NULL
      })

      if (!is.null(counts)) {
        counts <- filter_to_samples(counts, sample_titles)
        meta <- tryCatch({
          geo  <- GEOquery::getGEO(GEO = GEOID, GSEMatrix = TRUE,
                                    getGPL = FALSE, destdir = destdir)
          Biobase::pData(geo[[1]])
        }, error = function(e) NULL)
        return(list(counts = counts, metadata = meta, source = "geo_supp"))
      }
    }
    # --- Tar archive fallback: extract and aggregate per-sample count files ---
    for (tar_fp in tar_paths) {
      message("[geo_supp] ", GEOID, ": trying tar archive: ", basename(tar_fp))
      counts <- parse_tar_counts(tar_fp)
      if (!is.null(counts)) {
        counts <- filter_to_samples(counts, sample_titles)
        meta <- tryCatch({
          geo  <- GEOquery::getGEO(GEO = GEOID, GSEMatrix = TRUE,
                                    getGPL = FALSE, destdir = destdir)
          Biobase::pData(geo[[1]])
        }, error = function(e) NULL)
        return(list(counts = counts, metadata = meta, source = "geo_tar"))
      }
    }

    message("[geo_supp] ", GEOID, ": tried ", length(head(file_paths, 4)),
            " file(s) and ", length(tar_paths), " tar archive(s), none yielded a valid count matrix")
    NULL
  }, error = function(e) {
    message("[geo_supp] ", GEOID, ": ", conditionMessage(e))
    NULL
  })
}

# ---- Helper: extract tar archive and aggregate per-sample count files ----
# Handles RSEM (.genes.results), Salmon (quant.sf), kallisto (abundance.tsv),
# HTSeq (.count/.counts), and generic 2-column gene/count text files.
parse_tar_counts <- function(tar_fp) {
  tryCatch({
    extract_dir <- paste0(tools::file_path_sans_ext(tar_fp), "_extracted")
    dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
    untar(tar_fp, exdir = extract_dir)

    # Find all files recursively; prioritise known count file patterns
    all_files <- list.files(extract_dir, recursive = TRUE, full.names = TRUE)
    if (length(all_files) == 0) return(NULL)

    count_pat  <- "genes\\.results|quant\\.sf|abundance\\.tsv|\\.count$|\\.counts$|htseq|featurecount|ReadsPerGene"
    skip_inner <- "\\.(bam|sam|fastq|sra|bigwig|bw|bed)(\\.gz)?$"
    count_files <- all_files[grepl(count_pat, all_files, ignore.case = TRUE) &
                              !grepl(skip_inner, all_files, ignore.case = TRUE)]
    if (length(count_files) == 0)
      count_files <- all_files[!grepl(skip_inner, all_files, ignore.case = TRUE)]
    if (length(count_files) == 0) return(NULL)

    # Peek at first file to detect format
    peek <- tryCatch(
      data.table::fread(count_files[1], nrows = 3, header = TRUE,
                        data.table = FALSE, showProgress = FALSE),
      error = function(e) NULL
    )
    if (is.null(peek)) return(NULL)

    cn <- colnames(peek)

    # Detect format: choose id and count columns
    if ("expected_count" %in% cn && "gene_id" %in% cn) {
      # RSEM genes.results
      id_col  <- "gene_id"
      cnt_col <- "expected_count"
    } else if ("NumReads" %in% cn && "Name" %in% cn) {
      # Salmon quant.sf (gene-level)
      id_col  <- "Name"
      cnt_col <- "NumReads"
    } else if ("est_counts" %in% cn) {
      # kallisto abundance.tsv
      id_col  <- "target_id"
      cnt_col <- "est_counts"
    } else if (length(cn) >= 2) {
      # Generic 2-column: first col = gene ID, second = count
      id_col  <- cn[1]
      cnt_col <- cn[2]
    } else {
      return(NULL)
    }

    message("[tar] format detected: id='", id_col, "' count='", cnt_col,
            "' across ", length(count_files), " files")

    # Read all per-sample files and build matrix
    sample_mats <- lapply(count_files, function(fp) {
      tryCatch({
        dt <- data.table::fread(fp, header = TRUE, data.table = FALSE,
                                showProgress = FALSE, fill = TRUE)
        if (!cnt_col %in% colnames(dt)) return(NULL)
        # Drop HTSeq summary lines (__no_feature etc.)
        dt <- dt[!grepl("^__", as.character(dt[[id_col]])), , drop = FALSE]
        vals <- round(as.numeric(dt[[cnt_col]]))
        names(vals) <- as.character(dt[[id_col]])
        vals
      }, error = function(e) NULL)
    })

    sample_mats <- Filter(Negate(is.null), sample_mats)
    if (length(sample_mats) < 2) return(NULL)

    all_genes <- Reduce(intersect, lapply(sample_mats, names))
    if (length(all_genes) < 100) return(NULL)

    mat <- do.call(cbind, lapply(sample_mats, function(x) x[all_genes]))
    rownames(mat) <- all_genes

    # Sample names: file stem up to first dot (e.g. GSM8643254_NGSRS1014)
    colnames(mat) <- make.unique(sub("\\..*$", "", basename(count_files[seq_along(sample_mats)])))

    storage.mode(mat) <- "double"
    pct_finite <- mean(is.finite(mat))
    if (pct_finite < 0.1) return(NULL)

    mat
  }, error = function(e) {
    message("[tar] ", basename(tar_fp), ": ", conditionMessage(e))
    NULL
  })
}

# ---- Helper: GEO Series Matrix fallback ----
download_series_matrix <- function(GEOID, destdir = tempdir()) {
  tryCatch({
    geo  <- GEOquery::getGEO(GEO = GEOID, GSEMatrix = TRUE,
                              getGPL = FALSE, destdir = destdir)
    if (length(geo) == 0) return(NULL)
    mat   <- Biobase::exprs(geo[[1]])
    pheno <- Biobase::pData(geo[[1]])
    if (nrow(mat) == 0) {
      # Normal for RNA-seq GEO submissions: count data lives in supplementary
      # files, not in the Series Matrix. Series Matrix only carries microarray
      # intensity values or pre-processed signal.
      message("[series_matrix] ", GEOID,
              ": expression matrix empty — RNA-seq counts are not stored in ",
              "Series Matrix format; they must come from supplementary files.")
      return(NULL)
    }
    # Warn if data looks non-count (many non-integers)
    is_counts <- mean(mat == floor(mat), na.rm = TRUE) > 0.95
    if (!is_counts) {
      message("[series_matrix] ", GEOID,
              ": data does not look like integer counts — may be normalized")
    }
    list(counts = mat, metadata = pheno, source = "series_matrix")
  }, error = function(e) {
    message("[series_matrix] ", GEOID, ": ", conditionMessage(e))
    NULL
  })
}

# ---- Store a downloaded dataset and update reactive state ----
store_dataset <- function(GEOID, result) {
  # Auto-convert ENSEMBL IDs to gene symbols so all datasets share a common ID space
  result$counts <- map_ensembl_to_symbol(result$counts)

  result$n_genes   <- nrow(result$counts)
  result$n_samples <- ncol(result$counts)

  # Assign batch index: 1 for first dataset, 2 for second, etc.
  result$batch <- no.of.datasets() + 1L
  no.of.datasets(no.of.datasets() + 1L)

  myMetaValues$dataset_store[[GEOID]] <- result

  new_row <- data.frame(
    Accession = GEOID,
    Samples   = result$n_samples,
    Genes     = result$n_genes,
    Source    = result$source,
    Batch     = result$batch,
    stringsAsFactors = FALSE
  )
  if (is.null(myMetaValues$dataset_summary)) {
    myMetaValues$dataset_summary <- new_row
  } else {
    myMetaValues$dataset_summary <- rbind(myMetaValues$dataset_summary, new_row)
  }

  # Expose to existing plot / sample-info view tabs
  myMetaValues$exprs_mat   <- result$counts
  myMetaValues$sample.info <- result$metadata
  myMetaValues$analyze     <- GEOID
  myMetaValues$hist        <- result$counts
  myMetaValues$flag        <- result$source
}

# ---- eutils search: RNA-seq GSE studies from NCBI GEO (always current) ----
# Uses NCBI E-utilities esearch + esummary. No local database needed.
# Optional: set NCBI_API_KEY env var to raise rate limit from 3 to 10 req/sec.
search_geo_rnaseq <- function(search_term, retmax = 500) {
  api_key   <- Sys.getenv("NCBI_API_KEY", unset = "")
  key_param <- if (nzchar(api_key)) paste0("&api_key=", api_key) else ""

  # DataType filter restricts to RNA-seq; ETYP=GSE restricts to Series entries
  rnaseq_filter <- '"Expression profiling by high throughput sequencing"[DataType] AND GSE[ETYP]'
  term <- if (nzchar(trimws(search_term))) {
    paste0(trimws(search_term), '[All Fields] AND ', rnaseq_filter)
  } else {
    rnaseq_filter
  }

  # Step 1: esearch — get UIDs and post to history server
  search_url <- paste0(
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?",
    "db=gds&retmode=json&usehistory=y",
    "&retmax=", retmax,
    "&term=", utils::URLencode(term, reserved = TRUE),
    key_param
  )

  search_res <- tryCatch({
    r <- httr::GET(search_url, httr::timeout(30))
    httr::content(r, as = "parsed", type = "application/json")
  }, error = function(e) { message("[eutils esearch] ", conditionMessage(e)); NULL })

  if (is.null(search_res)) return(NULL)

  total <- as.integer(search_res$esearchresult$count)
  ids   <- unlist(search_res$esearchresult$idlist)
  if (length(ids) == 0) return(data.frame())

  webenv    <- search_res$esearchresult$webenv
  query_key <- search_res$esearchresult$querykey

  # Step 2: esummary — fetch document summaries using history
  summ_url <- paste0(
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?",
    "db=gds&retmode=json",
    "&query_key=", query_key,
    "&WebEnv=",    webenv,
    "&retmax=",    retmax,
    key_param
  )

  summ_res <- tryCatch({
    r <- httr::GET(summ_url, httr::timeout(60))
    httr::content(r, as = "parsed", type = "application/json")
  }, error = function(e) { message("[eutils esummary] ", conditionMessage(e)); NULL })

  if (is.null(summ_res)) return(NULL)

  result_map <- summ_res$result
  uids       <- unlist(result_map$uids)
  if (length(uids) == 0) return(data.frame())

  rows <- lapply(uids, function(uid) {
    item <- result_map[[as.character(uid)]]
    list(
      `GEO Accession` = item$accession %||% "",
      Title           = item$title     %||% "",
      Samples         = if (!is.null(item$n_samples)) as.integer(item$n_samples) else NA_integer_,
      Organism        = item$taxon     %||% "",
      Summary         = substr(item$summary %||% "", 1, 250)
    )
  })

  df <- do.call(rbind.data.frame, c(rows, stringsAsFactors = FALSE,
                                    make.row.names = FALSE))
  attr(df, "total_hits") <- total
  df
}

# Null-coalescing helper
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b

# ---- GEO keyword search (eutils) ----
observeEvent(input$searchgeo, ignoreInit = TRUE, {
  search_term <- trimws(input$search)
  if (!nzchar(search_term)) {
    sendSweetAlert(session, title = "Enter a keyword",
                   text = "Type a search term (e.g. 'diabetic nephropathy') then click Search GEO.",
                   type = "info")
    return(NULL)
  }

  withProgress(message = "Searching GEO (RNA-seq only)...", value = 0.5, {
    df <- search_geo_rnaseq(search_term)
    shiny::setProgress(1)
    if (is.null(df)) {
      sendSweetAlert(session, title = "Search failed",
                     text = "Could not reach NCBI. Check your internet connection.",
                     type = "error")
      return(NULL)
    }
    if (nrow(df) == 0) {
      sendSweetAlert(session, title = "No results",
                     text = paste0("No RNA-seq datasets found for '", search_term, "'."),
                     type = "warning")
      myMetaValues$geo <- data.frame()
      return(NULL)
    }
    total <- attr(df, "total_hits")
    myMetaValues$geo <- df
    if (!is.null(total) && total > nrow(df)) {
      sendSweetAlert(session, title = paste0(nrow(df), " of ", total, " results shown"),
                     text = "Refine your keyword to narrow results.",
                     type = "info")
    }
  })
})

observeEvent(input$reset, ignoreInit = TRUE, {
  myMetaValues$geo <- data.frame()
})

# ---- Download dataset selected from the search results table ----
observeEvent(input$analyzeSelected, ignoreInit = TRUE, {
  if (is.null(input$tbl.searchlist_rows_selected)) {
    sendSweetAlert(session, title = "No dataset selected",
                   text = "Click a row in the search table first.", type = "error")
    return(NULL)
  }

  GEOID <- myMetaValues$geo[input$tbl.searchlist_rows_selected[1], 1]

  if (GEOID %in% names(myMetaValues$dataset_store)) {
    sendSweetAlert(session, title = "Already loaded",
                   text = paste0(GEOID, " is already in the dataset store."),
                   type = "warning")
    return(NULL)
  }

  withProgress(message = paste("Downloading", GEOID), value = 0, {
    shiny::setProgress(0.15, detail = "Trying recount3 (uniformly processed counts)...")
    result <- download_recount3(GEOID)

    if (is.null(result)) {
      shiny::setProgress(0.45, detail = "Trying GEO supplementary count files...")
      result <- download_geo_supp(GEOID, tempdir())
    }

    if (is.null(result)) {
      shiny::setProgress(0.75, detail = "Falling back to GEO Series Matrix...")
      result <- download_series_matrix(GEOID, tempdir())
    }

    if (is.null(result)) {
      sendSweetAlert(session, title = "Download failed",
                     text = paste0(
                       GEOID, " — expression counts could not be retrieved automatically. ",
                       "Some datasets store counts in non-standard formats (e.g. Excel files, ",
                       "multi-file archives, or counts embedded in unusual layouts) that cannot ",
                       "be parsed reliably. Options: (1) select a different dataset from the ",
                       "search results, or (2) download the count matrix from GEO manually, ",
                       "format it as a plain text/CSV file with genes as rows and samples as ",
                       "columns, then upload it via the Data Matrix tab."
                     ),
                     type = "error")
      return(NULL)
    }

    shiny::setProgress(0.9, detail = "Storing dataset...")
    store_dataset(GEOID, result)
    shiny::setProgress(1)

    sendSweetAlert(
      session, title = "Dataset loaded",
      text  = paste0(GEOID, " added via ", result$source, ". ",
                     ncol(result$counts), " samples, ",
                     nrow(result$counts), " genes."),
      type  = "success"
    )
  })
})

# ---- Download by direct accession input ----
observeEvent(input$search_geoaccession, ignoreInit = TRUE, {
  GEOID <- trimws(toupper(input$search_geoaccession))
  if (nchar(GEOID) == 0) return(NULL)

  if (GEOID %in% names(myMetaValues$dataset_store)) {
    sendSweetAlert(session, title = "Already loaded",
                   text = paste0(GEOID, " is already in the dataset store."),
                   type = "warning")
    return(NULL)
  }

  withProgress(message = paste("Downloading", GEOID), value = 0, {
    shiny::setProgress(0.15, detail = "Trying recount3...")
    result <- download_recount3(GEOID)
    if (is.null(result)) {
      shiny::setProgress(0.45, detail = "Trying GEO supplementary files...")
      result <- download_geo_supp(GEOID, tempdir())
    }
    if (is.null(result)) {
      shiny::setProgress(0.75, detail = "Trying Series Matrix...")
      result <- download_series_matrix(GEOID, tempdir())
    }

    if (is.null(result)) {
      sendSweetAlert(session, title = "Download failed",
                     text = paste0(
                       GEOID, " — expression counts could not be retrieved automatically. ",
                       "Some datasets store counts in non-standard formats (e.g. Excel files, ",
                       "multi-file archives, or counts embedded in unusual layouts) that cannot ",
                       "be parsed reliably. Options: (1) select a different dataset from the ",
                       "search results, or (2) download the count matrix from GEO manually, ",
                       "format it as a plain text/CSV file with genes as rows and samples as ",
                       "columns, then upload it via the Data Matrix tab."
                     ),
                     type = "error")
      return(NULL)
    }

    shiny::setProgress(0.9, detail = "Storing dataset...")
    store_dataset(GEOID, result)
    shiny::setProgress(1)

    sendSweetAlert(
      session, title = "Dataset loaded",
      text  = paste0(GEOID, " added via ", result$source, ". ",
                     ncol(result$counts), " samples, ",
                     nrow(result$counts), " genes."),
      type  = "success"
    )
  })
})

# ---- Remove a dataset from the store ----
observeEvent(input$removeDataset, ignoreInit = TRUE, {
  sel <- input$tbl.loaded_datasets_rows_selected
  if (is.null(sel) || is.null(myMetaValues$dataset_summary)) return(NULL)
  to_remove <- myMetaValues$dataset_summary[sel[1], "Accession"]
  myMetaValues$dataset_store[[to_remove]] <- NULL
  myMetaValues$dataset_summary <- myMetaValues$dataset_summary[
    myMetaValues$dataset_summary$Accession != to_remove, , drop = FALSE
  ]
})

# ---- Switch active dataset when user clicks a row in the store table ----
observeEvent(input$tbl.loaded_datasets_rows_selected, ignoreInit = TRUE, {
  sel <- input$tbl.loaded_datasets_rows_selected
  if (is.null(sel) || is.null(myMetaValues$dataset_summary)) return(NULL)
  GEOID <- myMetaValues$dataset_summary[sel[1], "Accession"]
  ds    <- myMetaValues$dataset_store[[GEOID]]
  if (!is.null(ds)) {
    myMetaValues$exprs_mat   <- ds$counts
    myMetaValues$sample.info <- ds$metadata
    myMetaValues$analyze     <- GEOID
    myMetaValues$hist        <- ds$counts
    myMetaValues$flag        <- ds$source
  }
})

# ---- Upload custom sample info (lets users simplify group names for DEG) ----
observeEvent(input$upload_sampleinfo, ignoreInit = TRUE, {
  f <- input$upload_sampleinfo
  if (is.null(f)) return(NULL)

  meta <- tryCatch({
    # fread auto-detects tab vs comma; works on both .txt and .csv
    df <- data.table::fread(f$datapath, header = TRUE, data.table = FALSE,
                             check.names = FALSE, showProgress = FALSE)
    if (nrow(df) == 0 || ncol(df) < 2) {
      sendSweetAlert(session, title = "File appears empty",
                     text = "The uploaded file has fewer than 2 columns or no rows.",
                     type = "error")
      return(NULL)
    }

    # First column is always the sample-ID column (row names)
    rownames(df) <- make.unique(as.character(df[[1]]))
    df <- df[, -1, drop = FALSE]

    # Validate / align against expression matrix if one is loaded
    if (!is.null(myMetaValues$exprs_mat)) {
      expr_samples <- colnames(myMetaValues$exprs_mat)
      n_matched    <- sum(rownames(df) %in% expr_samples)

      if (n_matched == 0) {
        # GEO metadata uses GSM IDs; expression matrix uses SRR/file-stem IDs.
        # If sample counts match, align positionally and warn.
        if (nrow(df) == length(expr_samples)) {
          rownames(df) <- expr_samples
          sendSweetAlert(
            session, title = "Sample IDs auto-aligned (positional)",
            text = paste0(
              "The uploaded sample IDs (e.g. GSM...) don't match the expression ",
              "matrix column names (e.g. SRR...). Because the number of samples ",
              "matches (", nrow(df), "), the metadata rows have been assigned to ",
              "expression columns in the same order. ",
              "Please verify the order matches by comparing the Data Matrix tab ",
              "with your file before running DEG."
            ),
            type = "warning"
          )
        } else {
          sendSweetAlert(
            session, title = "Sample ID mismatch",
            text = paste0(
              "None of the sample IDs in the uploaded file match the expression ",
              "matrix column names, and the sample counts differ (",
              nrow(df), " in file vs ", length(expr_samples), " in matrix). ",
              "Make sure Column 1 contains the exact sample names shown in the ",
              "Data Matrix tab, or download the current sample info as a template."
            ),
            type = "error"
          )
          return(NULL)
        }
      } else if (n_matched < length(expr_samples)) {
        sendSweetAlert(
          session,
          title = paste0(n_matched, " of ", length(expr_samples), " samples matched"),
          text  = paste0("The uploaded file covers ", n_matched, " of ",
                         length(expr_samples), " expression matrix samples. ",
                         "Missing samples will have NA group labels in DEG analysis."),
          type  = "warning"
        )
      }
    }
    df
  }, error = function(e) {
    sendSweetAlert(session, title = "Could not read file",
                   text = conditionMessage(e), type = "error")
    NULL
  })

  if (!is.null(meta)) {
    myMetaValues$sample.info <- meta
    # Keep the store entry in sync so switching datasets restores the right metadata
    GEOID <- myMetaValues$analyze
    if (!is.null(GEOID) && GEOID %in% names(myMetaValues$dataset_store)) {
      myMetaValues$dataset_store[[GEOID]]$metadata <- meta
    }

    # Refresh the condition dropdown choices immediately, then refresh the
    # reference dropdown using whatever column is currently selected.
    updateSelectizeInput(session, "cond", choices = colnames(meta), server = TRUE)
    cond_sel <- isolate(input$cond)
    if (!is.null(cond_sel) && nzchar(cond_sel) && cond_sel %in% colnames(meta)) {
      updateSelectizeInput(session, "ref",
                           choices = as.character(unique(meta[[cond_sel]])),
                           server  = TRUE)
    }

    sendSweetAlert(
      session, title = "Sample info updated",
      text  = paste0(
        "Loaded ", nrow(meta), " samples. ",
        "Condition columns: ", paste(colnames(meta), collapse = ", "), ". ",
        "The group dropdowns in Diff. Expression have been refreshed."
      ),
      type  = "success"
    )
  }
})

# ---- Render the loaded datasets summary table ----
output$tbl.loaded_datasets <- renderDataTable({
  if (!is.null(myMetaValues$dataset_summary)) {
    myMetaValues$dataset_summary
  }
}, options = list(scrollX = TRUE, pageLength = 10, dom = "tip"))

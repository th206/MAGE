# Module Repertoire server: annotation table + BloodGen3Module (optional)

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── A1-A38 biological annotation table ───────────────────────────────────────
output$tbl_module_ann <- DT::renderDataTable({
  ann <- tryCatch({
    e <- new.env(parent = emptyenv())
    load("enrichment/DC_ModuleGen3_2019.Rdata", envir = e)
    gen3 <- e$Gen3_ann

    # Summarise: one row per cluster, list unique non-TBD functions
    clusters <- unique(gen3$Cluster)
    clusters <- clusters[order(as.integer(sub("A", "", clusters)))]
    do.call(rbind, lapply(clusters, function(cl) {
      sub <- gen3[gen3$Cluster == cl, ]
      fns <- unique(sub$Function_New)
      fns_known  <- fns[fns != "TBD"]
      data.frame(
        Cluster      = cl,
        Functions    = if (length(fns_known) > 0) paste(fns_known, collapse = " | ") else "TBD",
        Sub_modules  = nrow(sub),
        stringsAsFactors = FALSE
      )
    }))
  }, error = function(e) {
    data.frame(Cluster = "Error", Functions = conditionMessage(e),
               Sub_modules = NA_integer_, stringsAsFactors = FALSE)
  })

  DT::datatable(
    ann,
    colnames  = c("Cluster", "Biological Functions", "# Sub-modules"),
    rownames  = FALSE,
    options   = list(pageLength = 20, dom = "ftp", scrollX = TRUE),
    class     = "compact stripe"
  )
})

# ── Show active contrast in the panel ────────────────────────────────────────
output$bg3_contrast_display <- renderText({
  sel <- input$contrast
  if (is.null(sel) || !nzchar(sel)) "(none — select a contrast in DE Results tab)" else sel
})

# ── Run analysis ──────────────────────────────────────────────────────────────
observeEvent(input$run_bloodgen3, {

  # 1. Check package
  if (!requireNamespace("BloodGen3Module", quietly = TRUE)) {
    sendSweetAlert(session,
                   title = "Package not installed",
                   text  = "BloodGen3Module is not installed. Run: BiocManager::install('BloodGen3Module')",
                   type  = "error")
    return(NULL)
  }

  # 2. Read contrast from DE Results tab
  sel <- isolate(input$contrast)
  if (is.null(sel) || !nzchar(sel)) {
    sendSweetAlert(session, title = "No contrast selected",
                   text = "Go to the DE Results tab and select a contrast first, then return here.",
                   type = "warning")
    return(NULL)
  }

  # Parse "CompGroup - RefGroup" — the names are make.names()-sanitized
  parts    <- strsplit(sel, " - ", fixed = TRUE)[[1]]
  if (length(parts) < 2) {
    sendSweetAlert(session, title = "Cannot parse contrast",
                   text = paste0("Expected format 'Comp - Ref', got: ", sel), type = "error")
    return(NULL)
  }
  comp_san <- trimws(parts[1])
  ref_san  <- trimws(paste(parts[-1], collapse = " - "))  # handles dashes in group names

  # 3. Check data
  # Use whichever expression matrix is available: per-dataset exprs_mat or merged dataframe.expr
  expr_data <- myMetaValues$exprs_mat
  if (is.null(expr_data) || nrow(expr_data) == 0)
    expr_data <- myMetaValues$dataframe.expr

  # Try all sample info sources: individual dataset, MRA meta sync, MTA combined
  si <- myMetaValues$sample.info %||%
        myMetaValues$meta          %||%
        myMetaValues$metaSampleData

  if (is.null(expr_data) || nrow(expr_data) == 0) {
    sendSweetAlert(session, title = "No expression data",
                   text = "Load a dataset and run DEG analysis first.", type = "warning")
    return(NULL)
  }
  if (is.null(si)) {
    sendSweetAlert(session, title = "No sample info",
                   text = "Upload sample info before running BloodGen3Module.", type = "warning")
    return(NULL)
  }

  # 4. Find condition column: use input$cond if valid, else auto-detect
  cond_col <- isolate(input$cond)
  if (is.null(cond_col) || !nzchar(cond_col) || !(cond_col %in% colnames(si))) {
    # Auto-detect: find column whose make.names()-sanitized values include both groups
    cond_col <- NULL
    for (col in colnames(si)) {
      san_vals <- make.names(as.character(si[[col]]))
      if (comp_san %in% san_vals && ref_san %in% san_vals) {
        cond_col <- col
        break
      }
    }
    if (is.null(cond_col)) {
      sendSweetAlert(session, title = "Cannot find condition column",
                     text = paste0("Could not find a column in sample info containing both '",
                                   ref_san, "' and '", comp_san, "'."),
                     type = "error")
      return(NULL)
    }
  }

  # 5. Reverse-map sanitized names → original names in sample info
  orig_vals <- as.character(unique(si[[cond_col]]))
  san_vals  <- make.names(orig_vals)
  ref_orig  <- orig_vals[san_vals == ref_san][1]
  comp_orig <- orig_vals[san_vals == comp_san][1]

  if (is.na(ref_orig) || is.na(comp_orig)) {
    sendSweetAlert(session, title = "Group name mismatch",
                   text = paste0("Could not map sanitized names back to original.\n",
                                 "ref='", ref_san, "' → '", ref_orig %||% "?", "'\n",
                                 "comp='", comp_san, "' → '", comp_orig %||% "?", "'"),
                   type = "error")
    return(NULL)
  }

  withProgress(message = "Running BloodGen3Module...", value = 0.5, {

    tryCatch({

      # Align samples: intersect rownames(si) with colnames(expr)
      common_samples <- intersect(rownames(si), colnames(expr_data))
      if (length(common_samples) == 0)
        stop("No matching sample names between expression matrix and sample info.\n",
             "Expression columns: ", paste(head(colnames(expr_data), 3), collapse=", "),
             " | Sample info rows: ", paste(head(rownames(si), 3), collapse=", "))

      groups <- as.character(si[common_samples, cond_col])
      keep   <- groups %in% c(ref_orig, comp_orig)

      if (sum(keep) < 2)
        stop(paste0("Fewer than 2 samples for groups '", ref_orig, "' and '", comp_orig,
                    "'. Found: ", sum(groups == ref_orig), " ref, ",
                    sum(groups == comp_orig), " comp."))

      expr_sub   <- expr_data[, common_samples[keep], drop = FALSE]
      groups_sub <- groups[keep]

      # Build sample_info with a "Group" column; Group_column tells Groupcomparison which col to use
      si_sub <- data.frame(Group = groups_sub,
                           row.names = colnames(expr_sub),
                           stringsAsFactors = FALSE)

      result <- BloodGen3Module::Groupcomparison(
        data.matrix           = expr_sub,
        sample_info           = si_sub,
        FC                    = isolate(input$bg3_fc),
        pval                  = isolate(input$bg3_pval),
        FDR                   = isolate(input$bg3_fdr),
        Group_column          = "Group",
        Test_group            = comp_orig,
        Ref_group             = ref_orig,
        SummarizedExperiment  = FALSE
      )

      myMetaValues$bloodgen3_result   <- result
      myMetaValues$bloodgen3_ref      <- ref_orig
      myMetaValues$bloodgen3_contrast <- paste0(comp_orig, " vs ", ref_orig)

      sendSweetAlert(session, title = "Done",
                     text = "BloodGen3Module complete. Grid plot updated.",
                     type = "success")

    }, error = function(e) {
      sendSweetAlert(session, title = "BloodGen3Module error",
                     text = conditionMessage(e), type = "error")
    })
  })
})

# ── Grid plot ─────────────────────────────────────────────────────────────────
output$plot_bloodgen3_fingerprint <- renderPlot({
  res <- myMetaValues$bloodgen3_result
  if (is.null(res)) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5,
               label = "Select a contrast in the DE Results tab,\nthen click 'Run BloodGen3Module'.",
               size = 4.5, color = "grey50", hjust = 0.5, vjust = 0.5) +
      theme_void()
  } else {
    tryCatch(
      BloodGen3Module::gridplot(
        Group_df  = res,
        Ref_group = myMetaValues$bloodgen3_ref %||% ""
      ),
      error = function(e) {
        ggplot() +
          annotate("text", x = 0.5, y = 0.5,
                   label = paste0("gridplot error:\n", conditionMessage(e)),
                   size = 4, color = "red", hjust = 0.5, vjust = 0.5) +
          theme_void()
      }
    )
  }
})

# ── Download ──────────────────────────────────────────────────────────────────
output$download_bloodgen3 <- downloadHandler(
  filename = function() {
    label <- gsub("[^A-Za-z0-9_-]", "_", myMetaValues$bloodgen3_contrast %||% "result")
    paste0("BloodGen3_", label, "_", format(Sys.Date(), "%Y%m%d"), ".csv")
  },
  content = function(file) {
    res <- myMetaValues$bloodgen3_result
    if (is.null(res)) write.csv(data.frame(message = "No results yet"), file, row.names = FALSE)
    else              write.csv(res, file, row.names = TRUE)
  }
)

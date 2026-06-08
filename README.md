# Meta Analysis of Gene Expression Data

An R Shiny application for interactive exploration and meta-analysis of RNA-seq datasets retrieved from NCBI GEO or uploaded manually. The app supports the full analysis workflow: dataset discovery → differential expression → pathway enrichment → immune module scoring.

---

## Features

### GEO Data Browser
- **Keyword search** of NCBI GEO via E-utilities (real-time, RNA-seq filtered)
- **Direct accession lookup** (e.g. `GSE250249`)
- Automatic data retrieval via three cascading strategies:
  1. **recount3** — uniformly processed counts (preferred)
  2. **GEO supplementary files** — handles plain text, CSV, TSV, Excel (`.xlsx`/`.xls`, single- and multi-sheet), gzipped files, and tar archives
  3. **Series Matrix fallback**
- Automatic ENSEMBL ID → gene symbol mapping (human and mouse)
- Multi-dataset store: load and switch between multiple datasets in a single session
- Upload custom sample info (CSV/TSV) for flexible group labelling

### Differential Expression Analysis
- **limma-voom** pipeline (appropriate for raw counts and pre-normalized data)
- Flexible contrast design: any group vs. any reference
- Volcano plot (EnhancedVolcano), full results table, downloadable output
- **GSEA** using fgsea with MSigDB gene sets (Hallmarks, C2–C6, WikiPathways)
- **GO Enrichment** (clusterProfiler, Biological Process): dot plot + network (cnetplot)

### Module Repertoire Analysis (DC BloodGen3)
- Scoring against the **38-cluster DC blood transcriptomic module framework** (A1–A38)
- DC module repertoire dot plot per dataset and per comparison group
- **BloodGen3Module** fingerprint grid plot for a selected contrast
- Average module score heatmap across all loaded datasets and contrasts
- Biological annotation table (A1–A38 cluster functions)

### Meta-Analysis
- Combine expression matrices across datasets with **ComBat** batch correction (sva)
- Before/after batch correction expression heatmaps
- Multi-dataset limma contrasts

---

## Installation

### Prerequisites
- R ≥ 4.2
- Bioconductor ≥ 3.16

### Install R dependencies

```r
# CRAN packages
install.packages(c(
  "shiny", "shinythemes", "shinyWidgets", "shinyjs", "shinyjqui",
  "shinycssloaders", "DT", "ggplot2", "plotly", "gplots", "pheatmap",
  "RColorBrewer", "data.table", "readxl", "httr", "reshape2",
  "dplyr", "tidyr", "tibble", "factoextra", "circlize"
))

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "limma", "edgeR", "fgsea", "clusterProfiler", "enrichplot", "DOSE",
  "org.Hs.eg.db", "org.Mm.eg.db", "AnnotationDbi",
  "GEOquery", "Biobase", "recount3", "SummarizedExperiment",
  "ComplexHeatmap", "EnhancedVolcano", "sva",
  "GSEABase", "msigdbr", "BloodGen3Module"
))
```

### Run the app

```r
# Clone the repository
# git clone https://github.com/YOUR_USERNAME/YOUR_REPO.git

# From within the project directory
shiny::runApp()
```

---

## Usage

### 1. Load a dataset
- **GEO Data Browser → Search-list**: search by keyword (e.g. `PCSK9`, `diabetic nephropathy`) and click a row, then click **Select Dataset to Analyze**
- Or enter a GEO accession directly (e.g. `GSE250249`) in the accession box
- Switch between loaded datasets in the **Datasets** tab

### 2. Upload sample info (optional but recommended)
- Go to **GEO Data Browser → Sample Info** and upload a CSV/TSV file
- Column 1 = sample names (matching expression matrix columns), remaining columns = covariates/groups
- You can download the Sampleinfo from Sample Info tab, edit the column "title". The values in thsi column will decide the contrasts to compare, and then upload the file. 

### 3. Run differential expression
- **Differential Expression Analysis → Diff. Expression**
- Select condition column → reference group → click **Run DE**
- View results in **DE Results** (table + volcano plot)

### 4. Enrichment and pathway analysis
- **GSEA tab**: select a gene set collection and click **Run GSEA**
- **Enrichment Analysis tab**: click **Run GO Enrichment**, then **Dot Plot** / **Net plot**

### 5. DC Module Repertoire
- **Module Repertoire tab**: browse A1–A38 cluster annotation, view dot plot per dataset
- Click **Run BloodGen3Module** to generate an immune fingerprint for the selected contrast

---

## Data formats supported

| Format | Notes |
|--------|-------|
| Tab/comma-separated text | Auto-detected separator; gzip supported |
| Excel `.xlsx` / `.xls` | Multi-sheet workbooks; sheet selected by sample-title matching |
| Tar archives | Per-sample RSEM, Salmon, kallisto, HTSeq, featureCounts files |
| Series Matrix | GEO standard format (microarray normalized values) |
| recount3 | Uniformly aligned counts for thousands of GEO studies |

---

## Project structure

```
.
├── server.R                     # Main server entry point (sources modules)
├── ui.R                         # Shiny UI layout
├── base_functions.R             # Shared utility functions
├── global.R                     # Global reactive values and startup
├── server-geodownload-rnaseq.R  # GEO search, download, and dataset store
├── server-metaanalysis.R        # Legacy microarray / multi-dataset meta-analysis
├── server-mra.R                 # DEG, GSEA, GO enrichment, module repertoire
├── server-mta.R                 # Multi-dataset ComBat batch correction
├── server-bloodgen3.R           # BloodGen3Module integration
├── server-conditions.R          # Condition/contrast management
├── server-inputdata.R           # Manual file upload
├── server-geoaccession.R        # Legacy GEO accession handler
└── enrichment/                  # Gene set files (MSigDB, WikiPathways, DC modules)
    ├── DC_ModuleGen3_2019.Rdata
    ├── h.all.v7.1.symbols.gmt
    ├── c2.all.v7.1.symbols.gmt
    └── ...
```

---

## Key dependencies

| Package | Purpose |
|---------|---------|
| limma / voom | Differential expression (RNA-seq and microarray) |
| fgsea | Gene Set Enrichment Analysis |
| clusterProfiler | GO and pathway enrichment |
| GEOquery | GEO data download and series matrix parsing |
| recount3 | Uniformly processed RNA-seq counts from GEO |
| BloodGen3Module | DC blood transcriptomic module scoring |
| ComplexHeatmap | Module repertoire heatmaps |
| sva / ComBat | Batch effect correction |
| EnhancedVolcano | Volcano plots |

---

## License

MIT

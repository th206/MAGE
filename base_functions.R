list.of.packages <- c("shiny",
                      "httr",
                      "recount3",
                      "SummarizedExperiment",
                      "tidyr",
                      "DESeq2",
                      "iheatmapr",
                      "edgeR",
                      "ggplot2",
                      "readr",
                      "shinythemes",
                      "shinyBS",
                      "magrittr",
                      "shinyjs",
                      "shinycssloaders",
                      "shinyWidgets",
                      "prettydoc",
                      "msigdbr",
                      "DOSE",
                      "shinyjqui",
                      "GSEABase",
                      "shinydashboard",
                      "org.Hs.eg.db",
                      "apeglm",
                      "clusterProfiler",
                      "DT",
                      "ashr",
                      "sva",
                      "enrichplot",
                      "plotly",
                      "BloodGen3Module",
                      "readxl")

#checking missing packages from list
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

#BiocManager::install("GSEABase")
if(length(new.packages)) {
  install.packages(new.packages, dependencies = TRUE,quiet = TRUE)
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install(new.packages, dependencies = TRUE,quiet = TRUE)
}
suppressPackageStartupMessages({
#  library(disgenet2r)
  library(DOSE)
  library(topGO)
  library(wordcloud)
  library(clusterProfiler)
  library(enrichplot)
  library(shiny)
  library(shinycssloaders)
  library(tidyr) 
  library(ggplot2) 
  library(gplots)
  library(rmarkdown)
  library(DESeq2)
  library(edgeR)
  library(iheatmapr)
  library(tidyverse)
  library(readr)
  library(dplyr)
  library(shinyjs)
  library(plotly)
  library(shinyjqui)
  library(shinydashboard)
  library(shinythemes)
  library(shinyBS)
  library(shinyWidgets)
  library(apeglm)
  library(ashr)
  library("plotly")
  library(org.Hs.eg.db)
  library(magrittr)
  library(GSEABase)
  library(msigdbr)
  library(DT)
  library(GEOquery)
  library(httr)
  library(limma)
  library(factoextra)
  library(EnhancedVolcano)
  library(reshape2)
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(circlize)
  library(data.table)
  library(tibble)
  library(fgsea)
  library(sva)
  library(ggpubr)
  library(pheatmap)
  suppressWarnings({
    if (requireNamespace("recount3", quietly = TRUE))
      library(recount3)
    if (requireNamespace("SummarizedExperiment", quietly = TRUE))
      library(SummarizedExperiment)
  })
})


transforms <- c("raw counts", 
                "normalized counts", 
                "vst - Variance Stabilizing Transformation") ##adding "t-score" -> row normalized, ask michelle about normalizing with FTSEC lines, have to add log(CPM+1)

normalization <- c("Normalze and log2 transform using DESeq2")


help_text2 <-  '<div class="panel panel-primary">
  <div class="panel-heading"> <span style="padding-left:10px"><b> Input file description</b> </span></div>
<div class="panel-body">
<style type="text/css">
.tg {
border-collapse: collapse;
border-spacing: 0;
border: none;
}
.tg td {
font-family: Arial, sans-serif;
font-size: 14px;
padding: 10px 5px;
border-style: solid;
border-width: 0px;
overflow: hidden;
word-break: normal;
}
.tg th {
font-family: Arial, sans-serif;
font-size: 14px;
font-weight: normal;
padding: 10px 5px;
border-style: solid;
border-width: 0px;
overflow: hidden;
word-break: normal;
}
.tg .tg-s6z2 {
text-align: center
}
</style>
<table class="tg">
<tr>
<th class="tg-031e"> <span class="label label-primary"> Column 1</span></th>
<th class="tg-031e"> Sample ID (column name from raw counts data)
</tr>
<tr>
<th class="tg-031e"> <span class="label label-primary"> Column 2-n</span></th>
<th class="tg-031e"> Other metadata (condition, covariates) </th>
</tr>
<tr>
</table>
</div>
</div>'

#library(devtools)
#install_bitbucket("ibi_group/disgenet2r")

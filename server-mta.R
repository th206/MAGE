observe({
  readMetaSampleInfo()
})

readMetaSampleInfo <- reactive({
  
  # Check if example selected, or if not then ask to upload a file.
  shiny:: validate(
    need( (!is.null(input$metaSampleInfo)),
          message = "Please select a file")
  )
  
  inFile <- input$metaSampleInfo
  if (is.null(inFile))
    
    return(NULL)
  
  inFile = inFile$datapath
  
  # select file separator, either tab or comma
  sep = '\t'
  if(length(inFile) > 0 ){
    testSep = read.csv(inFile, header = TRUE, sep = '\t',check.names = FALSE)
    if(ncol(testSep) < 2)
      sep = ','
  }
  else
    return(NULL)
  
  fileContent = read.csv(inFile, header = TRUE, sep = sep,check.names = FALSE)
  
  sampleN = colnames(fileContent)[-1]
  sampleData <- fileContent[,sampleN]
  sampleData <- data.frame(sapply( sampleData, as.factor ))
  row.names(sampleData) <- fileContent[,1]
  
  myMetaValues$metaSampleData = sampleData
  
  return(sampleData)
})

observe({
  metadata <- readMetaSampleInfo()
  if (!is.null(metadata))
    updateSelectizeInput(session, 'metacond', choices = colnames(metadata), server = TRUE)
})

# Restore merged expression matrix from a previous session download
observeEvent(input$metaExpr, ignoreInit = TRUE, {
  f <- input$metaExpr
  if (is.null(f)) return(NULL)

  mat <- tryCatch({
    dt <- data.table::fread(f$datapath, header = TRUE, sep = "auto",
                            data.table = FALSE, check.names = FALSE,
                            showProgress = FALSE)
    if (nrow(dt) < 2 || ncol(dt) < 2) stop("File too small")
    rn  <- as.character(dt[[1]])
    dt  <- dt[, -1, drop = FALSE]
    m   <- as.matrix(dt)
    rownames(m) <- make.unique(rn)
    storage.mode(m) <- "double"
    m
  }, error = function(e) {
    sendSweetAlert(session, title = "Upload failed",
                   text = conditionMessage(e), type = "error")
    NULL
  })

  if (is.null(mat)) return(NULL)

  # Restore into both the reactive value and the session-scoped variable
  myMetaValues$dataframe.expr <- mat
  dataframe.expr <<- mat

  sendSweetAlert(session, title = "Expression matrix restored",
                 text = paste0(nrow(mat), " genes × ", ncol(mat),
                               " samples loaded. Now upload the combined sample info ",
                               "and click Perform Meta-Analysis."),
                 type = "success")
})


observeEvent(input$metacond, {
  
#  if(is.null(myMetaValues$metaSampleData)){
    sampleData <- readMetaSampleInfo()
    session = session
    if(!is.null(metadata)) {
      updateSelectizeInput(session, 'metaref', choices =  as.character(unique(sampleData %>% pull(input$metacond))), server = TRUE)
    }
    if(!is.null(metadata)){
      updateSelectizeInput(session, 'metacovariates', choices =  c(" ",colnames(sampleData)[-1]), server = TRUE)
    }
    
 # } 
  
})




observeEvent(input$mta,ignoreInit = TRUE,{
  metadata <- myMetaValues$metaSampleData
  expr.all  <- myMetaValues$dataframe.expr
  myMetaValues$DEG <- NULL
  myMetaValues$global.avg.mod.group <- NULL

  design <- metadata %>% pull(input$metacond)
  print(design)

  uniq      <- unique(design)
  reference <- make.names(isolate(input$metaref))

  # covariate input holds the column NAME — extract actual values from metadata
  cov_col        <- isolate(input$metacovariates)
  covariate_vals <- if (nzchar(trimws(cov_col)) && cov_col %in% colnames(metadata))
                      metadata[[cov_col]] else NULL

  exprData <- myMetaValues$dataframe.expr

  # Batch correction using Batch column when available and > 1 batch
  batchremoved <- tryCatch({
    if ("Batch" %in% colnames(metadata) && length(unique(metadata$Batch)) > 1) {
      mod0 <- model.matrix(~1, metadata)
      combat_edata <- ComBat(dat = exprData, batch = metadata$Batch,
                             mod = mod0, par.prior = TRUE, prior.plots = FALSE)
      myMetaValues$combat_edata <- combat_edata
      removeBatchEffect(exprData, metadata$Batch)
    } else {
      exprData
    }
  }, error = function(e) {
    message("[mta] batch correction failed: ", conditionMessage(e))
    exprData
  })
  myMetaValues$batchcorrected <- batchremoved

  # Build design matrix; add covariate as blocking factor when provided
  if (!is.null(covariate_vals)) {
    design.group.meta <- model.matrix(~0 + design + covariate_vals)
  } else {
    design.group.meta <- model.matrix(~0 + design)
  }

  # Rename only condition columns (covariate columns keep auto-generated names)
  cond_col_idx <- grep("^design", colnames(design.group.meta))
  colnames(design.group.meta)[cond_col_idx] <- make.names(sort(uniq), unique = TRUE)
  rownames(design.group.meta) <- rownames(metadata)

  stims <- colnames(design.group.meta)[cond_col_idx]
  stims <- stims[stims != reference]
  #mylogit = glm(formula(paste(depvar1,"~",xxxx[i])), data = df, family = "binomial")
  #setProgress(0.2, detail = paste("Fit linear model for each gene"))
  
  fit <- lmFit(data.frame(batchremoved), design.group.meta)
  
  
  #data.frame(design.group)
  # designControl, designearly diabetic , designADN, etc 
  #cond1 = design
  #  design.group = data.frame(col1=c("one","two","three"),col2=c("four","five","six"),col3=c("seven","eight","nine"))
  # conditions <- names(design.group)
  
  # conditions[-(reference)]
  # design.group = data.frame(col1=c("one","two","three"),col2=c("four","five","six"))
  # reference <- "col2"
  
  contrast1 <- c()
  
  # Build contrasts from condition columns only (exclude covariate columns)
  for (num in seq_len(length(cond_col_idx))) {
    cond1 <- colnames(design.group.meta)[cond_col_idx[num]]
    if (cond1 != reference)
      contrast1[num] <- paste0(cond1, " - ", reference)
  }
  contrast1 <- contrast1[!is.na(contrast1)]
  myMetaValues$contrast <- contrast1
  print(contrast1)
  
  contrast.matrix <- makeContrasts(
    contrasts = contrast1,
    levels=design.group.meta
  )
  
  
  print(length(contrast1))
  # #
  #setProgress(0.5, detail = paste("compute estimated coefficients and standard errors"))
  
  fit.con <- contrasts.fit(fit, contrast.matrix)
  fit.eb  <- eBayes(fit.con)

  # Store so the deg() reactive and tbl.test can use the meta-analysis fit
  myMetaValues$fit.eb <- fit.eb

  len <- length(stims)
  
  
  ### Modular Abnalysis Initialize ###
  load("enrichment/DC_ModuleGen3_2019.Rdata")
  mod.group <- matrix(nrow=38,ncol=42)
  ann.group <- matrix(nrow=38,ncol=42)
  module.group <- matrix(nrow=38,ncol=42)
  rownames (mod.group) <- paste0("A",c(1:38))
  colnames (mod.group) <- paste0("",c(1:42))
  avg.mod.group <- setNames(data.frame(matrix(ncol = 1,nrow=38)),c("blank"))
  rownames(avg.mod.group) <- rownames(mod.group)
  totalGenes <- nrow(expr.all)
  logFC.all<- setNames(data.frame(matrix(ncol = 1,nrow=totalGenes)),c("blank"))
  rownames(logFC.all) <- rownames(expr.all)
  cond<- setNames(data.frame(matrix(ncol = 1,nrow=1)),c("V1"))
  
  #### GSEA Initialize ###
  pathways.hallmark <- gmtPathways("enrichment/h.all.v7.1.symbols.gmt")
  all.pathways <- data.frame(a=names(pathways.hallmark))
  all.pathways.p <- data.frame(a=names(pathways.hallmark))
  all.pathways.adj <- data.frame(a=names(pathways.hallmark))
  colnames(all.pathways) <- c("Hallmark")
  colnames(all.pathways.p) <- c("Hallmark")
  colnames(all.pathways.adj) <- c("Hallmark")
  ##############################
  
  for (n in 1:len){
    T1 <- reference
    T2 <- stims[n]
    result.meta <- data.frame(topTable(fit.eb, coef=n,adjust="BH",n=Inf,sort.by = "B"),keep.rownames=T)
    result.meta$Gene <- rownames(result.meta)
    DEG.meta <- result.meta[which(result.meta$P.Value < 0.05 & (result.meta$logFC >= 0.585 | result.meta$logFC <= -0.585)),] # >= 0.58 || res$og2FoldChange<= -0.58),]
    
    myMetaValues$DEG <- DEG.meta
    myMetaValues$DEG.p <- DEG.meta
    myMetaValues$result <- result.meta
    
    result.meta$linearFC <- '^'(2,result.meta$logFC)
    result.meta$Gene <- rownames(result.meta)
    
    
    deseq.dat.mod <- merge.data.frame(x=Module_listGen3,y=result.meta,by.x="Gene",by.y="Gene",all=F)
    rownames(deseq.dat.mod)<-deseq.dat.mod$Module_gene
    
    ###  GSEA #####
    
    results.ord <- result.meta[ order(result.meta[,"t"]), ]
    ranks <- results.ord$t
    names(ranks) <- rownames(results.ord)
    
    res.gsea.p <- DEG.meta %>% 
      dplyr::select(Gene, t) %>% 
      na.omit() %>% 
      distinct() %>% 
      group_by(Gene) %>% 
      summarize(stat=mean(t))
    
    ranks.p <- deframe(res.gsea.p)
    
    gseaRes.p <- fgsea(pathways=pathways.hallmark, stats=ranks.p, nperm=1000)
    
    gseaResTidy.p <- gseaRes.p %>%
      as_tibble() %>%
      arrange(desc(NES))
    
    all.pathways.p[,paste0(T2)] = as.character(gseaResTidy.p$pval[match(all.pathways.p$Hallmark,gseaResTidy.p$pathway)])
    myMetaValues$gsea <- all.pathways.p
    
    ############### GSEA ENDs #####################
    
    
    mod.func.Gen3 <- deseq.dat.mod[,c(1:8)]
    dat.mod.Gen3 <- deseq.dat.mod[,-c(1:8)]
    deseq.FC <- deseq.dat.mod[,"linearFC",drop=FALSE]
    deseq.p <- deseq.dat.mod[,"P.Value",drop=FALSE]
    # myMetaValues$deseq.FC <- deseq.FC
    # myMetaValues$deseq.p <- deseq.p
    Group.UP <- (deseq.FC > 1) + (deseq.p < 0.05) == 2          # TRUE Up gene, Both TRUE
    Group.DN <- (deseq.FC < 1) + (deseq.p < 0.05) == 2      # TRUE down gene, Both TRUE
    
    Gene.matrix <- mod.func.Gen3[rownames(Group.UP),]  
    Gene.matrix$Module <- as.character(Gene.matrix$Module)
    
    ####################### Up-regulated #####################
    UP.mods.group <- data.frame(Module=NA,T2vsT1=0,genes=0)
    
    for (i in 1:length(unique(Gene.matrix$Module))){                                    # length of module
      module <- unique(Gene.matrix$Module)[i]                                           # look for only unique module
      sums <- colSums(Group.UP[Gene.matrix$Module == module,1,drop=FALSE])                # sum upgene of each column by module 
      genes <- nrow(mod.func.Gen3[mod.func.Gen3$Module==module,])   # sum number of gene in each module
      UP.mods.group <- rbind(UP.mods.group,c(module,sums,genes))                        # paste result into a new fake table
    }
    head(UP.mods.group)
    UP.mods.group <-UP.mods.group[-1,]
    rownames(UP.mods.group) <- UP.mods.group$Module
    UP.mods.group$Module <- NULL
    UP.mods.group.cal <- UP.mods.group
    UP.mods.group <- as.data.frame(lapply(UP.mods.group, as.numeric))                    # convert data frame to be numeric
    UP.mods.group <- (UP.mods.group/UP.mods.group$genes)*100 
    rownames(UP.mods.group) <-rownames(UP.mods.group.cal)
    UP.mods.group <- UP.mods.group[,-2,drop=FALSE]
    head(UP.mods.group)
    ######################Down-regulated ########################
    DN.mods.group <- data.frame (Module=NA,T2vsT1=0,genes=0)                    # create a new blank table
    
    for (i in 1:length(unique(Gene.matrix$Module))){
      module <- unique(Gene.matrix$Module)[i]
      sums <- colSums (Group.DN[Gene.matrix$Module==module,1,drop=FALSE])
      genes <- nrow(mod.func.Gen3[mod.func.Gen3$Module==module,])
      DN.mods.group <- rbind(DN.mods.group,c(module,sums,genes))
    }
    
    DN.mods.group<-DN.mods.group[-1,]
    rownames(DN.mods.group) <- DN.mods.group$Module
    DN.mods.group$Module <- NULL
    DN.mods.group.cal <- DN.mods.group
    DN.mods.group <- as.data.frame(lapply(DN.mods.group, as.numeric))
    DN.mods.group <- (DN.mods.group/DN.mods.group$genes)*100
    rownames(DN.mods.group) <- rownames(DN.mods.group.cal)
    DN.mods.group <- DN.mods.group[,-2,drop=FALSE]
    head(DN.mods.group)
    ################################
    
    UP.mods.group[UP.mods.group < 15] <-0
    DN.mods.group[DN.mods.group < 15] <-0  
    
    #myMetaValues$gene.matrix <- Gene.matrix
    
    res.mods.group <- UP.mods.group[,1,drop=FALSE]             ## prepare a new matrix for new data
    head(res.mods.group)
    head(UP.mods.group)
    head(DN.mods.group)
    res.mods.group[,1] <- NA                                   ## Empty matrix
    colnames(res.mods.group) <- c("T2vsT1")
    
    UP.mods.group[is.na(UP.mods.group)] <- 0
    DN.mods.group[is.na(DN.mods.group)] <- 0
    
    for (i in 1: nrow(UP.mods.group)) {
      UP = UP.mods.group[i,1]
      DN = DN.mods.group[i,1]
      if (UP > DN) {
        res = UP
      } else if (DN > UP) {
        res = -DN
      } else if (UP == DN) {
        res = 0
      }
      res.mods.group[i,1] = res
    }
    
    head(res.mods.group)
    ModuleG3_ann_grid <- Gen3_ann[rownames(res.mods.group),]
    
    rownames(res.mods.group) <- ModuleG3_ann_grid$position
    head(res.mods.group)
    head(Gen3_ann)
    for (i in 1 : nrow(res.mods.group)){
      Mx <- as.numeric(gsub("A", "", strsplit(rownames(res.mods.group)[i],"\\.")[[1]][[1]]))
      My <- as.numeric(strsplit(rownames(res.mods.group)[i],"\\.")[[1]][[2]])
      mod.group[Mx,My] <- res.mods.group$T2vsT1[i] 
    }
    mod.group.v2 <- mod.group[-c(9:14,19:23),]
    
    #myMetaValues$mod.group <- mod.group.v2
    melt_test <- melt(mod.group.v2,id.var=c("row.names"))  
    #melt_test <- melt(mod.group,id.var=c("row.names"))  
    dotplot <- ggplot(melt_test, aes(Var1, as.factor(Var2))) +
      geom_tile(color="#E6E6E6" , size = 0.2, fill= color)+
      geom_point(aes(colour=value,size=1))+ 
      theme(axis.text.x = element_text(angle = -90, hjust = 0))+
      #labs(title= "first vs 3pp ")+
      labs(title= T2)+  
      ylab("") +
      xlab("") +
      scale_color_gradient2(low = "blue", mid="white", high = "red", limits=c(-100,100),na.value = "#E6E6E6", guide = "colourbar")+
      theme_light() +
      theme(panel.grid.minor = element_line(colour="black", size=0.9))+
      coord_flip() + scale_x_discrete(limits = rev(levels(melt_test$Var1))) +
      theme(panel.border = element_rect(color = "black",size = 0.5),
            axis.text.x = element_text(colour="black",size=9,angle=0,hjust=0.5,vjust=2,face="plain"),
            axis.text.y = element_text(colour="black",size=9,angle=0,hjust=0.5,vjust=0.5,face="plain"))
    
    myMetaValues$dotplot <- dotplot
    stim<-stims[n]
    
    ######################################
    avg.mod.group[,stim] <- data.frame(rowMeans(mod.group,na.rm=TRUE))
    print(avg.mod.group)
  }
  avg.mod.group <- avg.mod.group[,c(-1)]
  myMetaValues$global.avg.mod.group <- avg.mod.group
})

output$heatmap.corrected <- renderPlot({
  corrected <- myMetaValues$combat_edata %||% myMetaValues$batchcorrected
  if (is.null(corrected)) return(NULL)

  if (is.data.frame(corrected) && !is.numeric(corrected[[1]])) {
    m <- as.matrix(corrected[, -1, drop = FALSE])
    rownames(m) <- as.character(corrected[[1]])
  } else {
    m <- as.matrix(corrected)
  }
  m[!is.finite(m)] <- NA
  m <- m[complete.cases(m), , drop = FALSE]
  if (nrow(m) < 2 || ncol(m) < 2) return(NULL)
  m <- head(m, 500)
  storage.mode(m) <- "double"
  heatmap.2(m, key = TRUE, symkey = TRUE, scale = "none",
            key.title = NA, density.info = "none", trace = "none",
            labCol = colnames(m), labRow = NA, dendrogram = "none",
            margins = c(8, 6), cexCol = 1, cexRow = 1,
            Colv = FALSE, srtCol = 45, main = "After batch correction")
})


# observe({
#   metaExprReactive()
#   
# })
# 
# metaExprReactive <- reactive({
#   #query <- parseQueryString(session$clientData$url_search)
#   # Check if example selected, or if not then ask to upload a file.
#   shiny:: validate(
#     need( (!is.null(input$metaExpr)),
#           
#           message = "Please select a file")
#   )
#   
#   if (!is.null(input$metaExpr))
#     inFile = input$metaExpr$datapath
#   
#   # select file separator, either tab or comma
#   sep = '\t'
#   if(length(inFile) > 0 ){
#     testSep = read.table(inFile, header = T, sep = '\t', check.names = FALSE)
#     if(ncol(testSep) < 2)
#       sep = ','
#   }
#   else
#     return(NULL)
#   
#   fileContent = read.table(inFile, header = T, sep = sep, check.names = FALSE)
#   
#   sampleN = colnames(fileContent)[-1]
#   dataCounts <- fileContent[,sampleN]
#   dataCounts <- data.frame(sapply( dataCounts, as.integer ))
#   row.names(dataCounts) <- fileContent[,1]
#   
#   myMetaValues$dataframe.expr <- dataCounts
#   
#   print(head(myMetaValues$dataframe.expr))
#   #myValues$dataCounts = as.matrix(dataCounts)
#   
#   return(dataCounts)
# })



# dt <- read.table(file="/Users/thabib/Documents/Research/Shiny_meta_analysis/expression_all_3datatsets.txt",header = T,sep="\t",check.names=F,row.names = 1)
# head(dt)
# meta <- read.table(file="/Users/thabib/Documents/Research/Shiny_meta_analysis/metadata_2.txt",header = T,sep="\t",check.names=F,row.names = 1,colClasses = c(rep("character",3)))
# 
# all(rownames(meta) %in% colnames(dt))
# dt <- dt[, rownames(meta)]
# all(rownames(meta) == colnames(dt))
# 
# design.group <- model.matrix(~0 + meta$Condition)
# head(design.group)
# colnames(design.group) <- c("Score1","Score2","Score3","Control","Diabetes","EDN")
# rownames(design.group) <- rownames(meta)
# 
# 
# fit <- lmFit(dt, design.group)
# 
# contrast.matrix <- makeContrasts (
#   Adv_DN1 = Score1 - Control,
#   Adv_DN2 = Score2 - Control,
#   Adv_DN3 = Score3 - Control,
#   Diabetes = Diabetes - Control,
#   Early_DN = EDN - Control,
#   levels = design.group
# )
# 
# fit.con <- contrasts.fit(fit, contrast.matrix)
# fit.eb <- eBayes(fit.con)
# res <- data.frame(topTable(fit.eb, coef=1,adjust="BH",n=Inf,sort.by = "B"),keep.rownames=T)
# topT <- as.data.frame(res)
# topT$Gene <- rownames(topT)
# head(topT)
# head(res)
# DEG.p <- res[which(res$P.Value < 0.05 & (res$logFC >= 0.585 | res$logFC <= -0.585)),]
# 
# DEG.p[rownames(DEG.p) %in% "DACH1",]
# DEG.p <- myMetaValues$DEG.p


# original_gene_list <- DEG.p$logFC
# 
# names(original_gene_list) <- rownames(DEG.p)
# head(original_gene_list)
# #names(original_gene_list) <- df$X
# # omit any NA values
# gene_list <- na.omit(original_gene_list)
# # sort the list in decreasing order (required for clusterProfiler)
# gene_list = sort(gene_list, decreasing = TRUE)
# # Exctract significant results (padj < 0.05)
# sig_genes_df = subset(DEG.p, P.Value < 0.05)
# # From significant results, we want to filter on log2fold change
# genes <- sig_genes_df$logFC
# # Name the vector
# names(genes) <- rownames(sig_genes_df)
# #names(genes) <- sig_genes_df$X
# # omit NA values
# genes <- na.omit(genes)
# # filter on min log2fold change (log2FoldChange > 2)
# genes <- names(genes)[abs(genes) > 1]
# 
# go_enrich_bp <- enrichGO(gene = genes,
#                          #universe = names(res),
#                          OrgDb = org.Hs.eg.db,
#                          keyType = 'SYMBOL',
#                          ont = "BP",
#                          readable = F,
#                          pvalueCutoff = 0.05,
#                          qvalueCutoff = 0.10)
# head(go_enrich_bp)
# dotplot(go_enrich_bp,showCategory=30)
# cnetplot(go_enrich_bp, categorySize="count", foldChange=gene_list,colorEdge = TRUE)
# plotGOgraph(go_enrich_bp)


#enrichMap(as.data.frame(go_enrich_bp))#, vertex.label.cex=1.2, layout=igraph::layout.kamada.kawai)


#ddsInitReactive <- eventReactive(input$mra, {
observeEvent(input$mra,ignoreInit = TRUE,{
                 # Guard: reject an all-NA / mostly-NA matrix before running limma.
                 # This happens when a dataset was downloaded with a broken code version
                 # and needs to be removed and re-downloaded.
                 if (!is.null(myMetaValues$exprs_mat)) {
                   pct_valid <- mean(is.finite(myMetaValues$exprs_mat), na.rm = FALSE)
                   if (pct_valid < 0.1) {
                     sendSweetAlert(session,
                       title = "Expression matrix is invalid",
                       text  = paste0("More than 90% of values are NA or non-finite. ",
                                      "Please go to the Datasets tab, remove this dataset, ",
                                      "and re-download it to get a clean count matrix."),
                       type  = "error")
                     return(NULL)
                   }
                 }
  myMetaValues$dotplots <- NULL   # clear stale plots from previous run
  #withProgress(message = 'Analyzing for DEG',
   #            detail = "Analysing for differentially expressed genes using limma", value =0, {
                 if(!is.null(myMetaValues$exprs_mat)){
                   
                   if(no.of.datasets() >1){
                     # print(head(dataframe.expr))
                     # print(head(myMetaValues$exprs_mat))
                     # print("line10")
                   
                     dataframe.expr <<- merge(dataframe.expr,myMetaValues$exprs_mat,by="row.names")
                     # print(head(rownames(dataframe.expr)))
                     
                     dataframe.expr <- dataframe.expr[complete.cases(dataframe.expr),]
                     dataframe.expr <- dataframe.expr[!duplicated(dataframe.expr[,1]),]
                     # print("line17")
                     # print(head(dataframe.expr[1:5,1:10]))
                     rownames(dataframe.expr) <- dataframe.expr$'Row.names'
                     
                     dataframe.expr <- dataframe.expr[,c(-1)]
                     dataframe.expr <<- dataframe.expr
                     # dataframe.expr <<- dataframe.expr[,c(-"Row.names")]
                     # print("line24")
                     # print(ncol(dataframe.expr))
                     # print(head(dataframe.expr))
                     myMetaValues$dataframe.expr <- dataframe.expr
                   } else {
                     dataframe.expr <<- myMetaValues$exprs_mat
                     # print(head(rownames(dataframe.expr)))
                     # print(nrow(dataframe.expr))
                     # print(ncol(dataframe.expr))
                     # print(head(dataframe.expr))
                     myMetaValues$dataframe.expr <- dataframe.expr
                   }
                   
                   dt <- myMetaValues$exprs_mat
                   #dt <- merged
                   #head(merged)
                   print(head(dt))
                   #dt <- data.matrix
                   meta <- data.frame(input$cond)
                   metadata <- myMetaValues$meta
                   #condition <- as.character(unique(metadata %>% pull(input$cond)))
                   
                   design <- metadata %>% pull(input$cond)
                   # print(rownames(metadata))
                   print(design)
                   # Use the batch index stored when this dataset was loaded
                   current_geo   <- myMetaValues$analyze
                   batch_idx     <- if (!is.null(current_geo) &&
                                        current_geo %in% names(myMetaValues$dataset_store))
                                      myMetaValues$dataset_store[[current_geo]]$batch
                                    else no.of.datasets()
                   batch <- rep(batch_idx, nrow(metadata))
                   #print(batch)
                   meta.metadata <- data.frame(SampleName=rownames(metadata),Condition=design,Batch = batch)
                   #meta.metadata <- data.frame(SampleName=rownames(metadata),Condition=design)
                   global.metadata <<- rbind(global.metadata,meta.metadata)
                   # print(global.metadata)
                   myMetaValues$master.metadata <- global.metadata
                  #design <- Phenotipic.characteristics$`treated with`
                   #reference <- "Control"
                   uniq <- unique(design)
                   #reference <- "DMSO_control"
                   # Sanitize reference to match make.names()-cleaned design matrix columns
                   reference <- make.names(isolate(input$ref))
                   myMetaValues$reference <- reference
                   design.group <- model.matrix(~0 + design)
                   colnames(design.group) <- make.names(sort(uniq), unique = TRUE)
                   rownames(design.group) <- rownames(metadata)

                   stims <- colnames(design.group)[!colnames(design.group) %in% reference]
                   #mylogit = glm(formula(paste(depvar1,"~",xxxx[i])), data = df, family = "binomial")
                   # print(stims)
                   # print(colnames(design.group))
                   myMetaValues$stims <- stims
                   #setProgress(0.2, detail = paste("Fit linear model for each gene"))
                   
                   v   <- voom(as.matrix(dt), design.group, plot = FALSE)
                   fit <- lmFit(v, design.group)
                   contrast1 <- c()
                   if(ncol(design.group) == 2) {
                     for(num in 1:ncol(design.group)){
                       cond1 <- colnames(design.group)[num]
                       if (cond1 != reference){
                         contrast1[num] <- paste0(colnames(design.group)[num]," - ", reference)
                       }
                     }
                     contrast1 <- contrast1[complete.cases(contrast1)]
                     myMetaValues$contrast <- contrast1
                    
                   } else if (ncol(design.group) > 2){
                   
                     for(num in 1:ncol(design.group)){
                       cond1 <- colnames(design.group)[num]
                       if (cond1 != reference){
                         contrast1[num] <- paste0(colnames(design.group)[num]," - ", reference)
                       }
                     }
                     
                     contrast1 <- contrast1[complete.cases(contrast1)]
                     #print(contrast1)
                     myMetaValues$contrast <- contrast1
                   
                   }

                   # # # # 
                   contrast.matrix <- makeContrasts(
                     contrasts = contrast1,
                     levels=design.group
                   )
                   
                   print(length(contrast1))
                   # #
                   #setProgress(0.5, detail = paste("compute estimated coefficients and standard errors"))
                   
                    fit.con <- contrasts.fit(fit, contrast.matrix)

                   # #setProgress(0.8, detail = paste("compute moderated t-statistics, moderated F-statistic, and log-odds of differential expression by empirical Bayes moderation"))
                   # 
                    fit.eb <- eBayes(fit.con)
                    myMetaValues$fit.eb <- fit.eb
                    #result <- topTable(fit.eb)
                    #browser()
                    #data.frame(fit.eb)
                    #result <- topTable(fit.eb, coef=1,adjust="BH",n=Inf,sort.by = "B")
                    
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
                    totalGenes <- nrow(dt)
                    logFC.all<- setNames(data.frame(matrix(ncol = 1,nrow=totalGenes)),c("blank"))
                    rownames(logFC.all) <- rownames(dt)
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
                    
                    # 
                    for (n in 1:len){
                       T1 <- reference
                       T2 <- stims[n]
                    #   stim<-paste(stims[n])
                    #   
                      result <- data.frame(topTable(fit.eb, coef=n,adjust="BH",n=Inf,sort.by = "B"),keep.rownames=T)
                      result$Gene <- rownames(result)
                    
                      # vp <- EnhancedVolcano(result,
                      #                 lab = result[,'Gene'],
                      #                 x = 'logFC',
                      #                 y = 'adj.P.Val',
                      #                 FCcutoff = 0.585,
                      #                 pCutoff = 0.05,
                      #                 title = paste0(T2," vs. ",T1),
                      #                 colAlpha = 1,
                      #                 subtitle = "Differential expressed",)
                      # 
                      # myMetaValues$volcano <- vp
                    
                      result$linearFC <- '^'(2,result$logFC)
                      result$Gene <- rownames(result)
                      myMetaValues$result <- result
                      
                      deseq.dat.mod <- merge.data.frame(x=Module_listGen3,y=result,by.x="Gene",by.y="Gene",all=F)
                      rownames(deseq.dat.mod)<-deseq.dat.mod$Module_gene
                      myMetaValues$mod <- deseq.dat.mod
                      DEG.p <- result[which(result$P.Value < 0.05 & (result$logFC >= 0.585 | result$logFC <= -0.585)),] # >= 0.58 || res$og2FoldChange<= -0.58),]
                      
                      ##myMetaValues$DEG <- DEG.p
                      
                      ########### GSEA #################################
                      
                      
                      deseq.DEG.p.mod <- merge(x=Module_listGen3,y=as(DEG.p,"data.frame"),by.x="Gene",by.y="Gene",all=F)
                      
                      results.ord <- result[ order(result[,"t"]), ]
                      ranks <- results.ord$t
                      names(ranks) <- rownames(results.ord)
                      
                      res.gsea.p <- deseq.DEG.p.mod %>% 
                        dplyr::select(Gene, t) %>% 
                        na.omit() %>% 
                        distinct() %>% 
                        group_by(Gene) %>% 
                        summarize(stat=mean(t))
                      
                      ranks.p <- deframe(res.gsea.p)
                      
                      gseaRes.p <- fgsea(pathways=pathways.hallmark, stats=ranks.p)
                      
                      gseaResTidy.p <- gseaRes.p %>%
                        as_tibble() %>%
                        arrange(desc(NES))
                      
                      all.pathways.p[,paste0(T2)] = as.character(gseaResTidy.p$pval[match(all.pathways.p$Hallmark,gseaResTidy.p$pathway)])
                      myMetaValues$gsea <- all.pathways.p
                      ################ GSEA #################################
                      # Define stim here so the error handler below can also use it
                      stim <- paste0(myMetaValues$analyze, "_", stims[n])

                      # Module analysis wrapped in tryCatch: DEG + GSEA results are already
                      # saved above. When gene IDs don't match the module list (e.g. ENSEMBL
                      # IDs vs gene symbols) the dotplot is skipped gracefully.
                      tryCatch({
                      mod.func.Gen3 <- deseq.dat.mod[,c(1:8)]
                      dat.mod.Gen3 <- deseq.dat.mod[,-c(1:8)]
                      deseq.FC <- deseq.dat.mod[,"linearFC",drop=FALSE]
                      deseq.p <- deseq.dat.mod[,"P.Value",drop=FALSE]
                      Group.UP <- (deseq.FC > 1) + (deseq.p < 0.05) == 2
                      Group.DN <- (deseq.FC < 1) + (deseq.p < 0.05) == 2

                      Gene.matrix <- mod.func.Gen3[rownames(Group.UP),]
                      Gene.matrix$Module <- as.character(Gene.matrix$Module)
                      if (nrow(Gene.matrix) == 0)
                        stop("No DEG genes matched the module gene list — gene IDs may be ENSEMBL rather than gene symbols.")

                      ####################### Up-regulated #####################
                      UP.mods.group <- data.frame(Module=NA,T2vsT1=0,genes=0)
                      for (i in seq_len(length(unique(Gene.matrix$Module)))) {
                        module <- unique(Gene.matrix$Module)[i]
                        sums <- colSums(Group.UP[Gene.matrix$Module == module,1,drop=FALSE])
                        genes <- nrow(mod.func.Gen3[mod.func.Gen3$Module==module,])
                        UP.mods.group <- rbind(UP.mods.group,c(module,sums,genes))
                      }
                      UP.mods.group <- UP.mods.group[-1,]
                      rownames(UP.mods.group) <- UP.mods.group$Module
                      UP.mods.group$Module <- NULL
                      UP.mods.group.cal <- UP.mods.group
                      UP.mods.group <- as.data.frame(lapply(UP.mods.group, as.numeric))
                      UP.mods.group <- (UP.mods.group/UP.mods.group$genes)*100
                      rownames(UP.mods.group) <- rownames(UP.mods.group.cal)
                      UP.mods.group <- UP.mods.group[,-2,drop=FALSE]

                      ######################Down-regulated ########################
                      DN.mods.group <- data.frame(Module=NA,T2vsT1=0,genes=0)
                      for (i in seq_len(length(unique(Gene.matrix$Module)))) {
                        module <- unique(Gene.matrix$Module)[i]
                        sums <- colSums(Group.DN[Gene.matrix$Module==module,1,drop=FALSE])
                        genes <- nrow(mod.func.Gen3[mod.func.Gen3$Module==module,])
                        DN.mods.group <- rbind(DN.mods.group,c(module,sums,genes))
                      }
                      DN.mods.group <- DN.mods.group[-1,]
                      rownames(DN.mods.group) <- DN.mods.group$Module
                      DN.mods.group$Module <- NULL
                      DN.mods.group.cal <- DN.mods.group
                      DN.mods.group <- as.data.frame(lapply(DN.mods.group, as.numeric))
                      DN.mods.group <- (DN.mods.group/DN.mods.group$genes)*100
                      rownames(DN.mods.group) <- rownames(DN.mods.group.cal)
                      DN.mods.group <- DN.mods.group[,-2,drop=FALSE]

                      ################################
                      UP.mods.group[UP.mods.group < 15] <- 0
                      DN.mods.group[DN.mods.group < 15] <- 0

                      res.mods.group <- UP.mods.group[,1,drop=FALSE]
                      res.mods.group[,1] <- NA
                      colnames(res.mods.group) <- c("T2vsT1")

                      UP.mods.group[is.na(UP.mods.group)] <- 0
                      DN.mods.group[is.na(DN.mods.group)] <- 0

                      for (i in seq_len(nrow(UP.mods.group))) {
                        UP <- UP.mods.group[i,1]
                        DN <- DN.mods.group[i,1]
                        if (UP > DN) {
                          res <- UP
                        } else if (DN > UP) {
                          res <- -DN
                        } else {
                          res <- 0
                        }
                        res.mods.group[i,1] <- res
                      }

                      ModuleG3_ann_grid <- Gen3_ann[rownames(res.mods.group),]
                      rownames(res.mods.group) <- ModuleG3_ann_grid$position

                      for (i in seq_len(nrow(res.mods.group))) {
                        Mx <- as.numeric(gsub("A", "", strsplit(rownames(res.mods.group)[i],"\\.")[[1]][[1]]))
                        My <- as.numeric(strsplit(rownames(res.mods.group)[i],"\\.")[[1]][[2]])
                        mod.group[Mx,My] <- res.mods.group$T2vsT1[i]
                      }
                      mod.group.v2 <- mod.group[-c(9:14,19:23),]

                      melt_test <- reshape2::melt(mod.group.v2,id.var=c("row.names"))
                      dotplot <- ggplot(melt_test, aes(Var1, as.factor(Var2))) +
                              geom_tile(color="#E6E6E6" , size = 0.2, fill= color)+
                              geom_point(aes(colour=value,size=1))+
                              theme(axis.text.x = element_text(angle = -90, hjust = 0))+
                              labs(title= T2)+
                              ylab("Cluster (A1–A38)") +
                              xlab("Sub-module position") +
                              scale_color_gradient2(low = "blue", mid="white", high = "red", limits=c(-100,100),na.value = "#E6E6E6", guide = "colourbar")+
                              theme_light() +
                              theme(panel.grid.minor = element_line(colour="black", size=0.9))+
                              coord_flip() + scale_x_discrete(limits = rev(levels(melt_test$Var1))) +
                              theme(panel.border = element_rect(color = "black",size = 0.5),
                                    axis.text.x = element_text(colour="black",size=9,angle=0,hjust=0.5,vjust=2,face="plain"),
                                    axis.text.y = element_text(colour="black",size=9,angle=0,hjust=0.5,vjust=0.5,face="plain"))

                      # Store per-contrast so the plot updates when user switches contrasts
                      if (is.null(myMetaValues$dotplots)) myMetaValues$dotplots <- list()
                      myMetaValues$dotplots[[contrast1[n]]] <- dotplot
                      avg.mod.group[,stim] <- data.frame(rowMeans(mod.group,na.rm=TRUE))

                      }, error = function(e) {
                        message("[module_analysis] ", stims[n], ": ", conditionMessage(e))
                        if (is.null(myMetaValues$dotplots)) myMetaValues$dotplots <- list()
                        myMetaValues$dotplots[[contrast1[n]]] <<- NULL
                        avg.mod.group[,stim] <<- rep(0, nrow(avg.mod.group))
                      })
                      # print(avg.mod.group)
                    }
                    #avg.mod.group <- avg.mod.group[,c(-1)]
                    no.col.global <- ncol(global.avg.mod.group)
                    # print(no.col.global)
                    # print(myMetaValues$columnheader)
                    # print(head(global.avg.mod.group))
                    
                    if(len > 1){
                      avg.mod.group <- avg.mod.group[,c(-1)]
                      #print(avg.mod.group)
                      #print(value())
                      for(m in 1:len){
                        
                        newValue <- value() +1
                        value(newValue)
                        #print(value())
                        
                        if(!any(grepl(myMetaValues$analyze, colnames(global.avg.mod.group)))){
                          #global.avg.mod.group[,value()] <<- as.data.frame(avg.mod.group[,m])
                          global.avg.mod.group <<- cbind(global.avg.mod.group, avg.mod.group[,m])
                          #global.avg.mod.group[,stims[m]] <<- as.data.frame(avg.mod.group[,m])
                          #rownames(global.avg.mod.group) <- rownames(avg.mod.group)
                          #colnames(global.avg.mod.group)[value()] <- stims[m]
                        }
                      }
                      stimnew <- paste(myMetaValues$analyze,stims,sep = "_")
                      #column.header <- c(myMetaValues$columnheader,stims)
                      column.header <- c(myMetaValues$columnheader,stimnew)
                      # print(column.header)
                      # print(length(column.header))
                      # print(ncol(global.avg.mod.group))
                      colnames(global.avg.mod.group) <- column.header
                      
                      myMetaValues$columnheader <- colnames(global.avg.mod.group)
                      
                      # colnames(global.avg.mod.group)[1:no.col.global] <- samplenames 
                      # colnames(global.avg.mod.group)[(no.col.global+1):(no.col.global+len)] <- stims
                      rownames(global.avg.mod.group) <- rownames(avg.mod.group)
                      # print(global.avg.mod.group)
                      myMetaValues$global.avg.mod.group <- global.avg.mod.group
                    } else {
                      avg.mod.group.v2 <- as.data.frame(avg.mod.group[,c(2)])
                      rownames(avg.mod.group.v2) <- rownames(avg.mod.group)
                      colnames(avg.mod.group.v2) <- stim
                      
                      #avg.mod.group.v2 <- avg.mod.group.v2[,c(-1)]
                      
                      myMetaValues$avg.mod.group.v2 <- avg.mod.group.v2
                      newValue <- value() +1
                      value(newValue)
                      # print(value())
                      # print(stim)
                      print("Line 777")
                      print(myMetaValues$analyze)
                      if(!any(grepl(myMetaValues$analyze, colnames(global.avg.mod.group)))){
                        #global.avg.mod.group[,value()] <<- as.data.frame(avg.mod.group[,c(2)])
                        global.avg.mod.group <<- cbind(global.avg.mod.group, avg.mod.group[,2])
                        rownames(global.avg.mod.group) <- rownames(avg.mod.group)
                        #colnames(global.avg.mod.group)[value()] <- stims
                        #names(global.avg.mod.group)[length(names(global.avg.mod.group))] <- stim
                        column.header <- c(myMetaValues$columnheader,stim)
                        #colnames(global.avg.mod.group)[ncol(global.avg.mod.group)] <- stim
                        colnames(global.avg.mod.group) <- column.header
                      }
                      myMetaValues$columnheader <- colnames(global.avg.mod.group)
                      
                      print(head(global.avg.mod.group))
                      
                      myMetaValues$global.avg.mod.group <- global.avg.mod.group
                    }
                    
                    
                    ###################################### enrichplot ####################################
                    myMetaValues$DEG.p <- DEG.p
                    
                    # original_gene_list <- DEG.p$logFC
                    # 
                    # # name the vector
                    # names(original_gene_list) <- rownames(DEG.p)
                    # #names(original_gene_list) <- df$X
                    # # omit any NA values
                    # gene_list <- na.omit(original_gene_list)
                    # # sort the list in decreasing order (required for clusterProfiler)
                    # gene_list = sort(gene_list, decreasing = TRUE)
                    # # Exctract significant results (padj < 0.05)
                    # sig_genes_df = subset(DEG.p, adj.P.Val < 0.05)
                    # # From significant results, we want to filter on log2fold change
                    # genes <- sig_genes_df$logFC
                    # # Name the vector
                    # names(genes) <- rownames(sig_genes_df)
                    # #names(genes) <- sig_genes_df$X
                    # # omit NA values
                    # genes <- na.omit(genes)
                    # # filter on min log2fold change (log2FoldChange > 2)
                    # genes <- names(genes)[abs(genes) > 2]
                    # 
                    # go_enrich <- enrichGO(gene = genes,
                    #                       universe = names(gene_list),
                    #                       OrgDb = org.Hs.eg.db,
                    #                       keyType = 'SYMBOL',
                    #                       readable = F,
                    #                       ont = "BP",
                    #                       pvalueCutoff = 0.05,
                    #                       qvalueCutoff = 0.10)
                    # 
                    # myMetaValues$go_enrich <- go_enrich
                    # print(head(go_enrich))

                    
                    ######################################## enrichplot ##################################
                    
                   # 
                 } else {
                   print("data matrix is empty")
                 }
                 
                
                
  
                  #setProgress(1,detail = paste("Completed"))   
               #})
  
})



# observeEvent(input$mra,ignoreInit = TRUE,{
#   withProgress(message = 'Analyzing for DEG',
#                detail = "Analyzing for differentially expressed genes using limma", value =0, {
#                  
#                  setProgress(1,detail = paste("Completed"))  
#                })
#   
# })
  
myMetaValues <- reactiveValues()



 output$tbl.deg <- renderDataTable({
   result <- deg()
   if (!is.null(result)) {
     result[which(result$P.Value < 0.05 &
                  (result$logFC >= 0.585 | result$logFC <= -0.585)), , drop = FALSE]
   }
 },
 options = list(scrollX = TRUE))


 



output$tbl.gsea <- renderDataTable({
  #ddsInitReactive()
  if(!is.null(myMetaValues$gsea)){
    data.frame(myMetaValues$gsea)
  }
  #head(myMetaValues$result)
},
options = list(scrollX = TRUE))
# 

 
 
 output$tbl.enrichBP <- renderDataTable({
   #ddsInitReactive()
   if(!is.null(myMetaValues$go_enrich)){
     data.frame(myMetaValues$go_enrich)
   }
 },
 options = list(scrollX = TRUE))
 
observe({
  # metadata <- readMetaData() ### try reactive?
  session = session
  if(!is.null(myMetaValues$annotation)){
    updateSelectizeInput(session, 'annot', choices =  myMetaValues$annotation, server = TRUE)
  }
  
  if(!is.null(myMetaValues$contrast)){
    updateSelectizeInput(session, 'contrast', choices =  myMetaValues$contrast, server = TRUE)
  }
  
})


# output$tbl.test <- renderDataTable({
#   if(!is.null(myMetaValues$topT)){
#     myMetaValues$topT
#   }
# })


# output$plotvolcano <- renderPlot({
#  
#   if(!is.null(myMetaValues$volcano)){
#     myMetaValues$volcano
# 
#   }
# })
# 

output$plotmra <- renderPlot({
  plots <- myMetaValues$dotplots
  sel   <- input$contrast
  p <- if (!is.null(plots) && !is.null(sel) && sel %in% names(plots))
         plots[[sel]]
       else NULL
  if (is.null(p)) {
    msg <- if (is.null(plots))
             "Run DEG analysis to populate this plot."
           else
             paste0("No DC module enrichment found for:\n", sel,
                    "\n\nThis is expected for non-immune datasets.\nSee BloodGen3Module section above for broader module analysis.")
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = msg,
               size = 4.2, color = "grey50", hjust = 0.5, vjust = 0.5) +
      theme_void()
  } else {
    p
  }
})




output$heatmap.all <- renderPlot({
  raw <- myMetaValues$dataframe.expr %||% myMetaValues$exprs_mat
  if (is.null(raw)) return(NULL)

  # Normalise to a numeric matrix — dataframe.expr has gene IDs in col 1;
  # exprs_mat is already a matrix with rownames.
  if (is.data.frame(raw) && !is.numeric(raw[[1]])) {
    m <- as.matrix(raw[, -1, drop = FALSE])
    rownames(m) <- as.character(raw[[1]])
  } else {
    m <- as.matrix(raw)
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
            Colv = FALSE, srtCol = 45, main = "Before batch correction")
})


# output$heatmap.all <- renderPlot({
#   if(!is.null(myMetaValues$dataframe.expr )){
#     
#     expression.matrix <- head(myMetaValues$dataframe.expr,n=500)
#     expression.matrix.m <- as.matrix(expression.matrix[,c(2:ncol(expression.matrix))])
#     heatmap.2(expression.matrix.m,key=TRUE,symkey = TRUE,scale="none",key.title=NA,density.info = "none",
#               trace="none",#col=color.palette,breaks=palette.breaks,keysize = 1,key.xlab = "Fold Change",
#               labCol = colnames(expression.matrix),labRow = NA,dendrogram ="none",
#               margins = c(8, 6),cexCol = 1,cexRow=1,Colv=FALSE,srtCol = 45)
#     
#   }
# })





# output$plotavg <- renderPlot({
#   if(!is.null(myMetaValues$avg.mod.group.v2)){
#     avg.mod.group.v2 <- myMetaValues$avg.mod.group.v2
#     col_fun = circlize::colorRamp2(c(min(avg.mod.group.v2), 0, max(avg.mod.group.v2)), c("blue", "white", "red"))
#     
#     ha_column = HeatmapAnnotation(df = data.frame(Outcome = colnames(avg.mod.group.v2)), 
#                                   show_annotation_name = TRUE,
#                                   col = list(Outcome = c("1"="#FEFB01","2"="#113fc7","3"="#27bbec")))
#     
#     
#     #png(filename = paste0("/Users/thabib/Documents/Research/ngs/T2D_retinopathy_meta_analysis/GSE111154/GSE111154_AVG.png"), res = 600, height = 15, width = 5, units = "in")
#     ht=Heatmap(as.matrix(avg.mod.group.v2),
#                cluster_rows = FALSE,
#                cluster_columns = FALSE,
#                rect_gp = gpar(type = "none"),
#                name = "% Response",
#                row_title_gp = gpar(fontsize = 0.1),
#                column_names_gp = gpar(fontsize = 12),
#                row_names_gp = gpar(fontsize = 12),
#                cell_fun = function(j, i, x, y, width, height, fill) {
#                  grid.circle(x = x, y = y, r = 0.02,gp = gpar(fill = col_fun(avg.mod.group.v2[i, j]), col = NA))
#                }
#     )
#     
#     ComplexHeatmap::draw(ht, padding = unit(c(1, 20, 1, 2), "mm"))
#     
#   }
# })

output$plotavg <- renderPlot({
  if(!is.null(myMetaValues$global.avg.mod.group)){

    avg.mod.group.v2 <- myMetaValues$global.avg.mod.group
    # Replace NaN/Inf (rowMeans on all-NA rows) with 0 — no module activity
    avg.mod.group.v2[!is.finite(avg.mod.group.v2)] <- 0
    mat_min <- min(avg.mod.group.v2, na.rm = TRUE)
    mat_max <- max(avg.mod.group.v2, na.rm = TRUE)
    if (!is.finite(mat_min) || !is.finite(mat_max) || mat_min == mat_max) {
      mat_min <- -1; mat_max <- 1
    }
    col_fun = circlize::colorRamp2(c(mat_min, 0, mat_max), c("blue", "white", "red"))
    
    ha_column = HeatmapAnnotation(df = data.frame(Outcome = colnames(avg.mod.group.v2)), 
                                  show_annotation_name = TRUE,
                                  col = list(Outcome = c("1"="#FEFB01","2"="#113fc7","3"="#27bbec")))
    
    
    #png(filename = paste0("/Users/thabib/Documents/Research/ngs/T2D_retinopathy_meta_analysis/GSE111154/GSE111154_AVG.png"), res = 600, height = 15, width = 5, units = "in")
    ht=Heatmap(as.matrix(avg.mod.group.v2),
               col = col_fun,
               cluster_rows = FALSE,
               cluster_columns = FALSE,
               rect_gp = gpar(type = "none"),
               name = "% Response",
               row_title_gp = gpar(fontsize = 0.1),
               #width = ncol(avg.mod.group.v2)*unit(12,"mm"),
               width = unit(30,"mm"),
               column_names_gp = gpar(fontsize = 12),
               #heatmap_width = 20,
               row_names_gp = gpar(fontsize = 12),
               cell_fun = function(j, i, x, y, width, height, fill) {
                 grid.circle(x = x, y = y, r = 0.05,gp = gpar(fill = col_fun(avg.mod.group.v2[i, j]), col = NA))
               }
    )
    
    ComplexHeatmap::draw(ht, padding = unit(c(1, 20, 1, 2), "mm"))
    
  }
})



observe({
  #processModularAnalysis()
})

output$hover_info <- renderPrint({
  req(myMetaValues$result, input$table_or_click)
  pts <- nearPoints(myMetaValues$result, input$table_or_click,
                    xvar = "logFC", yvar = "P.Value",
                    threshold = 10, maxpoints = 5, addDist = FALSE)
  if (nrow(pts) > 0)
    pts[, intersect(c("logFC", "P.Value", "adj.P.Val"), colnames(pts)), drop = FALSE]
})

output$click_info <- renderPrint({
  # cat("input$plot_click:\n")
  # str(input$plot_click)
  #brushedPoints(myMetaValues$topT, input$plot_brush)
  nearPoints(myMetaValues$result[1],input$plot_click,xvar = "logFC",yvar = "P.Value")
})

processModularAnalysis <- reactive({
  load("/Users/thabib/Documents/Research/Shiny_meta_analysis/DC_ModuleGen3_2019.Rdata")
  #df1 <- read.table(file="/Users/thabib/DC_ModuleGen3_2019.txt",sep="\t",header=T,check.names = F,stringsAsFactors = F)
  #load("/Users/thabib/Documents/Research/ngs/DC_ModuleGen3_2019.Rdata")
  mod.group <- matrix(nrow=38,ncol=42)
  ann.group <- matrix(nrow=38,ncol=42)
  module.group <- matrix(nrow=38,ncol=42)
  rownames (mod.group) <- paste0("A",c(1:38))
  colnames (mod.group) <- paste0("",c(1:42))
  avg.mod.group <- setNames(data.frame(matrix(ncol = 1,nrow=38)),c("blank"))
  rownames(avg.mod.group) <- rownames(mod.group)
  totalGenes <- nrow(myMetaValues$exprs_mat)
  #print(typeof(totalGenes))
  res <- myMetaValues$result
  
  res$linearFC <- '^'(2,res$logFC)
  res$Gene <- rownames(res)
  #DEG.p <- res[which(res$P.Value < 0.05 & (res$logFC >= 0.585 | res$logFC <= -0.585)),]
  
  #df1 = data.frame(unlist(Module_listGen3))
  #Module_listGen3
  
  deseq.dat.mod <- merge.data.frame(x=Module_listGen3,y=res,by.x="Gene",by.y="Gene",all=F)
  
   rownames(deseq.dat.mod)<-deseq.dat.mod$Module_gene
   #mod.func.Gen3 <- deseq.dat.mod[,c(1:8)]
   #dat.mod.Gen3 <- deseq.dat.mod[,-c(1:8)]
   #dat.mod.Gen3.p <- deseq.dat.mod[,c(12:12)]
  # 
   
  #deseq.FC <- deseq.dat.mod[,"logFC",drop=FALSE]
  
   myMetaValues$test <- head(res)
  
   #deseq.p <- deseq.dat.mod[,"P.Value",drop=FALSE]
  
  # head(deseq.FC)
  # head(deseq.p)
  # Group.UP <- (deseq.FC > 1) + (deseq.p < 0.05) == 2          # TRUE Up gene, Both TRUE
  # Group.DN <- (deseq.FC < 1) + (deseq.p < 0.05) == 2      # TRUE down gene, Both TRUE
  # head(mod.func.Gen3)
  # Gene.matrix <- mod.func.Gen3[rownames(Group.UP),]  
  # Gene.matrix$Module <- as.character(Gene.matrix$Module)
  # 
  #logFC.all<- setNames(data.frame(matrix(ncol = 1,nrow=totalGenes)),c("blank"))
  #logFC.all<- setNames(data.frame(matrix(ncol = 1,nrow=unlist(totalGenes))),c("blank"))
  # rownames(logFC.all) <- rownames(myMetaValues$exprs_mat)
  # cond<- setNames(data.frame(matrix(ncol = 1,nrow=1)),c("V1"))
  # myMetaValues$logFC <- logFC.all

})


output$dto <- renderDataTable({
  
  #myMetaValues$mod
  myMetaValues$avgdotpot
})

output$tbl.currentgeo <- renderDataTable({
  data.frame(myMetaValues$analyze)
})

# output$download <- downloadHandler(
#   filename = function(){"dat.mod.Gen3.csv"}, 
#   content = function(fname){
#     write.csv(myMetaValues$test, fname)
#   }
#   )



output$download_mod_table <- downloadHandler(
  
  filename <- function(){
    paste0(myMetaValues$analyze,"_expr.txt")
  },
  content = function(file){
    write.table(myMetaValues$exprs_mat,file,sep="\t",quote=FALSE,col.names = NA)
  }
)


output$download_metadata <- downloadHandler(
  
  filename <- function(){
    "metadata.txt"
  },
  content = function(file){
    write.table(myMetaValues$master.metadata,file,sep="\t",quote=FALSE,row.names = F)
  }
)


output$download_metadata_expr <- downloadHandler(
  
  filename <- function(){
    "expression_all.txt"
  },
  content = function(file){
    write.table(myMetaValues$dataframe.expr,file,sep="\t",quote=FALSE,col.names = NA)
  }
)


output$tbl.metadata <- renderDataTable({
  data.frame(myMetaValues$master.metadata)
 })


# output$tbl.metadata <- renderDT(
#   data.frame(myMetaValues$master.metadata),
#   editable = TRUE,
# )

proxy = dataTableProxy('tbl.metadata')

observeEvent(input$tbl.metadata_cell_edit, {
  x = data.frame(myMetaValues$master.metadata)
  info = input$tbl.metadata_cell_edit
  str(info)
  i = info$row
  j = info$col
  v = info$value
  x[i, j] <<- DT::coerceValue(v, x[i, j])
  replaceData(proxy, x, resetPaging = FALSE)  # important
})


# observeEvent(input$bp, ignoreInit = TRUE,{
#   
#   
#   
# })


observeEvent(input$run_go_enrichment, ignoreInit = TRUE, {
    result <- deg()
    if (is.null(result) || !"logFC" %in% colnames(result)) {
      sendSweetAlert(session, title = "No DE results",
                     text = "Select a contrast in the DE Results tab and run differential expression first.",
                     type = "warning")
      return(NULL)
    }

    withProgress(message = "Running GO enrichment (BP)...", value = 0.5, {
      tryCatch({
        DEG.p <- result[result$P.Value < 0.05 &
                          (result$logFC >= 0.585 | result$logFC <= -0.585), , drop = FALSE]

        original_gene_list <- DEG.p$logFC
        names(original_gene_list) <- rownames(DEG.p)
        gene_list <- sort(na.omit(original_gene_list), decreasing = TRUE)

        genes <- rownames(DEG.p)[abs(DEG.p$logFC) > 1]
        genes <- genes[!is.na(genes)]

        if (length(genes) == 0) {
          sendSweetAlert(session, title = "No significant genes",
                         text = "No genes passed the logFC > 1 and P.Value < 0.05 thresholds.",
                         type = "warning")
          return(NULL)
        }

        myMetaValues$genes <- gene_list
        go_enrich_bp <- enrichGO(gene          = genes,
                                  OrgDb         = org.Hs.eg.db,
                                  keyType       = "SYMBOL",
                                  readable      = FALSE,
                                  ont           = "BP",
                                  pvalueCutoff  = 0.05,
                                  qvalueCutoff  = 0.10)
        myMetaValues$go_enrich_bp <- go_enrich_bp

        sig_n <- tryCatch(nrow(as.data.frame(go_enrich_bp)), error = function(e) 0L)
        sendSweetAlert(session, title = "GO Enrichment complete",
                       text  = paste0(sig_n, " significant BP terms found. ",
                                      "Click Dot Plot or Net plot to visualise."),
                       type  = if (sig_n > 0) "success" else "info")
      }, error = function(e) {
        sendSweetAlert(session, title = "GO Enrichment error",
                       text = conditionMessage(e), type = "error")
      })
    })
})  # end observeEvent(run_go_enrichment)

observeEvent(input$bpdot, ignoreInit = TRUE, {
  output$plotbpdot <- renderPlot({
    enr   <- myMetaValues$go_enrich_bp
    sig_n <- tryCatch(nrow(as.data.frame(enr)), error = function(e) 0L)
    if (!is.null(enr) && sig_n > 0) {
      dotplot(enr)
    } else {
      ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = "No significant GO terms — nothing to plot.",
                 size = 4.5, color = "grey50", hjust = 0.5, vjust = 0.5) +
        theme_void()
    }
  })
})

observeEvent(input$bpnet, ignoreInit = TRUE, {
  output$plotbpnet <- renderPlot({
    enr   <- myMetaValues$go_enrich_bp
    sig_n <- tryCatch(nrow(as.data.frame(enr)), error = function(e) 0L)
    if (!is.null(enr) && sig_n > 0) {
      cnetplot(enr, foldChange = myMetaValues$genes, color_edge = "category")
    } else {
      ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = "No significant GO terms — nothing to plot.",
                 size = 4.5, color = "grey50", hjust = 0.5, vjust = 0.5) +
        theme_void()
    }
  })
})

# depairwise <- reactive ({
#   str <- data.frame(input$contrast)
# })

deg <- reactive({
  if(!is.null(myMetaValues$fit.eb)) {
    condition <- input$contrast
    len <- length(myMetaValues$contrast)
    fit.eb <- myMetaValues$fit.eb
    #return(data.frame(condition))
    idx <- which(myMetaValues$contrast %in% condition)
    if (length(idx) == 0) return(NULL)
    if(!is.null(input$contrast)){
      result <- topTable(fit.eb, coef=idx,adjust="BH",n=Inf,sort.by = "B")
      result
    }
  }
})

output$tbl.test <- renderDataTable({
  result <- deg()
  if (!is.null(result)) result
}, options = list(scrollX = TRUE, pageLength = 25))

output$plotvolcano <- renderPlot({
  if(!is.null(deg())){
    result <- deg()
    condition <- input$contrast
    result$Gene <- rownames(result)
    EnhancedVolcano(result,
                          lab = result[,'Gene'],
                          x = 'logFC',
                          y = 'P.Value',
                          FCcutoff = 0.585,
                          pCutoff = 0.05,
                          title = condition,
                          colAlpha = 1,
                          subtitle = "Differential expressed",)

  }
})


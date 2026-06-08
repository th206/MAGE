# Replaced by server-geodownload-rnaseq.R
observeEvent(input$search_geoaccession_disabled,ignoreInit = TRUE,{
  myMetaValues$sample.info <- NULL
  myMetaValues$exprs_mat <- NULL
  myMetaValues$annotated <- NULL
  myMetaValues$DEG <- NULL
  myMetaValues$go_enrich_bp <- NULL
  myMetaValues$contrast <- NULL
  gc()

  
  getGEOData()
  
  
  })

getGEOData <- reactive({
  if(is.null(input$search_geoaccession)){
    sendSweetAlert(
      session = session,
      title = "Enter a GEO Accession",
      text = paste0("Please enter GEO Accession"),
      type = "error"
    )
    return(NULL)
  }
  withProgress(message = 'Data Preprocessing',
               detail = "Downloading expression data and preparing meta data", value =0, {
                 #GEOID <- c("GSE73835")
                 GEOID <- input$search_geoaccession
                 myMetaValues$analyze <- GEOID
                 #input$search_geoaccession <- "GSE73835"
                 #print("1")
                 setProgress(0.1, detail = paste("Downloading from GEO"))
                 
                 #geolocalfile <- paste0(tempdir(),isolate(input$search_geoaccession),".soft.gz")
                 geolocalfile <- paste0(tempdir(),isolate("GSE73835"),".soft.gz")
                 #geolocalfile <- ""
                 
                 if(file.exists(geolocalfile)) {
                   print("localfile found")
                   geo = try(getGEO(filename=geolocalfile, AnnotGPL=FALSE, getGPL = FALSE, GSEMatrix = FALSE), silent = TRUE)
                 } else {
                   geo = try(getGEO(GEO = isolate(GEOID), AnnotGPL=FALSE, getGPL = FALSE, GSEMatrix = FALSE,destdir=tempdir()), silent = TRUE)
                 }
                 
                 if (class(geo) == "try-error") {
                   content = "Most likely GEO data is not in the correct format. Please select another dataset to continue. <p><p>The specific error appears below:<p>"
                   content = paste0(content,  gsub("\n", "<p>",geo[[1]]))
                   createAlert(session, "alert1", alertId = "GSE-error-alert", title = "Error downloading GEO dataset", style = "danger",
                               content = content, append = FALSE, dismiss = TRUE)
                   return(NULL)
                 }
                 
                 array_platform <- data.frame(names(GPLList(geo)))
                 myMetaValues$platform.list <- names(GPLList(geo))
                 myMetaValues$platform.list
                 
                 Probe.anotation.table <- Table(GPLList(geo)[[1]])
                 probesets <- as.character(Probe.anotation.table$ID)
                 probesets <- Table(GPLList(geo)[[1]])$ID
                 rownames(Probe.anotation.table) <- make.names(Probe.anotation.table$ID, unique=TRUE)
                 rownames(Probe.anotation.table) = gsub(rownames(Probe.anotation.table),pattern = "X",replacement = "")
                 
                 setProgress(0.3, detail = paste("Creating data matrix"))
                 
                 data.matrix <- do.call('cbind',lapply(GSMList(geo),function(x) {
                   tab <- Table(x)
                   mymatch <- match(probesets,tab$ID_REF)
                   return(tab$VALUE[mymatch])
                 }))
                 data.matrix <- apply(data.matrix,2,function(x) {as.numeric(as.character(x))})
                 #data.matrix[1:5,1:5] 
                 samples <- colnames(data.matrix)
                 #colnames(samples) <- geoselected
                 myMetaValues$samples <- samples
                 rownames(data.matrix) <- probesets
                 data.matrix <- data.matrix[complete.cases(data.matrix), ]
                 data.matrix <- data.matrix[rownames(data.matrix) %in% rownames(Probe.anotation.table),]
                 myMetaValues$flag <- "Expression"
                 
                 #geolocalmatrix <- paste0(tempdir(),GEOID,"_series_matrix.txt.gz")
                 geolocalmatrix <- ""
                 tryCatch({
                   if(file.exists(geolocalmatrix)) {
                     setProgress(0.5, detail = paste("Local file found for this GEO accession"))
                     print("localfile found")
                     geo = getGEO(filename=geolocalmatrix, GSEMatrix = TRUE)
                     #geo = try(getGEO(filename=geolocalmatrix, package="GEOquery"), silent = TRUE)
                   } else {
                     setProgress(0.5, detail = paste("Downloading file to parse platform info"))
                     geo = try(getGEO(GEO = isolate(GEOID), AnnotGPL=FALSE, getGPL = FALSE, GSEMatrix = TRUE, parseCharacteristics = FALSE,destdir=tempdir()), silent = TRUE)
                   }
                 }, error=function(e) {cat("Error :",conditionMessage(e),"\n")})
                 
                 platform = as.character(sapply(geo, annotation)) 
                 if(length(platform) > 1){
                   #print("2")
                   sendSweetAlert(
                     session = session,
                     title = "This GEO uses more than one platform. ",
                     text = "Please select another dataset or upload annotation file with Gene Symbols in [Data Matrix] tab",
                     type = "error"
                     #return(NULL)
                   ) 
                 } else {
                   print("299")
                   platform.info = Table(getGEO(platform,destdir=tempdir()))
                   platform.info <- platform.info[!duplicated(platform.info$ID),]
                   platform.info <- platform.info[complete.cases(platform.info[,1]),]
                   rownames(platform.info) <- platform.info$ID
                   check.names = toupper(c("Gene Symbol", "GeneSymbol", "Gene_Symbol","Gene", "Symbol"))
                   n = which(check.names%in%toupper(colnames(platform.info)))
                   geoannotation <- paste0(tempdir(),platform,"_annotation.txt")
                   if( (length(n) == 0) & (!file.exists(geoannotation)) ) {
                     # if(length(n) == 0){
                     myMetaValues$datamatrix <- data.matrix
                     myMetaValues$exprs_mat <- data.matrix
                     myMetaValues$hist <- data.matrix
                     sendSweetAlert(
                       session = session,
                       title = "Gene Symbols column not found",
                       text = "Please select another dataset or upload annotation file with Gene Symbols in [Data Matrix] tab",
                       type = "error"
                     )
                     annotation_box <- reactive({
                       fileInput("annotation_file", paste0("Upload annotation data [",array_platform,"] in Tab/CSV Format"), multiple = FALSE, accept = c("text/csv","text/comma-separated-values,text/plain",".csv"))
                     })
                     
                     output$annotation_ui <- renderUI({ annotation_box() })
                     
                   } else if( (length(n) == 0) & (file.exists(geoannotation)) ){ 
                     
                     ann1 = read.table(geoannotation, header = TRUE, sep = "\t",check.names = FALSE,row.names=1)
                     ann2 <- data.matrix[rownames(data.matrix) %in% rownames(ann1),]
                     ann3<- merge(ann2,ann1,by="row.names",all=T)
                     ann3 <- ann3[!duplicated(ann3$Gene_Symbol),]
                     rownames(ann3) <- ann3$Gene_Symbol
                     ann3 <- ann3[,c(-1,-ncol(ann3))]
                     myMetaValues$datamatrix <- ann3
                     myMetaValues$exprs_mat <- ann3
                     myMetaValues$hist <- ann3
                     #return(NULL)
                   } else {
                     m = match(toupper(check.names[n[1]]), toupper(colnames(platform.info)))
                     gene.column = colnames(platform.info)[m]
                     symbols = platform.info[,gene.column]
                     platform.info[,gene.column] <- gsub(" ///.*","",symbols)
                     
                     platform.info.v2 <- platform.info[,c("ID",gene.column)]
                     rm(platform.info)
                     merged <- merge(x=data.matrix,y=platform.info.v2,by="row.names",by.y=,all.x=T,all.y=F)
                     merged <- subset(merged,select=-c(ID))
                     merged[merged==""] <- NA
                     merged <- merged[complete.cases(merged),]
                     
                     merged <- merged[!duplicated(merged[,ncol(merged)]),]
                     
                     rownames(merged) <- merged[,ncol(merged)]
                     merged <- merged[c(-1)]
                     merged <- merged[c(-ncol(merged))]
                     head(merged)
                     
                     qx <- as.numeric(quantile(merged, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
                     
                     LogC <- (qx[5] > 100) ||  (qx[6]-qx[1] > 50 && qx[2] > 0) ||  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
                     
                     if (!LogC) {
                       merged[which(merged <= 0)] <- NaN
                       merged <- log2(merged)
                     }
                     
                     qx <- as.numeric(quantile(data.matrix, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
                     
                     LogC <- (qx[5] > 100) ||  (qx[6]-qx[1] > 50 && qx[2] > 0) ||  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
                     
                     if (!LogC) {
                       data.matrix[which(data.matrix <= 0)] <- NaN
                       data.matrix.log2 <- log2(data.matrix)
                       myMetaValues$hist <- data.matrix.log2
                     }
                     
                     #head(merged)
                     myMetaValues$datamatrix <- merged
                     myMetaValues$exprs_mat <- merged
                     
                     rm(data.matrix)
                     rm(merged)
                     #rm(data.matrix.log2)
                     
                   }
                   setProgress(0.7, detail = paste("Downloading phenotipic data"))
                   
                   Phenotipic.data <- pData(geo[[1]])
                   names(Phenotipic.data)
                   Phenotipic.characteristics <- Phenotipic.data[,grep(x = colnames(Phenotipic.data), pattern = "characteristics")]
                   Phenotipic.title <- Phenotipic.data[,grep(x = colnames(Phenotipic.data), pattern = "title")]
                   head(Phenotipic.characteristics)
                   
                   geometadata <- paste0(tempdir(),GEOID,"_metadata.txt")
                   
                   #if(length(Phenotipic.characteristics) == 0) {
                   if( (length(Phenotipic.characteristics) == 0) & (!file.exists(geometadata)) ) {
                     sendSweetAlert(
                       session = session,
                       title = "No phenotype data found",
                       text = "Please select another daatset or upload phenotype data in [Sample Info] tab.",
                       type = "error"
                     )
                     fileinputbox <- reactive({
                       fileInput("metafile", "Sample Info Data in Tab/CSV Format", multiple = FALSE, accept = c("text/csv","text/comma-separated-values,text/plain",".csv"))
                     })
                     
                     output$metadata_ui <- renderUI({ fileinputbox() })
                   } else if( (length(Phenotipic.characteristics) == 0) & (file.exists(geometadata)) ){
                     metafile = read.table(geometadata, header = TRUE, sep = "\t",check.names = FALSE)
                     sampleN = colnames(metafile)[-1]
                     metaData <- gsub(metafile[,sampleN],pattern=" ",replacement = "_")
                     metaData <- data.frame(Condition=sapply(metaData, as.factor ))
                     row.names(metaData) <- metafile[,1]
                     myMetaValues$sample.info = metaData
                     #myMetaValues$meta = metaData
                   } else {
                     #return(NULL)
                     #} else {
                     
                     
                     #             
                     #Phenotipic.characteristics <- data.frame(lapply(Phenotipic.characteristics, as.character), stringsAsFactors=FALSE)
                     #fix.col.names <- t(as.data.frame(strsplit(x = as.character(Phenotipic.characteristics[1,]),split = ":")))
                     fix.col.names <- as.data.frame(tstrsplit(x = as.character(Phenotipic.characteristics[1,]),split = ":"))
                     colnames(Phenotipic.characteristics) <- fix.col.names[,1]
                     
                     head(Phenotipic.characteristics)
                     
                     for (i in 1:ncol(Phenotipic.characteristics)) {
                       x<-colnames(Phenotipic.characteristics[i])
                       x<- paste0(x,": ")

                       x<-gsub(x=x ,pattern = "\\(",replacement = "\\\\(")
                       x<-gsub(x=x ,pattern = "\\)",replacement = "\\\\)")
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = x,replacement = "")
                       
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\[",replacement = "")
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\]",replacement = "")
                       
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\(",replacement = "")
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\)",replacement = "")
                       
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\=",replacement = "")
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\.",replacement = "")
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\¬",replacement = "")
                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = "\\µ",replacement = "")

                       Phenotipic.characteristics[,i] <- gsub(x = Phenotipic.characteristics[,i],pattern = " ",replacement = "_")
                     }
                     rownames(Phenotipic.characteristics) <- rownames(Phenotipic.data)
                     myMetaValues$sample.info <- data.frame(Phenotipic.characteristics)
                     setProgress(1,detail = paste("Completed"))
                     sendSweetAlert(
                       session = session,
                       title = "Preprocessing Complete",
                       text = paste0("Press OK and go to SampleInfo Tab to view the study design "),
                       type = "success"
                     )
                   }
                   
                 }
                   
                   
                   
                   
                   
                 
               })
})
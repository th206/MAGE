#options(shiny.maxRequestSize=30*1024^2)

# output$tbl.searchlist <- renderText({
#   validate(
#     need(input$searchgeo,"Waiting for new text...")
#   )
#   "Hello world"
# })

# Replaced by server-geodownload-rnaseq.R (RNA-seq filtered search)
# observeEvent(input$searchgeo, ...)


# Replaced by server-geodownload-rnaseq.R
# filter_geo <- eventReactive(input$searchgeo, ...)

myMetaValues <- reactiveValues()

# output$tbl.searchlist <- renderDataTable({
#   myMetaValues$geo
# })


# getGeoData removed — search now uses eutils (server-geodownload-rnaseq.R)

# Replaced by server-geodownload-rnaseq.R
# observeEvent(input$reset, ...)

output$tbl.searchlist <- renderDataTable({
  # if(!is.null(myMetaValues$geo)){
  #   input$reset
  #   myMetaValues$geo    
  # } else {
  #   df()
  # }
  # 
  #filter_geo()
  input$reset
  myMetaValues$geo
})

# Replaced by server-geodownload-rnaseq.R
# getGeoData / df eventReactive removed

# observeEvent(myMetaValues$refresh,ignoreInit = TRUE,{
#   # myMetaValues$geo <- NULL
#   quer <- paste0("SELECT gse,title,overall_design FROM gse WHERE title like '%", myMetaValues$refresh, "%'")
#   df <- data.frame(dbGetQuery(con, quer))
#   colnames(df) <- c("GEO Accession"," Title","Study Design")
#   myMetaValues$geo <- df
#   # quer <- paste0("SELECT gse,title FROM gse WHERE title like '%", input$search, "%'")
#   # df <- data.frame(dbGetQuery(con, quer))
#   # colnames(df) <- c("GEO Accession"," Title")
#   # myMetaValues$geo <- df
# })

# observe({ getGeoData() })  # removed — replaced by server-geodownload-rnaseq.R


# Replaced by server-geodownload-rnaseq.R (RNA-seq download + dataset store)
observeEvent(input$analyzeSelected_disabled,ignoreInit = TRUE,{
  myMetaValues$sample.info <- NULL
  myMetaValues$exprs_mat <- NULL
  myMetaValues$annotated <- NULL
  myMetaValues$DEG <- NULL
  myMetaValues$go_enrich_bp <- NULL
  myMetaValues$contrast <- NULL
  gc()
  #GEOID <- ""
  #rowselected <- data.frame(input$tbl.searchlist_rows_selected)
  print(isolate(intersect(input$tbl.searchlist_rows_selected,seq_len(nrow(myMetaValues$geo)))))
  
  if(is.null(input$tbl.searchlist_rows_selected)){
    sendSweetAlert(
      session = session,
      title = "Missing GEO Accession",
      text = paste0("Please select GEO Accession from the table"),
      type = "error"
    )
    return(NULL)
  }
  
  new.number <- no.of.datasets() +1
  no.of.datasets(new.number)
  
  rowselected <- as.matrix(input$tbl.searchlist_rows_selected)
  
  #geoselected <- getGeoData()[rowselected,1]
  geoselected <- myMetaValues$geo[rowselected,1]
  #geoselected <- data.frame(getGeoData()[rowselected,1])
  #colnames(geoselected) <- c("GEO_Accession")
  #rowselected <- getGeoData[input$tbl.searchlist_rows_selected,1]
  myMetaValues$analyze <- geoselected
  GEOID <- myMetaValues$analyze
  
  #geoid <- isolate(GEOID)
  
  print(geo_array)
  print(GEOID)
  print(geoselected)
  print(buffers)
  
  ####################################
  
  # if(any(GEOID %in% geo_array)){
  #   sendSweetAlert(
  #     session = session,
  #     title = "GEO Accession already analyzed in current session",
  #     text = paste0("Please select another GEO Accession from the table"),
  #     type = "error"
  #   )
  #   return(NULL)
  # 
  # } else {
  #   geo_array <<- rbind(geo_array,geoselected)
  #   #myMetaValues$refresh <- geoselected
  #   buffers <<- geoselected
  # 
  # }
  #########################################################################################################
  # GEOID <- myValues$analyze
  # #myMetaValues$GEOID <- GEOID
  if(is.null(GEOID)){
    sendSweetAlert(
      session = session,
      title = "Missing GEO Accession",
      text = paste0("Please select GEO Accession from the table"),
      type = "error"
    )
    return(NULL)
  }
  withProgress(message = 'Data Preprocessing',
               detail = "Downloading expression data and preparing meta data", value =0, {
                 #GEOID <- c("GSE10000")
                 #GEOID <- c("GSE100901")
                 #GEOID <- c("GSE1009")
                 #GEOID <- c("GSE111154")
                 #GEOID <- c("GSE32591")
                 #GEOID <- c("GSE47184")
                 #GEOID <- c("GSE12187")
                 #GEOID <- c("GSE84908")
                 #GEOID <- c("GSE96804")
                 #print("1")
                 setProgress(0.1, detail = paste("Downloading from GEO"))
                 
                 #geolocalfile <- paste0(tempdir(),isolate(GEOID),".soft.gz")
                 geolocalfile <- ""
                 
                 if(file.exists(geolocalfile)) {
                   print("localfile found")
                   geo = try(getGEO(filename=geolocalfile, AnnotGPL=FALSE, getGPL = FALSE, GSEMatrix = FALSE), silent = TRUE)
                 } else {
                   geo = try(getGEO(GEO = isolate(GEOID), AnnotGPL=FALSE, getGPL = FALSE, GSEMatrix = FALSE,destdir=tempdir()), silent = TRUE)
                 } 
                 
                 
                 #print("2")
                 if (class(geo) == "try-error") {
                   content = "Most likely GEO data is not in the correct format. Please select another dataset to continue. <p><p>The specific error appears below:<p>"
                   content = paste0(content,  gsub("\n", "<p>",geo[[1]]))
                   createAlert(session, "alert1", alertId = "GSE-error-alert", title = "Error downloading GEO dataset", style = "danger",
                               content = content, append = FALSE, dismiss = TRUE)
                   return(NULL)
                 }
                 
                 array_platform <- data.frame(names(GPLList(geo)))
                 #print("3")
                 # if(length(names(GPLList(geo))) > 1){
                 #   platform.list <- names(GPLList(geo))
                 #   return(myMetaValues$platform.list)
                 # }
                 #print("4")
                 #colnames(array_platform) <- c("Platfrom")
                 myMetaValues$platform.list <- names(GPLList(geo))
                 myMetaValues$platform.list
                 #print("5")
                 #GSM.platforms <- lapply(GSMList(geo),function(x) {Meta(x)$platform})
                 
                 #print("6")
                 #################
                 # require(Biobase)
                 # names(GSMList(geo))
                 # pdata <- data.frame(samples=names(GSMList(geo)))
                 # rownames(pdata) <- names(GSMList(geo))
                 # pheno <- as(pdata,"AnnotatedDataFrame")
                 # eset2 <- new('ExpressionSet',exprs=data.matrix,phenoData=pheno)
                 # Meta(geo)$title
                 # pData(geo[[1]])
                 ################
                 #data.frame(GSM.platforms)
                 #names(GSMList(geo))         
                 #Table(GSMList(geo)[[1]])[1:100,]
                 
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
                 #data.matrix[1:5,1:5] 
                 # boxplot(log2(data.matrix+1))
                 # hist(log2(data.matrix))
                 
                 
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
                 print("285")
                 platform = as.character(sapply(geo, annotation)) 
                 #platform = as.character(names(GPLList(geo))) 
                 print("288")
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
                   
                   #platform.info = getGEO('GPL570',destdir=tempdir())
                   print("303")
                   #print(platform.info)
                   platform.info <- platform.info[!duplicated(platform.info$ID),]
                   print("306")
                   platform.info <- platform.info[complete.cases(platform.info[,1]),]
                   print("308")
                   rownames(platform.info) <- platform.info$ID
                   print("310")
                   check.names = toupper(c("Gene Symbol", "GeneSymbol", "Gene_Symbol","Gene", "Symbol"))
                   
                   n = which(check.names%in%toupper(colnames(platform.info)))
                   geoannotation <- paste0(tempdir(),platform,"_annotation.txt")
                   
                   #if(length(Phenotipic.characteristics) == 0) {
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
                     #  ann3 <- ann3[ncol(ann3)]
                     #ann1 <- match(rownames(datamatrix),rownames(ann))
                     #myMetaValues$annotated = ann3
                     myMetaValues$datamatrix <- ann3
                     myMetaValues$exprs_mat <- ann3
                     myMetaValues$hist <- ann3
                     
                     #return(NULL)
                   } else {
                     m = match(toupper(check.names[n[1]]), toupper(colnames(platform.info)))
                     
                     gene.column = colnames(platform.info)[m]
                     
                     # probeid = platform.info[,"ID"]
                     # probeid <- probeid[complete.cases(probeid)]
                     # rownames(platform.info) <- probeid
                     # common.probes = intersect(row.names(data.matrix), as.character(probeid))
                     # 
                     # n = match(common.probes, probeid)
                     # r = platform.info[n,]
                     # head(r)
                     # 
                     # data.matrix[common.probes,]
                     # platform.info[common.probes,c("ID",gene.column)]
                     
                     symbols = platform.info[,gene.column]
                     platform.info[,gene.column] <- gsub(" ///.*","",symbols)
                     
                     platform.info.v2 <- platform.info[,c("ID",gene.column)]
                     rm(platform.info)
                     # head(platform.info.v2)
                     # 
                     # head(rownames(platform.info))
                     # head(rownames(data.matrix))
                     
                     merged <- merge(x=data.matrix,y=platform.info.v2,by="row.names",by.y=,all.x=T,all.y=F)
                     
                     #merged <- merge(x=data.matrix,y=platform.info.v2[,gene.column],by.x="row.names",by.y=,all.x=T,all.y=F)
                     #merged <- merge(x=data.matrix,y=platform.info.v2,by.x="row.names",by.y=all.x=T,all.y=F)
                     #merged <- merge(x=data.matrix,y=platform.info.v2,by.x="row.names",by.y=gene.column,all.x=T,all.y=F)
                     
                     # write.table(data.matrix,file="tmpgeodata/GSE1009_data.matrix.txt",sep="\t",quote=F)
                     # write.table(platform.info,file="tmpgeodata/GSE1009_platform.info.txt",sep="\t",quote=F)
                    # head(merged)
                     merged <- subset(merged,select=-c(ID))
                     merged[merged==""] <- NA
                     merged <- merged[complete.cases(merged),]

                     merged <- merged[!duplicated(merged[,ncol(merged)]),]
                     
                     rownames(merged) <- merged[,ncol(merged)]

                     # merged <- merged[!duplicated(merged$y),]
                     # merged <- merged[complete.cases(merged),]
                     # rownames(merged) <- merged$y
                     merged <- merged[c(-1)]
                     merged <- merged[c(-ncol(merged))]
                     head(merged)
                   
                     qx <- as.numeric(quantile(merged, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
                     
                     LogC <- (qx[5] > 100) ||  (qx[6]-qx[1] > 50 && qx[2] > 0) ||  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
                     
                     if (LogC) {
                       merged[which(merged <= 0)] <- NaN
                       merged <- log2(merged)
                     }
                     
                     qx <- as.numeric(quantile(data.matrix, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
                     
                     LogC <- (qx[5] > 100) ||  (qx[6]-qx[1] > 50 && qx[2] > 0) ||  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
                     
                     if (LogC) {
                       data.matrix[which(data.matrix <= 0)] <- NaN
                       data.matrix.log2 <- log2(data.matrix)
                     }
                     
                     #head(merged)
                     myMetaValues$datamatrix <- merged
                     myMetaValues$exprs_mat <- merged
                     myMetaValues$hist <- data.matrix.log2
                     
                     rm(data.matrix)
                     rm(merged)
                     rm(data.matrix.log2)
                     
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
                   #  library(data.table)
                     # tstrsplit(x = as.character(Phenotipic.characteristics[1,]),split = ":",fill=NA)
                     # 
                     # 
                     # 
                     # t(regmatches(as.character(Phenotipic.characteristics[1,]), regexpr(":", as.character(Phenotipic.characteristics[1,])), invert = TRUE))
                     
                     #write.table(Phenotipic.characteristics,file="GSE12187_Phenotipic.characteristics.txt",sep="\t")
                     colnames(Phenotipic.characteristics) <- fix.col.names[,1]
                     
                     head(Phenotipic.characteristics)
                     
                     for (i in 1:ncol(Phenotipic.characteristics)) {
                       x<-colnames(Phenotipic.characteristics[i])
                       x<- paste0(x,": ")
                       #print (x)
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
                     
                     # for(n in 1:ncol(Phenotipic.characteristics)){
                     #   for(m in 1:nrow(Phenotipic.characteristics)){
                     #     test <- gsub(Phenotipic.characteristics[n,m],pattern = " ",replacement = "_")
                     #   }
                     # }
                     # gsub(Phenotipic.characteristics[2,2],pattern = " ",replacement = "_")
                     
                     
                     # parsepheno <- as.data.frame(Phenotipic.characteristics) %>% separate(Phenotipic.characteristics,into=c("ID","Name"),sep=":")
                     #               
                     # rownames(parsepheno) <- rownames(Phenotipic.data)
                     # condition <- gsub(unique(parsepheno$ID),pattern=" ",replacement = "_")
                     # 
                     # parsepheno$ID <- NULL
                     # colnames(parsepheno) <- condition
                     myMetaValues$sample.info <- data.frame(Phenotipic.characteristics)
                     #dataframe.expr[[value()]] <<- myMetaValues$exprs_mat
                     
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
  
  
  #########################################################################################################
})

# output$tbl.geo <- renderDataTable({
#   #data.frame(cbind(myMetaValues$analyze,myMetaValues$platform))
#   data.frame(myMetaValues$analyze)
#   myMetaValues$analyze
# },
# options = list(scrollX = TRUE,
#                autoWidth = FALSE
#                )
# )



# observeEvent(input$annotate,ignoreInit = TRUE,{
#   
#   dataCounts = myMetaValues$datamatrix
#   dataCounts <- dataCounts[rowSums(dataCounts) >= input$minRowCount, ]
#   myValues$dataCounts = dataCounts
# })

# output$tbl.datamatrix <- renderDataTable({
#   if(!is.null(myMetaValues$exprs_mat)){
#     data.frame(myMetaValues$exprs_mat)
#   }
# })


output$tbl.datamatrix <- renderDataTable({
  if(!is.null(myMetaValues$annotated)){
    #readAnnnotationInfo()
    data.frame(myMetaValues$annotated)
    myMetaValues$exprs_mat <- myMetaValues$annotated
    #write.csv(data.frame(myMetaValues$exprs_mat),file=paste0("Users/thabib/Docuemnts/Research/",myMetaValues$analyze,"_expr.txt"))
  } else {
    data.frame(myMetaValues$exprs_mat)
    #write.csv(data.frame(myMetaValues$exprs_mat),file=paste0("Users/thabib/Docuemnts/Research/",myMetaValues$analyze,"_expr.txt"))
                
  }
}, 
options = list(scrollX = TRUE))


observeEvent(input$transform,ignoreInit = TRUE,{
  
  datamatrix = myMetaValues$exprs_mat
  log.datamatrix <- log2(datamatrix+1)
  myMetaValues$exprs_mat = log.datamatrix
  
  myMetaValues$hist = log2(myMetaValues$hist+1)
  myMetaValues$flag <- "log2"
})

observeEvent(input$annotation_file,ignoreInit = TRUE,{
  readAnnnotationInfo()
  #myMetaValues$exprs_mat = ann1
})


# output$tbl.geo <- renderDataTable({
#   data.frame(myMetaValues$analyze)
#   
#   myMetaValues$analyze
# })

# output$tbl.sampleinfo <- renderDataTable({
#   #myValues$GEOID
#   #analyzeGEO()
#   myValues$DF
# })

observe({
 # metadata <- readMetaData() ### try reactive?
  session = session
  if(!is.null(myMetaValues$platform.list)){
    
    updateSelectizeInput(session, 'platformlist', choices =  myMetaValues$platform.list[1], server = TRUE)
  }
  if(!is.null(myMetaValues$analyze)){
    #updateSelectizeInput(session, 'platformlist', choices =  myMetaValues$platform.list[1], server = TRUE)
    updateSelectizeInput(session, 'geolist', choices =  myMetaValues$analyze, server = TRUE)
    
  }
  if(!is.null(myMetaValues$annotation)){
    #updateSelectizeInput(session, 'platformlist', choices =  myMetaValues$platform.list[1], server = TRUE)
    updateSelectizeInput(session, 'annot', choices =  myMetaValues$annotation, server = TRUE)
  }
  # if(!is.null(myMetaValues$exprs_mat)){
  #   saveData(myMetaValues$exprs_mat)
  # }
  #write.csv(data.frame(myMetaValues$exprs_mat),file=paste0("Users/thabib/Docuemnts/Research/",myMetaValues$analyze,"_expr.txt"))
  
})

# observeEvent(input$download_sampleinfo, {
#   saveData(myMetaValues$sample.info)
# })

output$download_sampleinfo <- downloadHandler(
  filename = function() {
    paste0(myMetaValues$analyze, "_sampleinfo.txt")
  },
  content = function(file) {
    df <- myMetaValues$sample.info
    if (!is.null(df)) {
      # Export with SampleID as an explicit named first column so it round-trips
      # cleanly when the user opens in Excel and re-uploads.
      out <- cbind(SampleID = rownames(df), df)
      write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }
)

output$download_datamatrix <- downloadHandler(
  
  filename <- function(){
    paste0(myMetaValues$analyze,"_expr.txt")
  },
  content = function(file){
    write.table(myMetaValues$exprs_mat,file,sep="\t",quote=FALSE,col.names = NA)
  }
)

observe({
  myMetaValues$meta <- myMetaValues$sample.info
})

# observeEvent(input$annotation_file,ignoreInit = TRUE,{
#   
#   datamatrix = myMetaValues$exprs_mat
#   myMetaValues$annotated
# })


readSampleInfo <- reactive({
  shiny:: validate(
    need( (!is.null(input$metafile)),
          message = "Please select a file")
  )
  
  inFile <- input$metafile
  if (is.null(inFile))
    return(NULL)
  
  inFile = inFile$datapath  
  
  # select file separator, either tab or comma
  sep = '\t'
  if(length(inFile) > 0 ){
    testSep = read.csv(inFile, header = TRUE, sep = "\t",check.names = FALSE)
    if(ncol(testSep) < 2)
      sep = ','
    header= TRUE
  }
  else
    return(NULL)

  fileContent = read.table(inFile, header = TRUE, sep = "\t",check.names = FALSE                         )
  sampleN = colnames(fileContent)[-1]
  metaData <- gsub(fileContent[,sampleN],pattern=" ",replacement = "_")
  metaData <- data.frame(Condition=sapply(metaData, as.factor ))
  row.names(metaData) <- fileContent[,1]
  myValues$meta = metaData
  myMetaValues$meta = metaData
  #save(metaData,file = paste0(tempdir(),inFile))
  return(metaData)
})

observeEvent(input$upload_newdata, ignoreInit = TRUE, {
  f <- input$upload_newdata
  if (is.null(f)) return(NULL)

  mat <- tryCatch({
    dt <- data.table::fread(f$datapath, header = TRUE, sep = "auto",
                            data.table = FALSE, check.names = FALSE,
                            showProgress = FALSE, fill = TRUE)
    if (nrow(dt) < 2 || ncol(dt) < 2) {
      sendSweetAlert(session, title = "Upload failed",
                     text = "File has fewer than 2 rows or 2 columns.", type = "error")
      return(NULL)
    }
    # Deduplicate and set gene IDs as rownames
    dt <- dt[!duplicated(dt[[1]]), , drop = FALSE]
    rn  <- as.character(dt[[1]])
    dt  <- dt[, -1, drop = FALSE]
    # Keep only numeric columns (drop any trailing annotation columns)
    num_ok <- vapply(dt, is.numeric, logical(1))
    dt <- dt[, num_ok, drop = FALSE]
    if (ncol(dt) == 0) {
      sendSweetAlert(session, title = "Upload failed",
                     text = "No numeric columns found. Ensure the file has sample count columns.",
                     type = "error")
      return(NULL)
    }
    m <- as.matrix(dt)
    rownames(m) <- make.unique(rn)
    storage.mode(m) <- "double"
    m
  }, error = function(e) {
    sendSweetAlert(session, title = "Upload failed",
                   text = conditionMessage(e), type = "error")
    NULL
  })

  if (is.null(mat)) return(NULL)

  # Clear DEG/enrichment state from any previously active dataset
  myMetaValues$DEG            <- NULL
  myMetaValues$contrast       <- NULL
  myMetaValues$go_enrich_bp   <- NULL
  myMetaValues$annotated      <- NULL
  myMetaValues$batchcorrected <- NULL
  myMetaValues$dotplot        <- NULL
  myMetaValues$dotplots       <- NULL

  # Use filename stem as the dataset label
  dataset_label <- tools::file_path_sans_ext(f$name)

  # store_dataset handles dataset_store, dataset_summary, no.of.datasets, and
  # sets exprs_mat / analyze / hist / flag on myMetaValues
  store_dataset(dataset_label, list(counts = mat, metadata = NULL, source = "manual_upload"))

  sendSweetAlert(session, title = "Upload successful",
                 text = paste0("Loaded ", nrow(mat), " genes × ", ncol(mat),
                               " samples from '", f$name, "'. ",
                               "Go to the Sample Info tab to upload group assignments."),
                 type = "success")
})

readAnnnotationInfo <- reactive({
  shiny:: validate(
    need( (!is.null(input$annotation_file)),
          message = "Please select a file")
  )
  annFile <- input$annotation_file
  datamatrix <- myMetaValues$exprs_mat
  if (is.null(annFile))
    return(NULL)
  
  if (is.null(datamatrix))
    return(NULL)
  
  annFile = annFile$datapath  
  ann1 = read.table(annFile, header = TRUE, sep = "\t",check.names = FALSE,row.names=1)
  ann1
  #ann = read.table("/Users/thabib/Downloads/HTA2.0_annotation.txt", header = TRUE, sep = " ",check.names = FALSE,row.names =1)
  #rownames(data.matrix)
  ann2 <- datamatrix[rownames(datamatrix) %in% rownames(ann1),]
  ann3<- merge(ann2,ann1,by="row.names",all=T)
  
  ann3 <- ann3[!duplicated(ann3$Gene_Symbol),]
  
  rownames(ann3) <- ann3$Gene_Symbol
  ann3 <- ann3[,c(-1,-ncol(ann3))]
#  ann3 <- ann3[ncol(ann3)]
  #ann1 <- match(rownames(datamatrix),rownames(ann))
  myMetaValues$annotated = ann3
  return(ann3)
})

observe({
  si <- myMetaValues$sample.info
  if (!is.null(si)) {
    updateSelectizeInput(session, 'cond', choices = colnames(si), server = TRUE)
    # Always refresh ref too — even if cond column name is unchanged across datasets
    # the values (group labels) may be completely different
    cond_sel <- isolate(input$cond)
    if (!is.null(cond_sel) && nzchar(cond_sel) && cond_sel %in% colnames(si)) {
      updateSelectizeInput(session, 'ref',
                           choices = as.character(unique(si[[cond_sel]])),
                           server  = TRUE)
    } else {
      updateSelectizeInput(session, 'ref', choices = character(0), server = TRUE)
    }
  } else {
    updateSelectizeInput(session, 'cond', choices = character(0), server = TRUE)
    updateSelectizeInput(session, 'ref',  choices = character(0), server = TRUE)
  }
})


observeEvent(input$cond, {
  metadata <- myMetaValues$sample.info
  if (!is.null(metadata) && nzchar(input$cond) && input$cond %in% colnames(metadata)) {
    updateSelectizeInput(session, 'ref',
                         choices = as.character(unique(metadata[[input$cond]])),
                         server = TRUE)
  } else {
    updateSelectizeInput(session, 'ref', choices = character(0), server = TRUE)
  }
})

output$tbl.sampleinfo <- renderDataTable({
  input$reset
  if(!is.null(myMetaValues$sample.info)){
    myMetaValues$sample.info
  } else {
  tmp <- readSampleInfo()
  #test = myValues$dataCounts
  #if(!is.null(tmp)) myValues$dataCounts
  if(!is.null(tmp)) myValues$meta
  }
}, 
options = list(scrollX = TRUE))

output$plothist <- renderPlot({
  if (!is.null(myMetaValues$hist)) {
    vals <- as.numeric(myMetaValues$hist)
    vals <- vals[is.finite(vals)]
    if (length(vals) > 1)
      hist(vals, main = isolate(myMetaValues$analyze), xlab = myMetaValues$flag)
  } else if (!is.null(myMetaValues$exprs_mat)) {
    vals <- as.numeric(unlist(myMetaValues$exprs_mat))
    vals <- vals[is.finite(vals)]
    if (length(vals) > 1)
      hist(vals, main = "", xlab = myMetaValues$flag)
  }
})

output$plotpca <- renderPlot({
  if(!is.null(myMetaValues$exprs_mat)){
    mat <- myMetaValues$exprs_mat
    # Replace Inf/-Inf with NA then drop rows with any NA
    mat[!is.finite(mat)] <- NA
    mat <- mat[complete.cases(mat), , drop = FALSE]
    if (nrow(mat) < 3 || ncol(mat) < 2) return(NULL)
    pca <- prcomp(t(mat), scale. = FALSE)
    fviz_pca_ind(pca)
  }
})

output$plotbox <- renderPlot({
  mat <- if (!is.null(myMetaValues$exprs_mat)) myMetaValues$exprs_mat else myMetaValues$batchcorrected
  if (!is.null(mat)) {
    mat[!is.finite(mat)] <- NA
    boxplot(mat, ylab = myMetaValues$flag, outline = FALSE, las = 2, cex.axis = 0.7)
  }
})



library(ellipse)

output$pheatmap <- renderPlot({
  if(!is.null(myMetaValues$exprs_mat)){
    mat <- myMetaValues$exprs_mat
    mat[!is.finite(mat)] <- NA
    # Drop rows with any NA so cor() doesn't produce NaN columns
    mat <- mat[complete.cases(mat), , drop = FALSE]
    # Drop zero-variance rows (all identical values across samples)
    rv <- apply(mat, 1, var, na.rm = TRUE)
    mat <- mat[rv > 0, , drop = FALSE]
    if (nrow(mat) < 10 || ncol(mat) < 2) return(NULL)
    corrmat <- cor(mat, method = "spearman")
    pheatmap::pheatmap(corrmat, main = "Sample Correlation (Spearman)")
  }
})

# output$heatmap <- renderPlot({
#   if(!is.null(myMetaValues$exprs_mat)){
#     
#     expression.matrix <-as.matrix(myMetaValues$exprs_mat)
#     heatmap.2(expression.matrix,key=TRUE,symkey = TRUE,scale="none",key.title=NA,density.info = "none",
#               trace="none",#col=color.palette,breaks=palette.breaks,keysize = 1,key.xlab = "Fold Change",
#               labCol = colnames(expression.matrix),labRow = NA,dendrogram ="none",
#               margins = c(8, 6),cexCol = 1,cexRow=1,Colv=FALSE,srtCol = 45)
#     
#   }
# })


output$tbl.geo <- renderDataTable({
  data.frame(geo_array)
  #data.frame(r1())
})

# output$tbl.currentgeo1 <- renderDataTable({
#   if(!is.null(myMetaValues$analyze)){
#     data.frame(myMetaValues$analyze)
#   }
#   
# })



output$text1 <- renderText({
  no.of.datasets()
})

output$current_geo <- renderText({
  if(!is.null(myMetaValues$analyze)){
    HTML(myMetaValues$analyze)
  }
})

output$current_geo2 <- renderText({
  if(!is.null(myMetaValues$analyze)){
    HTML(myMetaValues$analyze)
  }
})



# session$onSessionEnded(function() { dbDisconnect(con) })  # removed with GEOmetadb


# observe({
#   geo_array <<- myMetaValues$analyze
# })

r1 <- reactive({
  if(length(buffers)==0){
    buffers[1] <<- myMetaValues$analyze
  } else {
    buffers[length(buffers)+1] <<- myMetaValues$analyze
  }
  buffers #return it as dynamic data for plots
})


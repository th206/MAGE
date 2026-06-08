observe({
  readMetaData()
})

readMetaData <- reactive({
  
  # Check if example selected, or if not then ask to upload a file.
  shiny:: validate(
    need( (!is.null(input$metadata)),
          message = "Please select a file")
    )
  
  inFile <- input$metadata
  if (is.null(inFile))
    
    return(NULL)
  
  inFile = inFile$datapath  
  
  # select file separator, either tab or comma
  sep = '\t'
  if(length(inFile) > 0 ){
    testSep = read.csv(inFile, header = input$header, sep = '\t',check.names = FALSE)
    if(ncol(testSep) < 2)
      sep = ','
  }
  else
    return(NULL)
  
  fileContent = read.csv(inFile, header = input$header, sep = sep,check.names = FALSE)
  
  sampleN = colnames(fileContent)[-1]
  metaData <- fileContent[,sampleN]
  metaData <- data.frame(sapply( metaData, as.factor ))
  row.names(metaData) <- fileContent[,1]
  
  myValues$DF = metaData
  
  return(metaData)
})

output$metadata.tbl <- renderDataTable({
  tmp <- readMetaData()
  #test = myValues$dataCounts
  #if(!is.null(tmp)) myValues$dataCounts
  if(!is.null(tmp)) myValues$DF
}, 
options = list(scrollX = TRUE))

myValues <- reactiveValues()

observe({
  metadata <- readMetaData() ### try reactive?
  session = session
  if(!is.null(metadata)){
    
    updateSelectizeInput(session, 'condition', choices =  colnames(metadata), server = TRUE)
  }
  if(!is.null(metadata)){
    updateSelectizeInput(session, 'covariates', choices =  c(" ",colnames(metadata)), server = TRUE)
  }
  if(!is.null(metadata)){
    updateSelectizeInput(session, 'pcacolor', choices =  colnames(metadata), server = TRUE)
    shinyjs::show("pcacolor")
  } else {
    shinyjs::hide("pcacolor")
  }
})

observeEvent(input$condition, {
  metadata <- readMetaData()
  if(!is.null(metadata)) {
    updateSelectizeInput(session, 'reference', choices =  as.character(unique(metadata %>% pull(input$condition))), server = TRUE)
  }
})








observe({
  inputFileReactive()
  
})
  
  inputFileReactive <- reactive({
    #query <- parseQueryString(session$clientData$url_search)
    # Check if example selected, or if not then ask to upload a file.
    shiny:: validate(
      need( (!is.null(input$file1)),
            
            message = "Please select a file")
    )
    
    if (!is.null(input$file1))
      inFile = input$file1$datapath
    
    # select file separator, either tab or comma
    sep = '\t'
    if(length(inFile) > 0 ){
      testSep = read.table(inFile, header = input$header, sep = '\t', check.names = FALSE, quote = input$quote)
      if(ncol(testSep) < 2)
        sep = ','
    }
    else
      return(NULL)

    fileContent = read.table(inFile, header = input$header, sep = sep, check.names = FALSE, quote = input$quote)
    
    sampleN = colnames(fileContent)[-1]
    dataCounts <- fileContent[,sampleN]
    dataCounts <- data.frame(sapply( dataCounts, as.integer ))
    row.names(dataCounts) <- fileContent[,1]
    myValues$dataCounts = as.matrix(dataCounts)
    
    return(dataCounts)
  })
  
    output$tbl.tab1 <- renderDataTable({
    #output$contents <- renderDataTable({
      tmp <- inputFileReactive()
      if(!is.null(tmp)) myValues$dataCounts
    }, 
    options = list(scrollX = TRUE))
    
    observeEvent(input$prefilterCounts,ignoreInit = TRUE,{
      
      dataCounts = inputFileReactive()
      dataCounts <- dataCounts[rowSums(dataCounts) >= input$minRowCount, ]
      myValues$dataCounts = dataCounts
    })
    
    myValues <- reactiveValues()
    
    
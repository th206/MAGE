#source("aux_functions.R")$value
#options(shiny.trace = TRUE)
source("base_functions.R")$value
options(shiny.maxRequestSize=30*1024^2) 
server <- function(input, output,session) {
  
  source("server-inputdata.R",local = TRUE)
  source("server-conditions.R",local = TRUE)
  source("server-metaanalysis.R",local = TRUE)
  source("server-geodownload-rnaseq.R",local = TRUE)  # RNA-seq GEO download (replaces microarray path)
  source("server-mra.R",local = TRUE)
  source("server-mta.R",local = TRUE)
  source("server-bloodgen3.R",local = TRUE)
  source("server-geoaccession.R",local = TRUE)        # kept but observers disabled; remove later
  
  var1 = 0
  value <- reactiveVal(0)
  no.of.datasets <- reactiveVal(0)
  #value(1)
  geo_array <- NULL
  mra_array <- c()
  results_array <- c()
  #global.avg.mod.group <- setNames(data.frame(matrix(ncol = 1,nrow=38)),c("blank"))
  #global.avg.mod.group <- data.frame(matrix(ncol = 1,nrow=38))
  global.avg.mod.group <- NULL
  dataframe.fc <- data.frame()
  dataframe.expr <- NULL
  global.metadata <- NULL
  
  }



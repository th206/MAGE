source("base_functions.R")$value

ui <- fluidPage(title = "Meta Analysis of Gene Expression",
                theme = shinytheme("spacelab"),
                tags$head(tags$style(
                  HTML('
                       #sidebar {
                       background-color: #ffffff;
                       }
                       
                       body, label, input, button, select { 
                       font-family: "Arial";
                       }
                       
                       .btn-file {
                        background-color:#5B81AE; 
                        border-color: #5B81AE; 
                        background: #5B81AE;
                       }
                      
         
                      .bttn-bordered.bttn-sm {
                          width: 200px;
                          text-align: left;
                          margin-bottom : 0px;
                          margin-top : 20px;
                       }
                       '
                  )
                )),

                titlePanel("Meta Analysis of Gene Expression Data"),
                
                useShinyjs(),
                tabsetPanel( #type = "pills",
                  # tabPanel("Visualization", ##changing from tab 2, but still usibg tab2 in other parts of code
                  #          #icon = icon("object-group"),
                  #          icon = icon("image"),
                  #          tabsetPanel(type = "pills",
                  #                      tabPanel("Expression plots",
                  #                               icon = icon("bar-chart-o"),
                  #                               bsAlert("genemessage"),
                  #                               hidden(
                  #                                 div(id = "expression_plots",
                  #                                     h3('Expression Barplot'), 
                  #                                     plotlyOutput("barplot", width = "auto") %>% withSpinner(type = 6)
                  #                                 )),
                  #                               hidden(
                  #                                 div(id = "expression_heatmap",
                  #                                     h3('Expression Heatmap'),
                  #                                     #selectInput("select_z_score", 
                  #                                     #            label = "Standardized scores?", 
                  #                                     #            choices = c("No","Rows z-score", "Columns z-score"), 
                  #                                     #            multiple = FALSE),
                  #                                     iheatmaprOutput("heatmap_expr",height = "auto") %>% withSpinner(type = 6)
                  #                                 )
                  #                               )
                  #                      ),
                  #                      tabPanel("Clustering plots",
                  #                               icon = icon("object-group"),
                  #                               div(id = "cluster_plots",
                  #                                   column(2,
                  #                                          h3('Correlation Heatmap'), 
                  #                                          selectInput("select_clus_type", 
                  #                                                      label = "Cluster correlation", 
                  #                                                      choices = c("Sample","Genes"), 
                  #                                                      multiple = FALSE),
                  #                                          selectInput("select_clus", "Cluster by what genes", 
                  #                                                      c("All genes", "Selected genes"), 
                  #                                                      multiple = FALSE)
                  #                                   ),
                  #                                   column(9,
                  #                                          iheatmaprOutput("heatmap_clus",height = "800px") %>% withSpinner(type = 6)
                  #                                   )
                  #                               )
                  #                      ), tabPanel("PCA plots",
                  #                                  icon = icon("object-group"),
                  #                                  div(id = "pca_plots",
                  #                                      bsAlert("genemessage3"),
                  #                                      column(2,
                  #                                             selectInput("select_pca_type", 
                  #                                                         label = "PCA genes", 
                  #                                                         choices = c("Top 1000 variable genes", "All genes", "Selected genes"), 
                  #                                                         multiple = FALSE),
                  #                                             selectInput("pca_dimensions", 
                  #                                                         label = "Number of dimensions", 
                  #                                                         choices = c("2D", "3D"), 
                  #                                                         multiple = FALSE),
                  #                                             selectInput("pcacolor", "Color samples by", NULL, multiple = FALSE), 
                  #                                             downloadButton("reportPCA", "Generate report",class = "btn-primary")),
                  #                                      column(6,
                  #                                             plotlyOutput("pca_plot",height = "600",width = "600") %>% withSpinner(type = 6)
                  #                                      )
                  #                                  )
                  #                      )
                  #          )
                  # ),
                  
                  
                  # tabPanel("Differential Expression Analysis", 
                  #          icon = icon("flask"),
                  #          column(2,
                  #                 #sidebarPanel(id="sidebar",width = 3,
                  #                 dropdown(label = "Metadata upload",
                  #                          icon = icon("file-excel"),
                  #                          style = "bordered", 
                  #                          status = "primary", 
                  #                          width = "300px",
                  #                          size =  "sm",
                  #                          animate = animateOptions(
                  #                            enter = animations$fading_entrances$fadeInLeft,
                  #                            exit = animations$fading_exits$fadeOutLeft
                  #                          ),
                  #                          # Input: Select a file ----
                  #                          #downloadButton('downloadData', 'Download example metadata file',class = "btn-primary"),
                  #                          fileInput("metadata", "Choose Comma/Tab Separated File",
                  #                                    multiple = FALSE,
                  #                                    accept = c("text/csv",
                  #                                               "text/comma-separated-values,text/plain",
                  #                                               ".csv")),
                  #                          tags$hr(),
                  #                          # Input: Checkbox if file has header ----
                  #                          checkboxInput("header", "Header", TRUE),
                  #                          
                  #                          # Input: Select separator ----
                  #                          radioButtons("sep", "Separator",
                  #                                       choices = c(Comma = ",",
                  #                                                   Semicolon = ";",
                  #                                                   Tab = "\t"),
                  #                                       selected = "\t"),
                  #                          tags$div(
                  #                            HTML(paste(help_text2))
                  #                          )
                  #                 ),
                  #                 dropdown(label = "DE analysis",
                  #                          icon = icon("flask"),
                  #                          style = "bordered", 
                  #                          status = "primary", 
                  #                          width = "300px",
                  #                          size =  "sm",
                  #                          animate = animateOptions(
                  #                            enter = animations$fading_entrances$fadeInLeftBig,
                  #                            exit = animations$fading_exits$fadeOutLeft
                  #                          ),
                  #                          
                  #                          selectInput("condition", "Select condition column for DEA", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                  #                          selectInput("covariates", 
                  #                                      label = "Select covariates for DEA",
                  #                                      choices =  NULL, 
                  #                                      multiple = TRUE), ##need individual selectInputs for each tab
                  #                          verbatimTextOutput("formulatext"),
                  #                          selectInput("reference", "Select reference level for DEA", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                  #                          actionButton("dea", "Perform DEA", class = "btn-primary")
                  #                 ),
                  #                 dropdown(label = "Select Results",
                  #                          icon = icon("table"),
                  #                          style = "bordered", 
                  #                          status = "primary", 
                  #                          width = "300px",
                  #                          size =  "sm",
                  #                          animate = animateOptions(
                  #                            enter = animations$fading_entrances$fadeInLeftBig,
                  #                            exit = animations$fading_exits$fadeOutLeft
                  #                          ),
                  #                          
                  #                          selectInput("deaSelect", "Select results", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                  #                          checkboxInput(inputId="lfc", label = "Perform Log fold change shrinkage", value = FALSE, width = NULL),
                  #                          downloadButton("downloadDEAFiles", "Download DEA Results",class = "btn-primary")
                  #                 ),
                  #                 # dropdown(label = "Volcano plot",
                  #                 #          icon = icon("chart-bar"),
                  #                 #          style = "bordered", 
                  #                 #          status = "primary", 
                  #                 #          width = "300px",
                  #                 #          size =  "sm",
                  #                 #          animate = animateOptions(
                  #                 #            enter = animations$fading_entrances$fadeInLeftBig,
                  #                 #            exit = animations$fading_exits$fadeOutLeft
                  #                 #          ),
                  #                 #          numericInput("log2FoldChange", "log2FoldChange  cut-off:", value = 0, min = 0, max = 10, step = 0.1),
                  #                 #          numericInput("padj", "P adjusted cut-off:", 0.01, min = 0, max = 1,step = 0.1)
                  #                 # ),
                  #                 dropdown(label = "Generate report",
                  #                          icon = icon("file-code"),
                  #                          style = "bordered", 
                  #                          status = "primary", 
                  #                          width = "300px",
                  #                          size =  "sm",
                  #                          animate = animateOptions(
                  #                            enter = animations$fading_entrances$fadeInLeftBig,
                  #                            exit = animations$fading_exits$fadeOutLeft
                  #                          ),
                  #                          downloadButton("reportDEA", "Download Report",class = "btn-primary")
                  #                 )
                  #          ),
                  #          column(10,
                  #                 tabsetPanel(type = "pills",
                  #                             id = "DEA",
                  #                             tabPanel("Metadata",
                  #                                      tags$hr(),
                  #                                      DT::dataTableOutput('metadata.tbl')
                  #                             ), 
                  #                             tabPanel("DEA results",
                  #                                      tags$hr(),
                  #                                      DT::dataTableOutput('dea.results') 
                  #                             ),
                  #                             tabPanel("Volcano plot",
                  #                                      tags$hr(),
                  #                                      plotlyOutput('volcanoplot') %>% withSpinner(type = 6)
                  #                             )
                  #                 )
                  #          )
                  # ),
                  
                  
                  
                  
                  ##################### meta analysis ################################

                  tabPanel("GEO Data Browser",
                           icon = icon("database"),
                           column(2,

                                  fluidRow(
                                    column(width = 12,
                                           h5("Keyword Search",style="bold"),
                                           textInput("search",label="E.g. Nephropathy or LDLR or PCSK9"),
                                    )
                                  ),
                                  fluidRow(align="justify",
                                    column(width = 6,
                                           actionButton("searchgeo", "Search GEO",style='padding:4px; font-size:80%'),
                                    ),
                                    column(width = 6,align="right",
                                           actionButton("reset", "Reset",style='padding:4px; font-size:80%'),
                                    )
                                  ),

                                  hr(),
                                  actionButton("analyzeSelected", "Select Dataset to Analyze"),

                                  p("Search queries NCBI GEO in real-time via E-utilities."),
                                  p("Results are filtered to RNA-seq studies only."),
                                  
                                  hr(),
                                  p("OR upload expression data to include in the meta analysis (tab/CSV Format) "),
                                  
                                  fluidRow(
                                    column(width = 12,
                                           fileInput("upload_newdata",
                                                     "Upload expression data to analyze in Tab/CSV Format",
                                                     multiple = FALSE, accept = c("text/csv","text/comma-separated-values,text/plain",".csv"))
                                    ),
                                    # column(width = 6,
                                    #        searchInput(
                                    #          inputId = "search_geoaccession",
                                    #          placeholder = "Search by GEO Accesion ID",
                                    #          btnSearch = icon("search"),
                                    #          width = "900px"
                                    #          )
                                    #        ),
                                  ),


                           ),
                           column(8,

                                  tabsetPanel(type = "pills",
                                              id = "meta",
                                              tabPanel("Search-list",
                                                       fluidRow(
                                                         column(width = 12,
                                                                DT::dataTableOutput('tbl.searchlist'),
                                                         ),), br(),br(),p(),
                                                         # fluidRow(
                                                         #   column(width = 6,
                                                         #          fileInput("upload_newdata",
                                                         #                    "Upload expression data to analyze in Tab/CSV Format",
                                                         #                    multiple = FALSE, accept = c("text/csv","text/comma-separated-values,text/plain",".csv"))
                                                         #   ),
                                                         #   # column(width = 6,
                                                         #   #        searchInput(
                                                         #   #          inputId = "search_geoaccession",
                                                         #   #          placeholder = "Search by GEO Accesion ID",
                                                         #   #          btnSearch = icon("search"),
                                                         #   #          width = "900px"
                                                         #   #          )
                                                         #   #        ),
                                                         #    ),
                                              ),

                                              tabPanel("Plots",
                                                       fluidRow(
                                                         column(width = 6,
                                                                h3("Histogram"),
                                                                 jqui_resizable(
                                                                   plotOutput("plothist", height = "300",
                                                                              dblclick = "plothist_dblclick",
                                                                              click = "table_or_click"
                                                                              )
                                                                  )
                                                         ),
                                                         column(width = 6,
                                                                h3("Boxplot"),
                                                                jqui_resizable(
                                                                  plotOutput("plotbox", height = "300"),
                                                                )
                                                         )
                                                       ),
                                                       fluidRow(
                                                         column(width = 6,
                                                                h3("PCA"),
                                                                jqui_resizable(
                                                                  plotOutput("plotpca", height = "300",
                                                                             dblclick = "plothist_dblclick",
                                                                             click = "table_or_click"
                                                                  )
                                                                )
                                                         ),
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("pheatmap", height = "300"),
                                                                )
                                                         )
                                                       ),
                                                       fluidRow(
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("heatmap", height = "300"),
                                                                )
                                                         ),
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("plotpca1", height = "300",
                                                                             dblclick = "plothist_dblclick",
                                                                             click = "table_or_click"
                                                                  )
                                                                )
                                                         )
                                                       )
                                                      ),

                                              tabPanel("Datasets",
                                                       fluidRow(
                                                         column(width = 12,
                                                                h5("Loaded Datasets"),
                                                                p("Click a row to inspect it in the Sample Info / Data Matrix tabs."),
                                                                DT::dataTableOutput('tbl.loaded_datasets'),
                                                                br(),
                                                                actionButton("removeDataset", "Remove Selected",
                                                                             class = "btn-danger btn-sm",
                                                                             icon  = icon("trash"))
                                                         )
                                                       )
                                                       ),
                                              tabPanel("Sample Info",
                                                       fluidRow(
                                                         column(width = 5),
                                                         column(width = 2, verbatimTextOutput("current_geo",placeholder = FALSE)),
                                                         column(width = 5),
                                                       ),
                                                       DT::dataTableOutput('tbl.sampleinfo'),
                                                       uiOutput("metadata_ui"),
                                                       hr(),
                                                       fluidRow(
                                                         column(width = 5,
                                                                downloadButton('download_sampleinfo', "Download sample info (to edit)"),
                                                                br(), br(),
                                                                tags$p(tags$small(
                                                                  "Download the table above, open in Excel or a text editor, ",
                                                                  "and simplify the group labels ",
                                                                  "(e.g. rename 'EV-1', 'EV-2', 'EV-3' all to 'EV'). ",
                                                                  "Then upload the modified file on the right."
                                                                ))
                                                         ),
                                                         column(width = 5,
                                                                fileInput("upload_sampleinfo",
                                                                          "Upload modified sample info (Tab-separated or CSV)",
                                                                          multiple = FALSE,
                                                                          accept = c("text/csv",
                                                                                     "text/comma-separated-values,text/plain",
                                                                                     ".csv", ".txt", ".tsv")),
                                                                tags$p(tags$small(
                                                                  tags$strong("Format: "),
                                                                  "First column = sample ID ",
                                                                  "(must match column names of the expression matrix). ",
                                                                  "Remaining columns = condition / covariate labels."
                                                                ))
                                                         )
                                                       )
                                                      ),
                                              tabPanel("Data Matrix",
                                                       fluidRow(
                                                         column(width = 5),
                                                         column(width = 2, verbatimTextOutput("current_geo2",placeholder = FALSE)),
                                                         column(width = 5),
                                                       ),
                                                       DT::dataTableOutput('tbl.datamatrix'),
                                                       actionButton("transform", "Log2 transform"),
                                                       uiOutput("annotation_ui"),
                                                       downloadButton('download_datamatrix',"Download the expression matrix")
                                              )
                                  )
                           )
                  ),
                  
                  
                  ################### meta analysis ENDS ##############################
                  ################### Modular Repertoire Analysis STARTS #####################
                  tabPanel("Differential Expression Analysis", ##changing from tab 2, but still usibg tab2 in other parts of code
                           #icon = icon("object-group"),
                           icon = icon("braille"),
                           column(2,
                                  # dropdown(label="Upload Analysis",
                                  #          icon = icon("upload"),
                                  #          style = "bordered",
                                  #          status = "primary",
                                  #          width = "300px",
                                  #          size = "sm",
                                  #          animate = animateOptions(
                                  #            enter = animations$fading_entrances$fadeInLeftBig,
                                  #            exit = animations$fading_exits$fadeOutLeft
                                  #          radioButtons(inputId = "batchcorrect",
                                  #                       label = h4("Please select a method"),
                                  #                       choices = list("ComBat" = 1, "Covariates" = 2),
                                  #          ),
                                  # ),
                                  dropdown(label = "Diff. Expression",
                                           icon = icon("flask"),
                                           style = "bordered", 
                                           status = "primary", 
                                           width = "300px",
                                           size =  "sm",
                                           animate = animateOptions(
                                             enter = animations$fading_entrances$fadeInLeftBig,
                                             exit = animations$fading_exits$fadeOutLeft
                                           ),
                                           
                                           selectInput("cond", "Select condition level", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                                           # selectInput("covariates", 
                                           #             label = "Select covariates for DEA",
                                           #             choices =  NULL, 
                                           #             multiple = TRUE), ##need individual selectInputs for each tab
                                           # verbatimTextOutput("formulatext"),
                                           selectInput("ref", "Select reference level", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                                           actionButton("mra", "Perform DEA", class = "btn-primary")
                                  ),
                                  dropdown(label = "Meta Analysis",
                                           icon = icon("cogs"),
                                           style = "bordered", 
                                           status = "primary", 
                                           width = "300px",
                                           size =  "sm",
                                           animate = animateOptions(
                                             enter = animations$fading_entrances$fadeInLeftBig,
                                             exit = animations$fading_exits$fadeOutLeft
                                           ),
                                           fileInput("metaExpr", "Upload merged expression matrix (from previous session)",
                                                     multiple = FALSE,
                                                     accept = c("text/plain", "text/csv", ".txt", ".csv", ".gz")),
                                           fileInput("metaSampleInfo", "Upload combined sample info (from previous session)",
                                                     multiple = FALSE,
                                                     accept = c("text/csv", "text/plain",
                                                                ".csv", ".txt")),
                                           tags$hr(),
                                           selectInput("metacond", "Select condition level", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                                           selectInput("metacovariates", 
                                                       label = "Select covariates (e.g. Batch)",
                                                       choices =  NULL, 
                                                       multiple = TRUE),
                                           selectInput("metaref", "Select reference level", NULL, multiple = FALSE), ##need individual selectInputs for each tab
                                           tags$hr(),
                                           checkboxInput("batchcorrect", "Batch Correct", TRUE),
                                           checkboxInput("autobatch", "Auto detect number of batches", TRUE),
                                           numericInput("BatchCount",label="(Optional) Number of batches in the dataset",
                                                        min=0,value=0),
                                           tags$hr(),
                                           checkboxInput("networkanalysis", "Gene Regulatory Network Analysis", TRUE),
                                           numericInput("pvaluecutoff",label="P-value cutoff for statistically significant network edges (default: p<10−7)",
                                                        min=0,max=0.0000001,value=0.0000001),
                                           
                                           actionButton("mta", "Perform Meta-Analysis", class = "btn-primary")
                                  ),
                                  dropdown(label="Upload Analysis",
                                           icon = icon("upload"),
                                           style = "bordered",
                                           status = "primary",
                                           width = "300px",
                                           size = "sm",
                                           animate = animateOptions(
                                             enter = animations$fading_entrances$fadeInLeftBig,
                                             exit = animations$fading_exits$fadeOutLeft
                                           ),
                                           fileInput("batchanalysis", "Choose rData ...",
                                                     multiple = FALSE,
                                                     accept = c("text/csv",
                                                                "text/comma-separated-values,text/plain",
                                                                ".csv")),
                                           radioButtons(inputId = "batchcorrect",
                                                        label = h4("Please select a method for batch correction"),
                                                        choices = list("ComBat" = 1, "Covariates" = 2),
                                                        selected = 1
                                           ),
                                  ),
                           ), #first column ends
                           column(8,
                                  
                                  tabsetPanel(type = "pills",
                                              id = "mra_page",
                                              tabPanel("DE Results",
                                                       fluidRow(
                                                         column(width = 6,
                                                                selectInput("contrast", "Select contrast", NULL, multiple = FALSE) 
                                                         )
                                                       ),
                                                       h5("All genes (ranked by significance)"),
                                                       DT::dataTableOutput('tbl.test'),
                                                       hr(),
                                                       h5("Significant DEGs (|logFC| ≥ 0.585, P < 0.05)"),
                                                       DT::dataTableOutput('tbl.deg'),
                                                       downloadButton('download_deg',"Download DEG table")
                                              ),
                                              
                                              tabPanel("GSEA",value = "gsea",
                                                       # fluidRow(
                                                       #   column(width = 6,
                                                       #          selectInput("contrast2", "Select contrast", NULL, multiple = FALSE) 
                                                       #   )
                                                       # ),
                                                       DT::dataTableOutput('tbl.gsea'), 
                                                       downloadButton('download_gsea',"Download GSEA result")
                                              ),
                                              
                                              
                                              tabPanel("Enrichment Analysis",
                                                       fluidRow(
                                                         column(width = 12,
                                                           actionButton("run_go_enrichment", "Run GO Enrichment",
                                                                        icon = icon("play"),
                                                                        class = "btn-success"),
                                                           tags$small(class = "text-muted",
                                                             " Run after selecting a contrast in DE Results.")
                                                         )
                                                       ),
                                                       br(),
                                                       fluidRow(
                                                         p("Click to generate plots for BP"),
                                                         column(width = 6,
                                                                
                                                                actionButton("bpdot", "Dot Plot", class = "btn-primary"),
                                                                jqui_resizable(
                                                                  plotOutput("plotbpdot", width = "100%",
                                                                             click = "plot_click",
                                                                  ), #%>% withSpinner(color="#0dc5c1"),
                                                                )
                                                         ),

                                                         column(width = 6,
                                                                actionButton("bpnet", "Net plot", class = "btn-primary"),
                                                                jqui_resizable(
                                                                  plotOutput("plotbpnet", height = "500",
                                                                             click = "plot_click",
                                                                             # hover = hoverOpts(
                                                                             #   id = "plot_hover"
                                                                             # )
                                                                  ),# %>% withSpinner(color="#0dc5c1"),
                                                                )
                                                         )
                                                       ),
                                                       
                                                       
                                                       fluidRow(
                                                         
                                                         column(width = 12,
                                                                # h3("Volcano"),
                                                                jqui_resizable(
                                                                  plotOutput("plotmf1", height = "500",
                                                                             click = "plot_click",
                                                                             # hover = hoverOpts(
                                                                             #   id = "plot_hover"
                                                                             # )
                                                                  ),
                                                                ) 
                                                         )
                                                       ),
                                                       
                                                       fluidRow(
                                                         column(width = 6,
                                                                h3("KEGG Pathways"),
                                                                DT::dataTableOutput('tbl.enrichKegg'),
                                                         ),
                                                         column(width = 6,
                                                                # h3("Volcano"),
                                                                jqui_resizable(
                                                                  plotOutput("plotkegg", height = "500",
                                                                             click = "plot_click",
                                                                             # hover = hoverOpts(
                                                                             #   id = "plot_hover"
                                                                             # )
                                                                  ),
                                                                ) 
                                                         )
                                                       ),
                                                       downloadButton('download_enrich',"Download enrichment analysis results")
                                              ),
                                              
                                              
                                              
                                              tabPanel("Module Repertoire",

                                                       # ── DC Module Repertoire (primary) ────────────────
                                                       h4("DC Module Repertoire Analysis"),
                                                       p(style = "color:#666; font-size:0.9em;",
                                                         "Based on the DC_ModuleGen3 gene list (Chaussabel lab). ",
                                                         "Modules A1–A38 represent biological functional clusters across blood cell types."),
                                                       fluidRow(
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("plotmra", height = "350",
                                                                             dblclick = "plotmra_dblclick",
                                                                             click = "table_or_click")
                                                                )
                                                         ),
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("plotavg", height = "600",
                                                                             brush = "plot_brush",
                                                                             dblclick = "plot_dblclick",
                                                                             click = "table_or_click")
                                                                )
                                                         )
                                                       ),
                                                       fluidRow(
                                                         column(width = 3, verbatimTextOutput("hover_info")),
                                                         column(width = 3, DT::dataTableOutput("dto"))
                                                       ),
                                                       fluidRow(
                                                         column(width = 12,
                                                                downloadButton("download_mod_table",
                                                                               "Download DC modular repertoire table (rData)")
                                                         )
                                                       ),

                                                       tags$hr(),

                                                       # ── Module A1-A38 biological annotation ──────────
                                                       h4("Module Biological Annotations (A1–A38)"),
                                                       p(style = "color:#666; font-size:0.9em;",
                                                         "Summary of biological functions for each cluster shown in the heatmap above."),
                                                       DT::dataTableOutput("tbl_module_ann"),

                                                       tags$hr(),

                                                       # ── BloodGen3Module (optional, broader modules) ───
                                                       tags$details(
                                                         tags$summary(
                                                           tags$b("BloodGen3Module Analysis"),
                                                           tags$span(style = "color:#888; font-size:0.85em; margin-left:8px;",
                                                                     "(optional — broader blood transcriptomics modules, useful for non-immune datasets)")
                                                         ),
                                                         br(),
                                                         fluidRow(
                                                           column(width = 3,
                                                                  tags$label("Active contrast (from DE Results tab):"),
                                                                  verbatimTextOutput("bg3_contrast_display", placeholder = TRUE),
                                                                  tags$hr(),
                                                                  sliderInput("bg3_fc", "Fold change threshold",
                                                                              min = 1, max = 3, value = 1.5, step = 0.1),
                                                                  numericInput("bg3_pval", "P-value threshold",
                                                                               value = 0.1, min = 0.001, max = 0.5, step = 0.01),
                                                                  checkboxInput("bg3_fdr", "Use FDR correction", value = FALSE),
                                                                  br(),
                                                                  actionButton("run_bloodgen3", "Run BloodGen3Module",
                                                                               class = "btn-primary btn-block",
                                                                               icon = icon("play")),
                                                                  br(), br(),
                                                                  downloadButton("download_bloodgen3", "Download results (CSV)")
                                                           ),
                                                           column(width = 9,
                                                                  jqui_resizable(
                                                                    plotOutput("plot_bloodgen3_fingerprint", height = "600")
                                                                  )
                                                           )
                                                         )
                                                       )

                                              ),

                                              tabPanel("Plots",

                                                       fluidRow(
                                                         column(width = 12,
                                                                jqui_resizable(
                                                                  plotOutput("plotvolcano", height = "500",
                                                                             click = "plot_click")
                                                                )
                                                         )
                                                       ),
                                                       fluidRow(
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("heatmap.all", height = "600",
                                                                             brush = "plot_brush",
                                                                             dblclick = "plot_dblclick",
                                                                             click = "table_or_click")
                                                                )
                                                         ),
                                                         column(width = 6,
                                                                jqui_resizable(
                                                                  plotOutput("heatmap.corrected", height = "600",
                                                                             brush = "plot_brush",
                                                                             dblclick = "plot_dblclick",
                                                                             click = "table_or_click")
                                                                )
                                                         )
                                                       ),
                                                       fluidRow(
                                                         column(width = 6,
                                                                verbatimTextOutput("hover_info1")
                                                         )
                                                       ),
                                                       downloadButton("download_plots", "Download the plots"),

                                              ),
                                              
                                              tabPanel("Metadata",
                                                       #DTOutput('tbl.metadata'),
                                                       DT::dataTableOutput('tbl.metadata'), 
                                                       downloadButton('download_metadata',"Download metadata"),
                                                       downloadButton('download_metadata_expr',"Download expression matrix")
                                              )
                                              

                                  )
                           )
                  ),
                  
                  ################### Modular Repertoire Analysis ENDS #####################

                  tabPanel("Help", ##changing from tab 2, but still usibg tab2 in other parts of code
                           #icon = icon("object-group"),
                           icon = icon("book"),
                           tabsetPanel(type = "pills",
                                       tabPanel("Vignette", 
                                                icon = icon("book"),
                                                includeMarkdown("help.Rmd")
                                       ),
                                       tabPanel("Tutorial",
                                                icon = icon("book"),
                                                #includeHTML("MetaAnalysis_Tutorial.html")
                                       ),
                                       tabPanel("References",
                                                icon = icon("book"),
                                                includeMarkdown("References.Rmd")
                                       )
                           )
                  ),
                  
                  column(8,hr(),
                  mainPanel(
                    dataTableOutput("contents")
                    #withSpinner(tableOutput("contents"))
                  )
                   #      withSpinner(dataTableOutput("contents"))
                  )# 
                )       
)


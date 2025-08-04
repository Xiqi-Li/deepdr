# This is the user-interface definition of a Shiny web application. You can
# run the application by clicking 'Run App' above.

library("htmltools")
library("htmlwidgets")
library("rintrojs")
library("shiny")
library("shinyBS")
library("shinydashboardPlus")
library("shinycssloaders")
library("shinydashboard")
library("shinyWidgets")
library("plotly")
library("DT")
library("VennDiagram")
library("rcdk")
library("tidyr")
library("visNetwork")
library("stringr")
library("dplyr")
library("shinycssloaders")
library("shinyjs")
library("igraph")
library("zip")
library("stats")

ui <- htmlTemplate(
  "index.html",
  privacytag1 = actionLink(
    inputId = "privacytag1",
    label = "Privacy Policy",
    style = "color:white;border-bottom: 1px solid #a9529e;"
  ),
  
  #Input Reset Buttons
  Reset = actionBttn(
    inputId = "Reset",
    label = "Reset File Upload",
    size = "sm",
    style = "material-flat",
  ),
  Reset.p = actionBttn(
    inputId = "Reset.p",
    label = "Reset File Upload",
    size = "sm",
    style = "material-flat",
  ),
  
  #Show description for each plot
  # Table1-1: nn.table.q
  # Figure1-3: nn.network.q
  nnboth1 = circleButton(
    inputId = "nnboth1",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  nnboth3 = circleButton(
    inputId = "nnboth3",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  
  helptab3p1 = actionLink(inputId = "helptab3p1", label = "Input Data Format"),
  helptab1p1 = actionLink(inputId = "helptab1p1", label = "Find Similar Samples (Find Sample)"),
  helptab2p1 = actionLink(inputId = "helptab2p1", label = "Predict Drug Response (Find Drug)"),
  helptab4p1 = actionLink(inputId = "helptab4p1", label = "Analyze TCGA Predictions"),
  
  helptab3p2 = actionLink(inputId = "helptab3p2", label = "Input Data Format"),
  helptab1p2 = actionLink(inputId = "helptab1p2", label = "Find Similar Samples (Find Sample)"),
  helptab2p2 = actionLink(inputId = "helptab2p2", label = "Predict Drug Response (Find Drug)"),
  helptab4p2 = actionLink(inputId = "helptab4p2", label = "Analyze TCGA Predictions"),
  
  helptab3p3 = actionLink(inputId = "helptab3p3", label = "Input Data Format"),
  helptab1p3 = actionLink(inputId = "helptab1p3", label = "Find Similar Samples (Find Sample)"),
  helptab2p3 = actionLink(inputId = "helptab2p3", label = "Predict Drug Response (Find Drug)"),
  helptab4p3 = actionLink(inputId = "helptab4p3", label = "Analyze TCGA Predictions"),
  
  helptab3p4 = actionLink(inputId = "helptab3p4", label = "Input Data Format"),
  helptab1p4 = actionLink(inputId = "helptab1p4", label = "Find Similar Samples (Find Sample)"),
  helptab2p4 = actionLink(inputId = "helptab2p4", label = "Predict Drug Response (Find Drug)"),
  helptab4p4 = actionLink(inputId = "helptab4p4", label = "Analyze TCGA Predictions"),
  
  helptab3p5 = actionLink(inputId = "helptab3p5", label = "Input Data Format"),
  helptab1p5 = actionLink(inputId = "helptab1p5", label = "Find Similar Samples (Find Sample)"),
  helptab2p5 = actionLink(inputId = "helptab2p5", label = "Predict Drug Response (Find Drug)"),
  helptab4p5 = actionLink(inputId = "helptab4p5", label = "Analyze TCGA Predictions"),
  
  helptab3p6 = actionLink(inputId = "helptab3p6", label = "Input Data Format"),
  helptab1p6 = actionLink(inputId = "helptab1p6", label = "Find Similar Samples (Find Sample)"),
  helptab2p6 = actionLink(inputId = "helptab2p6", label = "Predict Drug Response (Find Drug)"),
  helptab4p6 = actionLink(inputId = "helptab4p6", label = "Analyze TCGA Predictions"),
  
  help_input1 = actionLink(
    inputId = "help_input1",
    label = "Learn more about input data format and download examples",
    style = "color:blueviolet;
                                         border-bottom: 1px solid #a9529e;"
  ),
  help_input2 = actionLink(
    inputId = "help_input2",
    label = "Learn more about input data format and download examples",
    style = "color:blueviolet;
                                         border-bottom: 1px solid #a9529e;"
  ),
  
  pdboth1 = circleButton(
    inputId = "pdboth1",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  pdboth2 = circleButton(
    inputId = "pdboth2",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  pdboth3 = circleButton(
    inputId = "pdboth3",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  pdboth5 = circleButton(
    inputId = "pdboth5",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  pdboth6 = circleButton(
    inputId = "pdboth6",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  
  #NEW MODAL
  pdboth6sub = circleButton(
    inputId = "pdboth6sub",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
  pdboth7 = circleButton(
    inputId = "pdboth7",
    icon = icon("circle-question"),
    style = "color:darkblue; margin-bottom: 0.9vh;"
  ),
 
##################Module1:Nearest Neighbors:##################
  #####Upload both files#####
  submitmodel = actionBttn(
    inputId = "submitmodel",
    label = "Submit",
    size = "md",
    icon = icon("play-circle"),
    style = "material-flat",
    color = "royal"
  ),
  
  submitexample = actionBttn(
    inputId = "submitexample",
    label = "Run Example",
    size = "md",
    icon = icon("rocket"),
    style = "material-flat",
    color = "primary"
  ),
  
  mut_upload = fileInput(
    "mut_data",
    NULL,
    multiple = FALSE,
    accept = c("text/csv",".maf",
               "text/comma-separated-values,text/plain",
               ".csv"),
    width = "100%"
  ),
  
  gene_list = textAreaInput(
    "gene_list",
    label = "",
    width = "100%",
    height = "200px",
    placeholder = "Enter each gene symbol on a new line, like this:\nCDK4\nCDK6\nCCND1\n\nMake sure mutations are identified via WES or WGS, not targeted gene panels. Genes not listed are treated as wild-type."
  ),
  exp_upload = fileInput(
    "exp_data",
    NULL,
    multiple = FALSE,
    accept = c("text/csv",
               "text/comma-separated-values,text/plain",
               ".csv"),
    width = "100%"
  ),
  
  exp_type = prettyRadioButtons(
    "exp_type",
    label = "Data Type",
    choices = c("FPKM", "TPM"),
    inline = TRUE,
    shape = "square",
    selected =  "TPM"
  ),
  
  log_transform = prettyRadioButtons(
    "log_transform",
    label = "Log Transformed (log2(data+1))?",
    choiceNames = c("Yes", "No"),
    choiceValues = c(1, 2),
    inline = TRUE,
    shape = "square",
    selected = 1
  ),
  
  
  cell_type = prettyRadioButtons(
    inputId = "cell_type1",
    label = "",
    choiceNames = c("Cell line", "Tumor"),
    choiceValues = c("CCLE", "TCGA"),
    inline = TRUE,
    shape = "square",
    selected = "CCLE"
  ),
  
  #Show upload sample types
  text.nn = textOutput("text.nn"),
  
  #Show results:
  nn.table.both = shinycssloaders::withSpinner(dataTableOutput("nn.table.both")),
  nn.network.both = shinycssloaders::withSpinner(visNetworkOutput("nn.network.both")),
  download.nn.network = downloadButton(outputId = "download.nn",
                                       label = "Download network files",
                                       icon = shiny::icon("download")),
  

  ####################################################################################################
  #Tab2:Prediction:
  #####Upload both files#####
  submitmodel.p = actionBttn(
    inputId = "submitmodel.p",
    label = "Submit",
    size = "md",
    icon = icon("play-circle"),
    style = "material-flat",
    color = "royal"
  ),
  submitexample.p = actionBttn(
    inputId = "submitexample.p",
    label = "Run Example",
    size = "md",
    icon = icon("rocket"),
    style = "material-flat",
    color = "primary"
  ),
  #example ID--> example.pd.both
  
  mut_upload.p = fileInput(
    "mut_data.p",
    NULL,
    multiple = FALSE,
    accept = c("text/csv",".maf",
               "text/comma-separated-values,text/plain",
               ".csv"),
    width = "100%"
  ),
  
  gene_list.p = textAreaInput(
    "gene_list.p",
    label = "",
    width = "100%",
    height = "200px",
    placeholder = "Enter each gene symbol on a new line, like this:\nCDK4\nCDK6\nCCND1\n\nMake sure mutations are identified via WES or WGS, not targeted gene panels. Genes not listed are treated as wild-type."
  ),
  exp_upload.p = fileInput(
    "exp_data.p",
    NULL,
    multiple = FALSE,
    accept = c("text/csv",
               "text/comma-separated-values,text/plain",
               ".csv"),
    width = "100%"
  ),
  
  exp_type.p = prettyRadioButtons(
    "exp_type.p",
    label = "Data Type",
    choices =
      c("FPKM", "TPM"),
    inline = TRUE,
    shape = "square",
    selected =  "TPM"
  ),
  
  log_transform.p = prettyRadioButtons(
    "log_transform.p",
    label = "Log Transformed (log2(data+1))?",
    choiceNames = c("Yes", "No"),
    choiceValues = c(1, 2),
    inline = TRUE,
    shape = "square",
    selected = 1
  ),
  
  
  cell_type.p = prettyRadioButtons(
    "cell_type1.p",
    label = "",
    choiceNames = c("Cell line", "Tumor"),
    choiceValues = c("CCLE", "TCGA"),
    inline = TRUE,
    shape = "square",
    selected = "CCLE"
  ),
  
  #Show prediction model
  text.model = textOutput("text.model"),
  
  #Show results:
  pd.table.both = shinycssloaders::withSpinner(dataTableOutput("pd.table.both")),
  pd.waterfall.both = shinycssloaders::withSpinner(plotlyOutput("pd.waterfall.both")),
  pd.structure.both = shinycssloaders::withSpinner(imageOutput("pd.structure.both")),
  pd.drug.info.both = shinycssloaders::withSpinner(plotOutput("pd.drug.info.both")),
  pd.density.both = shinycssloaders::withSpinner(plotlyOutput("pd.density.both")),
  pd.box.plot.both = shinycssloaders::withSpinner(plotlyOutput("pd.box.plot.both")),
  pd.network.both = shinycssloaders::withSpinner(visNetworkOutput("pd.network.both")),
  
  #new figure to show sub box plot
  pd.cancer.select.both = selectInput(
    inputId = "pd.cancer.select.both",
    label = "Select a Cancer Type",
    choices = character(0),
    width = "100%"
  ),
  pd.sub.box.plot.both = shinycssloaders::withSpinner(plotlyOutput("pd.sub.box.plot.both")),
  
  pd.network.both = shinycssloaders::withSpinner(visNetworkOutput("pd.network.both")),
  download.pd.network = downloadButton(outputId = "download.pd",
                                     label = "Download network files",
                                     icon = shiny::icon("download")),


######Tab3: TCGA drug prediction#######

tcga_project = selectizeInput(inputId = "tcga_project",label = NULL, choices = NULL,
                              selected = NULL,
                              options = list(placeholder = "Please select a TCGA project (e.g. PanCan)", maxItems = 1),
                              multiple = TRUE,width = "100%"),

gene_status1 = selectizeInput(inputId = "gene_status1",label = NULL,  choices = NULL, selected = NULL,
                                multiple = TRUE,
                                options = list(placeholder = "e.g. 'TP53_mut' or MET_exp_high' or 'MET_exp_low'", maxItems = 1),
                                width = "100%"),
gene_status2 = selectizeInput(inputId = "gene_status2",label = NULL,  choices = NULL, selected = NULL,
                                multiple = TRUE,
                                options = list(placeholder = "e.g. 'TP53_mut' or MET_exp_high' or 'MET_exp_low'", maxItems = 1),
                                width = "100%"),
#Show Panel 3-1 title
tcga_sumTable_title = textOutput("tcga_sumTable_title"),
tcga_sumTable = shinycssloaders::withSpinner(dataTableOutput("tcga_sumTable")),
tcga_table1 = shinycssloaders::withSpinner(dataTableOutput("tcga_table1")),
tcga_boxplot1 = shinycssloaders::withSpinner(plotlyOutput("tcga_boxplot1")),
download.boxPlot = downloadButton(outputId = "download.boxPlot",
                                     label = "Download TCGA file",
                                     icon = shiny::icon("download")),

#Help msg for figures -->Fig3-1 - Fig3-3
tcga_sumTable_help = circleButton(
  inputId = "tcga_sumTable_help",
  icon = icon("circle-question"),
  style = "color:darkblue; margin-bottom: 0.9vh;"
),
tcga_table_help1 = circleButton(
  inputId = "tcga_table_help1",
  icon = icon("circle-question"),
  style = "color:darkblue; margin-bottom: 0.9vh;"
),
tcga_boxplot_help1 = circleButton(
  inputId = "tcga_boxplot_help1",
  icon = icon("circle-question"),
  style = "color:darkblue; margin-bottom: 0.9vh;"
)
  
)

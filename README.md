shinyDeepDR is an R shiny application designed to predict and visualize cancer drug responses based on the user's mutation and gene expression data using the DeepDR deep learning model.

Access the web server here: https://shiny.crc.pitt.edu/shinydeepdr/

Citations:
shinyDeepDR web server: Wang et al. shinyDeepDR: a user-friendly R Shiny app for predicting anti-cancer drug response using deep learning. Patterns. 2024.
DeepDR model: Chiu et al. Predicting drug response of tumors from integrated genomic profiles by deep neural networks. BMC Medical Genomics. 2019.

Contact information:
Please visit our lab website: https://chiu-lab.org/

How to run shinyDeepDR on your computer:
First, open ui.R or server.R in RStudio, then run the application by clicking the 'Run App' button.

shinyDeepDR is developed and tested using the following environment settings:

R version 4.2.1 (2022-06-23) -- "Funny-Looking Kid"
Platform: x86_64-apple-darwin17.0 (64-bit)

R packages:

#Biocondoctor:
impute=1.70.0
preprocessCore=1.58.0
GO.db=3.15.0
AnnotationDbi=1.58.0

#CRAN
rintrojs =0.3.2
shiny=1.7.2
shinyjs=2.1.0
shinyBS=0.61.1
shinydashboardPlus=2.0.3
shinydashboard=0.7.2
shinyWidgets=0.7.4
plotly=4.10.0
DT=0.26
VennDiagram=1.7.3
rcdk=3.7.0
tidyr=1.3.0
stringr=1.5.0
dplyr=1.0.10
igraph=1.3.5
data.table=1.14.4
visNetwork=2.1.2
tidyverse=1.3.2
tensorflow=2.9.0.9000
keras=2.9.0
WGCNA=1.71
tibble=3.1.8
methods=4.2.1
zip=2.2.1
stats=4.2.1
htmltools=0.5.3
htmlwidgets=1.5.4
BiocManager=1.30.18
rJava=1.0-6

#GitHub
shinycssloaders=1.0.0.9011
dd

#Date: 20221102
#Function: check gene expression data
#20230215 
#a. add command line to check order of gene symbols
#b. Filled missing values
#20240103 rewrite code and add two line fo check input gene list


ShinyDeepDR_input_exp <- function(inputData,data.values = c("TPM", "RPKM","FPKM"),selectID=NA,
                                  log2_transform = c(1, 2),
                                  alias.table = "../ccle_exp_and_mut_with_gene_alias.RData"){
  library(methods)
  library(dplyr)
  load("data/ccle_exp_and_mut_index_missingVal.RData")
  source("function/CheckGeneSymbol.R")
  source("function/gene_exp_Convert2TPM.R")
  
#created S4 object
  setClass(Class = "input_exp",
           representation = representation(inputData = "data.frame",
                                           inputData.type = "character",
                                           sample_ID = "character",
                                           genelist = "character",
                                           log2_transform = "character",
                                           genelist.update = "data.frame",
                                           inputData.rpkm2tpm = "data.frame",
                                           exp_final = "data.frame"))
  
  colnames(inputData)[1] <- "Gene"
  inputData <- inputData[!duplicated(inputData$Gene),]
  inputData$Gene <- toupper(inputData$Gene)
  
  if (!is.na(selectID)) {
    inputData <- inputData[,c("Gene", selectID)]
  }
  
  #TPM
  if (data.values == "TPM") {
  if (log2_transform == 1) {
    log2_transform = "YES"
  }else{
    Gene = inputData$Gene
    sampleName <- colnames(inputData)[-1]
    inputData =data.frame( Gene, log2(as.numeric(inputData[,-1])+1), stringsAsFactors = F)
    colnames(inputData)[-1] <- sampleName
    log2_transform = "No"
  }
  
  exp.out <- new("input_exp",
                   inputData = inputData,
                   inputData.type = data.values,
                   sample_ID = colnames(inputData)[-1],
                   log2_transform = log2_transform ,
                   genelist.update = ShinyDeepDR_CheckGeneSymbol(inputData = inputData,data.type = "exp",alias.table = alias.table),
                   genelist = inputData$Gene
                   )
  
  #check genes of input data
  if(length(toupper(inputData$Gene)) != nrow(ccle.exp.index.missingVal)){
     inputData_1 <- inputData
     inputData_1$Gene <- exp.out@genelist.update$gene.symbol.update
     inputData_1 <- inputData_1[!duplicated(inputData_1$Gene),]
    
    joinedTable <- ccle.exp.index.missingVal %>%
      left_join(inputData_1 %>% select(Gene, newValue = 2), by = "Gene")
    tb1 <- ccle.exp.index.missingVal
    tb1[, 2] <- coalesce(joinedTable$newValue, tb1[, 2])
    colnames(tb1)[2] <- colnames(inputData_1)[2]
    
    if(identical(tb1$Gene, ccle.exp.index.missingVal$Gene)){
      exp.out@exp_final <- tb1
    }else{
      exp.out@exp_final <- tb1[match(ccle.exp.index.missingVal$Gene,tb1$Gene),]
      identical(exp.out@exp_final$Gene, ccle.exp.index.missingVal$Gene)
    }
    
    
  }else{
    if(identical(inputData$Gene, ccle.exp.index.missingVal$Gene)){
      exp.out@exp_final <- exp.out@inputData 
      
    }else{
      exp.out@exp_final <- exp.out@inputData [match(ccle.exp.index.missingVal$Gene,exp.out@inputData $Gene),]
      identical(exp.out@exp_final$Gene, ccle.exp.index.missingVal$Gene)
    }
    
  }
  
}
  
  #convert rpkm or fpkm to tpm
  if (data.values != "TPM") {
    if (log2_transform == 1) {
      log2_transform = "YES"
      Gene = inputData$Gene
      sampleName <- colnames(inputData)[-1]
      inputData = data.frame( Gene, (2^as.numeric(inputData[,-1]))-1, stringsAsFactors = F)
      colnames(inputData)[-1] <- sampleName
      inputData[,-1] <- as.numeric(inputData[,-1] )
      
    }else{
      log2_transform = "No"
    }
    
    exp.out <- new("input_exp",
                   inputData = inputData,
                   inputData.type = data.values,
                   sample_ID = colnames(inputData)[-1],
                   log2_transform = log2_transform ,
                   genelist.update = ShinyDeepDR_CheckGeneSymbol(inputData = inputData,data.type = "exp",alias.table = alias.table),
                   genelist = inputData$Gene
    )
    
    
    rpkm2tpm <- ShinyDeepDR_exp_convert2TPM(inputData = exp.out@inputData)
    colnames(rpkm2tpm ) <- exp.out@sample_ID
    rownames(rpkm2tpm ) <- exp.out@genelist.update$gene.symbol.update
    exp.out@inputData.rpkm2tpm  <-as.data.frame( log2(rpkm2tpm +1) )
    exp.out@exp_final <-  exp.out@inputData.rpkm2tpm  %>% add_column(Gene =  exp.out@genelist.update$gene.symbol.update,
                                                                     .before = colnames(exp.out@inputData.rpkm2tpm )[1] )
    
    #check genes of input data
    if(length(toupper(exp.out@exp_final$Gene)) != nrow(ccle.exp.index.missingVal)){
      inputData_1 <- exp.out@exp_final[!is.na(exp.out@exp_final$Gene),]
      inputData_1 <- inputData_1[!duplicated(inputData_1$Gene),]
      
      joinedTable <- ccle.exp.index.missingVal %>%
        left_join(inputData_1 %>% select(Gene, newValue = 2), by = "Gene")
      tb1 <- ccle.exp.index.missingVal
      tb1[, 2] <- coalesce(joinedTable$newValue, tb1[, 2])
      colnames(tb1)[2] <- colnames(inputData_1)[2]
      exp.out@exp_final <- tb1
      
      if(identical(tb1$Gene, ccle.exp.index.missingVal$Gene)){
        exp.out@exp_final <- tb1
      }else{
        exp.out@exp_final <- tb1[match(ccle.exp.index.missingVal$Gene,tb1$Gene),]
        identical(exp.out@exp_final$Gene, ccle.exp.index.missingVal$Gene)
      }
      
      
    }
    
  }
  
  rownames(exp.out@exp_final) <- exp.out@exp_final$Gene
  return(exp.out)
}


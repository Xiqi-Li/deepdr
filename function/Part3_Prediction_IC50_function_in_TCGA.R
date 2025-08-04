#Tab3:  Prediction IC50 in TCGA data sets
#20230626 update --> Due to tab3 tcga table format chenge, the relative functions are updated!

######Find sample list for specific project####
ShinyDeepDR_predict_IC50_table_sample_group <- function(cancer_types = NULL,
                                                        select_gene1 = NULL,
                                                        select_gene2 = NULL,
                                                        tcga_clinicalData = tcga_clinicalData,
                                                        tcga.exp = tcga.exp,
                                                        tcga.mut = tcga.mut){
  
  library(stringr)
  library(dplyr)
  if (!is.null(cancer_types) & !is.null(select_gene1)) {
    #select sample
    if (cancer_types == "PanCan") {
      selected_samples<- tcga_clinicalData$full_bcr_patient_barcode
    }else{
      selected_samples = tcga_clinicalData$full_bcr_patient_barcode[which(tcga_clinicalData$full_names == cancer_types)]
    }
    
    tcga_exp <- tcga.exp[,-c(1,2)]
    rownames(tcga_exp) <- paste(tcga.exp$Gene,"exp",sep = "_")
    tcga_mut <- tcga.mut[,-c(1,2)]
    rownames(tcga_mut) <- paste(tcga.mut$Gene,"mut", sep = "_")
    
    #1st genes
    G1 <- str_split(select_gene1,pattern = "_",simplify = T)
    
    if(G1[,2] == "exp"){
      #gene expression grouping based on TCGA project
      sample.group <- data.frame(t(tcga_exp[paste(G1[,1:2], collapse = "_"), selected_samples]), stringsAsFactors = F)
      colnames(sample.group)[1] <- "gene1"
      
      if(G1[,3] == "high"){
        #exp high (>=75%)
        sample.group$group1 <- 0
        idx <- which(sample.group$gene1 >= quantile(sample.group$gene)[4])
        sample.group$group1[idx] <- 1
      }else{
        #exp low (<25%)
        sample.group$group1 <- 0
        idx <- which(sample.group$gene1 < quantile(sample.group$gene)[4])
        sample.group$group1[idx] <- 1
        
      }
      sample.group$group <- sample.group$group1
    }else{
    sample.group <- data.frame(t( tcga_mut[paste(G1[,1:2], collapse = "_"), selected_samples]), stringsAsFactors = F)
    colnames(sample.group)[1] <- "gene1"
    sample.group$group1 <- sample.group$gene1
    sample.group$group1[which(sample.group$gene1==1)] <- 4
    sample.group$group <- sample.group$group1
    
    }
    
    #2nd gene 
    if(!is.null(select_gene2)){
      G2 = str_split(select_gene2,pattern = "_",simplify = T)
      
      if(G2[,2] == "exp"){
        #gene expression grouping based on TCGA project
        sample.group <- merge(sample.group,t(tcga_exp[paste(G2[,1:2], collapse = "_"), selected_samples]), by = 0, sort = F)
        colnames(sample.group)[5] <- "gene2"
        rownames(sample.group) <- sample.group$Row.names
        
        if(G2[,3] == "high"){
          #exp high (>=75%)
          sample.group$group2 <- 0
          idx <- which(sample.group$gene2 >= quantile(sample.group$gene2)[4])
          sample.group$group2[idx] <- 1
        }else{
          #exp low (<25%)
          sample.group$group2 <- 0
          idx <- which(sample.group$gene2 < quantile(sample.group$gene2)[4])
          sample.group$group2[idx] <- 1
          
        }
        
      }else{
        sample.group <- merge(sample.group,t(tcga_mut[paste(G2[,1:2], collapse = "_"), selected_samples]), by = 0, sort = F)
        colnames(sample.group)[5] <- "gene2"
        sample.group$group2 <- 0
        sample.group$group2[which(sample.group$gene2 == 1)] <- 4
       
        
      }
      
      sample.group$group1 <- as.numeric(sample.group$group1)
      sample.group$group2 <- as.numeric(sample.group$group2)
      sample.group$group <- rowSums(sample.group[, c("group1","group2")])
      rownames(sample.group) <- sample.group$Row.names
      sample.group <- sample.group[,-1]
    }
    
   
  }

  return(sample.group) 
}

 ######summary table#######
shinyDeepDR_SumTable<- function(sample.group,
                                select_gene1 = NULL,
                                select_gene2 = NULL){
  dist_table <-  sample.group %>% group_by(group) %>% summarise(n=n())
  dist_table$groupNames <- dist_table$group
  dist_table$groupNames[which(dist_table$groupNames == 0)] <- "zero"
  dist_table$groupNames <- as.character(dist_table$groupNames)
  
  nameZero= NULL
  name1 = NULL
  name2 = NULL
  name4 = NULL
  name5 = NULL
  name8 = NULL
  
  if(is.null(select_gene2)){
    #1st Gene 
    gene_string1 <- str_split(select_gene1, pattern = "_", simplify = T)
    
    #exp first
    if(gene_string1[,2] =="exp"){
      if(gene_string1[,3] == "high"){
        name1 <- paste(gene_string1[,1],"high", collapse = "-")  #--->1
        nameZero <- paste(gene_string1[,1]," medium/low", sep = "-") #--->0
      }else{
        name1 <- paste(gene_string1[,1],"low", collapse = "-") #--->1
        nameZero <- paste(gene_string1[,1],"high/medium", sep = "-") #--->0
      }
    }else{
      name4 <- paste(gene_string1[,1], "mutated", collapse = "-") #--->4
      nameZero <- paste(gene_string1[,1],"WT", sep = "-") #--->0
    }
    
    for (i in 1:nrow(dist_table)) {
      dist_table$groupNames[i] <- switch(dist_table$groupNames[i],"zero" = nameZero, "1"=name1, "4"=name4)
    }
    
  }else{
    gene_string1 <- str_split(select_gene1, pattern = "_", simplify = T)
    gene_string2 <- str_split(select_gene2, pattern = "_", simplify = T)
    
    #Expression first
    if (gene_string1[, 2] == "exp") {
      if (gene_string1[, 3] == "high") {
        #Expression
        name1.1 = paste(gene_string1[, 1], "high", sep = "-")  #-->1
        name2.1 = paste(gene_string1[, 1], "medium/low", sep = "-") #-->0
      }else{
        name1.1 = paste(gene_string1[, 1], "low", sep = "-") #-->1
        name2.1 = paste(gene_string1[, 1], "high/medium", sep = "-") #-->0
        
      } 
      
      #2nd genes: expression
      if (gene_string2[, 2] == "exp") {
        if (gene_string2[, 3] == "high") {
          #Expression
          name1.2 = paste(gene_string2[, 1], "high", sep = "-")  #-->1
          name2.2 = paste(gene_string2[, 1], "medium/low", sep = "-") #-->0
        }else{
          name1.2 = paste(gene_string2[, 1], "low", sep = "-") #-->1
          name2.2 = paste(gene_string2[, 1], "high/medium", sep = "-") #-->0
        }
        
        name2 <- paste(name1.1, name1.2, sep = " & ") #--->2
      }else{
        #2nd: mutation
        name1.2 = paste(gene_string2[, 1], "mutated", sep = "-") #-->4
        name2.2 = paste(gene_string2[, 1], "WT", sep = "-") #-->0
        
        name4 <- paste(name2.1, name1.2, sep = " & ") #--->4
        name5 <- paste(name1.1, name1.2, sep = " & ") #--->5
      }
      
      name1 <- paste(name1.1, name2.2, sep = " & ") #--->1
      nameZero <- paste(name2.1, name2.2, sep = " & ") #--->0
      
    }else{
      
      #Mutation first
      name1.1 = paste(gene_string1[, 1], "mutated", sep = "-") #-->4
      name2.1 = paste(gene_string1[, 1], "WT", sep = "-") #-->0
      
      #2nd genes:expression
      if (gene_string2[, 2] == "exp") {
        if (gene_string2[, 3] == "high") {
          #Expression
          name1.2 = paste(gene_string2[, 1], "high", sep = "-")  #-->1
          name2.2 = paste(gene_string2[, 1], "medium/low", sep = "-") #-->0
        }else{
          name1.2 = paste(gene_string2[, 1], "low", sep = "-") #-->1
          name2.2 = paste(gene_string2[, 1], "high/medium", sep = "-") #-->0
          
        } 
        name1 <- paste(name2.1, name1.2, sep = " & ") #--->1
        name5 <- paste(name1.1, name1.2, sep = " & ") #--->5
        
      }else{
        #2nd genes: mutation
        name1.2 = paste(gene_string2[, 1], "mutated", sep = "-") #-->4
        name2.2 = paste(gene_string2[, 1], "WT", sep = "-") #-->0
        
        
        name8 <- paste(name1.1, name1.2, sep = " & ") #--->8
      }
      
      nameZero <- paste(name2.1, name2.2, sep = " & ") #--->0
      name4 <- paste(name1.1, name2.2, sep = " & ") #--->4
      
    }
    
    for (i in 1:nrow(dist_table)) {
      dist_table$groupNames[i] <- switch(dist_table$groupNames[i],"zero" = nameZero, "1"=name1, "2" = name2, "4"=name4,
                                         "5"=name5,"8"=name8)
    }
    
  }


  
  return(dist_table)
}



######One-way ANOVA test######
shinyDeepDR_ANOVA_tab3 <- function(drug.ic50.select.t){
  start_col <- which(colnames(drug.ic50.select.t) == "X1")
  k=1
  pval = NA
  for (i in start_col:ncol(drug.ic50.select.t)) {
    tb1 <- drug.ic50.select.t[,c(which(colnames(drug.ic50.select.t) == "group"), i)]
    tb1$group<- factor(tb1$group)
    
    
    colnames(tb1)[2] <- "drug"
    
    if (k == 1) {
      sum_aov <- summary(stats::aov(data = tb1, formula =  drug ~group ))
      pval[k] = sum_aov[[1]][5][1,1]
      k=k+1
      
    }else{
      sum_aov <- summary(stats::aov(data = tb1, formula =  drug ~group ))
      pval[k] = sum_aov[[1]][5][1,1]
      k=k+1
      
    }
  }
  return(pval)
}

########pairwise t test######
shinyDeepDR_ttest_tab3 <- function(drug.ic50.select.t){
  start_col <- which(colnames(drug.ic50.select.t) == "X1")
  k=1
  pval = NA
  for (i in start_col:ncol(drug.ic50.select.t)) {
    tb1 <- drug.ic50.select.t[,c(which(colnames(drug.ic50.select.t) == "group"), i)]
    
    colnames(tb1)[2] <- "drug"
    
    if (k == 1) {
      sum_ttest <- stats::t.test(drug ~ group,data = tb1 ,alternative = "greater", var.equal = TRUE)
      pval[k] = sum_ttest$p.value
      k=k+1
      
    }else{
      sum_ttest <-  stats::t.test(drug ~ group,data = tb1 ,alternative = "greater",var.equal = TRUE )
      pval[k] = sum_ttest$p.value
      k=k+1
      
    }
  }
  return(pval)
}

######Table with IC50 of TCGA samples######
ShinyDeepDR_predict_IC50_table_tcga <- function(sample.group = NULL,
                                                #select_drug = NULL,
                                                select_gene1 = NULL,
                                                select_gene2 = NULL,
                                                drug.ic50 = tcga_ic50Pred){
  library(stringr)
  library(plotly)
  
  # 
  # #1 gene status: 0:no change/1: expression only or : mutation only
  # #2 gene status: 0:no change/1: expression only/ 2: mutation only/ 3: expression+mut
  # dist_table <-  sample.group %>% group_by(group) %>% summarise(n=n())
  
  
  #gene status: 0: WT/ 1: exp only/ 2: exp+exp/ 4: mut only/ 5:exp+mut/ 8: mut+mut
  dist_table <-  sample.group %>% group_by(group) %>% summarise(n=n())
  
  #If number of samples < 3, then can not generate box plot
  if (sum(dist_table$n <3) > 0) {
    
    idx = which(dist_table$n <3)
    sample.group <- sample.group[which(!sample.group$group %in% dist_table$group[idx]),]
    
  }
  
  
  drug.ic50$drug_names[which(drug.ic50$drug_names == "SalubriNaN")] <- "Salubrinal"  
  drug.ic50.select <- drug.ic50[, c(colnames(drug.ic50)[1], rownames(sample.group))]
  
  
  sample.group.idx <- sort(unique(sample.group$group))
  drug.name <- drug.ic50.select[,1]
  drug.ic50.select.t <- data.frame(t(drug.ic50.select[,-1]))
  drug.ic50.select.t <- merge(sample.group, drug.ic50.select.t, by=0, sort = F)
  colnames(drug.ic50.select.t)[1] <- "SampleNames"
  
  for (i in 1:length(sample.group.idx)) {
    if(i == 1){
      tb <- data.frame(rowMeans(drug.ic50.select[, rownames(sample.group)[which(sample.group$group ==  sample.group.idx [i])]]))
    }else{
      tb1 <-data.frame(rowMeans(drug.ic50.select[, rownames(sample.group)[which(sample.group$group ==  sample.group.idx [i])]]))
      tb <- cbind(tb,tb1)
    }
  }
  
  colnames(tb) <- paste0("group",sample.group.idx)
  drug.ic50.select <- cbind(drug.ic50.select, tb)
  if(length(sample.group.idx) >= 3){

    drug.ic50.select$pval   <- shinyDeepDR_ANOVA_tab3(drug.ic50.select.t = drug.ic50.select.t)

  }else if(length(sample.group.idx) == 2){
    drug.ic50.select$pval   <- shinyDeepDR_ttest_tab3(drug.ic50.select.t = drug.ic50.select.t)
    
  }else{
    drug.ic50.select$group0 <- rowMeans(drug.ic50.select[, rownames(sample.group)[which(sample.group$group ==  sample.group.idx [1])]])
    drug.ic50.select$pval   <- NA
  }
  
  outTable <- drug.ic50.select[,c(1,(ncol(drug.ic50.select)-length(sample.group.idx)):ncol(drug.ic50.select))]
  outTable$index <- paste(outTable$drug_names,seq(1,nrow(outTable),1),sep = "_")
  outTable <- outTable[,c(ncol(outTable),1:(ncol(outTable)-1))]
  return(outTable)
  
}


######Box plot of TCGA######
ShinyDeepDR_predict_IC50_boxplot <- function(outTable = NULL,
                                             dist_table = dist_table,
                                             sample.group = NULL,
                                             select_gene1 = NULL,
                                             select_gene2 = NULL,
                                             select_drug = NULL,
                                             drug.ic50 = tcga_ic50Pred){
  library(plotly)
  #Group names
  
  #gene status: 0: WT/ 1: exp only/ 2: exp+exp/ 4: mut only/ 5:exp+mut/ 8: mut+mut
  #If number of samples < 3, then can not generate box plot
  if (sum(dist_table$n <3) > 0) {
    
    idx = which(dist_table$n <3)
    sample.group <- sample.group[which(!sample.group$group %in% dist_table$group[idx]),]
    
  }
  
  drug.ic50$drug_names[which(drug.ic50$drug_names == "SalubriNaN")] <- "Salubrinal"  
  drug.ic50.select <- drug.ic50[, c(colnames(drug.ic50)[1], rownames(sample.group))]
  drug.ic50.select$index <-  paste(drug.ic50.select$drug_names,seq(1,nrow(drug.ic50.select),1),sep = "_")
  drug.ic50.select <- drug.ic50.select[,c(ncol(drug.ic50.select),1:ncol(drug.ic50.select)-1)]
  
  if (is.null(select_gene2)) {
    dist_table.update <- dist_table
    names1 = paste(dist_table$groupNames[1], paste0("(n=", dist_table$n[1],")"), sep = "<br>") #-->0
    names2 = paste(dist_table$groupNames[2], paste0("(n=", dist_table$n[2], ")"), sep = "<br>") #-->1 or 4
    if(outTable$pval[which(outTable$index == select_drug)] < 0.0001){
      pval_msg = "P-value < 0.0001"
    }else{
      pval_msg = paste0("P-value = ",as.character(round(outTable$pval[which(outTable$index == select_drug)],digits = 5)))
    }
    
    pval_text <- paste("One-tailed t-test",pval_msg, sep = "<br>")
    
    
  }else{
    dist_table.update <- cbind(dist_table,str_split(dist_table$groupNames, pattern = " & ",simplify = T))
    colnames(dist_table.update)[c(4,5)] <- c("gene1","gene2")
    
      
      names1 <- paste(dist_table.update$gene1[1], dist_table.update$gene2[1], 
                     paste0("(n=", dist_table$n[1],")"),
                     sep = "<br>") 
      names2 <-paste(dist_table.update$gene1[2], dist_table.update$gene2[2], 
                    paste0("(n=", dist_table$n[2],")"),
                    sep = "<br>") 
      names3 <-paste(dist_table.update$gene1[3], dist_table.update$gene2[3], 
                    paste0("(n=", dist_table$n[3],")"),
                    sep = "<br>") 
      names4 <- paste(dist_table.update$gene1[4], dist_table.update$gene2[4], 
                     paste0("(n=", dist_table$n[4],")"),
                     sep = "<br>") 

    if(length(unique(sample.group$group)) == 2){
      if(outTable$pval[which(outTable$index== select_drug)] < 0.0001){
        pval_msg = "P-value < 0.0001"
      }else{
        pval_msg = paste0("P-value = ",as.character(round(outTable$pval[which(outTable$index == select_drug)],digits = 5)))
      }
      
      pval_text <- paste("One-tailed t-test",pval_msg, sep = "<br>")
      
    }else{
      if(outTable$pval[which(outTable$index == select_drug)] < 0.0001){
        pval_msg = "P-value < 0.0001"
      }else{
        pval_msg = paste0("P-value = ",as.character(round(outTable$pval[which(outTable$index == select_drug)],digits = 5)))
      }
      pval_text <- paste("ANOVA test ",pval_msg, sep = "<br>")
    }
    
  }
  
  if(nrow(dist_table.update) == 4){
  dist_table.update$figName <- c(names1, names2, names3, names4)
  }else if(nrow(dist_table.update) == 3){
    dist_table.update$figName <- c(names1, names2, names3)
  }else{
    dist_table.update$figName <- c(names1, names2)
  }
  
  # Fig.names <- group.names[which(names(group.names) %in% dist_table$group)]
  inputDat <- t(drug.ic50.select[which(drug.ic50.select$index== select_drug),-c(1,2)])
  drugNames <- drug.ic50.select$drug_names[which(drug.ic50.select$index== select_drug)]
  colnames(inputDat)[1] <- "select_drug"
  inputDat <- merge(inputDat, sample.group, by=0, sort=FALSE)
  k=1
  group.idx <- sort( unique(inputDat$group))
  for (i in 1:length( group.idx)) {
    if(group.idx[i] == 0){
      inputDat$group[which(inputDat$group == 0)] <- "zero"
    }else{
      inputDat$group[which(inputDat$group ==  group.idx[i])] <- k
      k=k+1
    }
  }
 
  for(i in 1:nrow(inputDat)){
    inputDat$group.name[i] <-switch(inputDat$group[i],"zero" = names1, "1"=names2, "2" = names3, "3"=names4)
  }
  
  inputDat$group.name <- factor(inputDat$group.name, levels = dist_table.update$figName[order(dist_table.update$group)])
  fig <- plot_ly(data = inputDat,
                 y = ~select_drug, color = ~group.name,
                 type = "box", colors = c("skyblue","peachpuff","#AFE1AF", "#D2B4DE"))
  
  fig = fig %>% layout(xaxis=list(tilte = ""),
                       yaxis=list(title = paste("Predicted log(IC50)",paste0("(",drugNames,")"), sep = "<br>"),
                                  titlefont=list(size=15),zeroline=FALSE))
  
  fig = fig %>% layout(showlegend = FALSE,
                       annotations = list(
                         x = nrow(dist_table)/2-0.75,
                         y = max(inputDat$select_drug)*1.01,
                         text = pval_text,
                         xref = "x",
                         yref = "y",
                         showarrow = F,
                         xanchor = 'Center Anchor',
                         size = 10) )
  
  #Export input data
  inputDat.final <- inputDat[,c( "Row.names","group.name","select_drug")]
  if(is.null(select_gene2)){
    Gp.names <- str_split(inputDat.final$group.name, pattern = "<br>", simplify = T)
    inputDat.final$group.name <- paste(Gp.names[,1],Gp.names[,2],sep = " ")
    
    }else{
      Gp.names <- str_split(inputDat.final$group.name, pattern = "<br>", simplify = T)
      inputDat.final$group.name <-paste( paste(Gp.names[,1],Gp.names[,2],sep = " & "), Gp.names[,3], sep = " ")

  }
  
  colnames(inputDat.final) <- c("TCGA Sample ID", "Groups", paste0("Predicted IC50 (loguM) on ", select_drug))
  
  random_num <- Sys.time()
  write.table(inputDat.final,
  file = paste0("BoxPlot_",as.numeric(random_num),".txt"),sep = "\t", quote = F, col.names = T, row.names = F)
  
  return(fig)
  
}

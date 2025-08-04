#Function: check sample name of gene mutation data & gene expression data

ShinyDeepDR_CheckSampleNames <- function(exp, mut, 
                                         mut.data.format = c("TXT", "MAF","LIST")){
  
  #Gene expression
  colnames(exp)[1] <- "Gene"
  sampleID.exp <- colnames(exp)[-1]
  
  #Mutation
  #TXT format
  if (toupper(mut.data.format) == "TXT") {
    colnames(mut)[1] <- "Gene"
    sampleID.mut <- colnames(mut)[-1]
  }
  
  #MAF format
  if (toupper(mut.data.format) == "MAF") {
    if (sum(toupper(colnames(mut)) %in% toupper(c(
      "Hugo_Symbol" ,
      "Variant_Classification",
      "Tumor_Sample_Barcode", "BIOTYPE", "Mutation_Status"
    ))) == 5) {
      sampleID.mut <- unique(mut$Tumor_Sample_Barcode)
      
    }else{
      idx <- which( toupper(c(
        "Hugo_Symbol" ,
        "Variant_Classification",
        "Tumor_Sample_Barcode", "BIOTYPE", "Mutation_Status"
      ) )%in% toupper(colnames(mut)))
 
      cat( paste(c("Hugo_Symbol" ,"Variant_Classification","Tumor_Sample_Barcode", "BIOTYPE", "Mutation_Status")[-idx],collapse = " & "),"column missing!  \n")
    }
    
  }
  
  #List
  if (toupper(mut.data.format) == "LIST") {
    
    if(length(sampleID.exp) == 1){
    sampleID.mut <- sampleID.exp
    
  }else{
    cat("The mutated gene list is for a single sample only!")
  }
  }
  
  
  #Check both sampleID
      commonID <-intersect(sampleID.exp,sampleID.mut)
      
      #The sample names on both files do not match
      if (length(commonID) == 0) {
        cat("The sample names on both files do not match!! \n")
      }
      
      ##Part of sample names om both files do not match
      if (length(commonID) != length(sampleID.exp) | length(commonID) != length(sampleID.mut) ) {
        cat("Part of sample names on both files do not match!! \n")
      }

return(commonID)
  
}

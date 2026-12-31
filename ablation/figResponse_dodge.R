rm(list = ls())

library(data.table)
library(pROC)
library(PRROC)
library(ggplot2)
library(dplyr)
library(tidyr)


create_per_cohort_nSigHits <- function(path_methods, methods){
  x_all = BMR_ablation_pRes_like(path_methods, methods)
  
  x_coding <- lapply(x_all, function(s){
    s[grepl('gc19_pc.cds', s$PCAWG_ID),]
    
  })
  
  x_Noncoding <- lapply(x_all, function(s){
    
    s_Noncode = s[!grepl('gc19_pc.cds', s$PCAWG_ID),]
    
  })
  
  df1 <- data.frame(do.call(rbind, lapply(x_coding, function(s){
    c(sum(s$qval <.1),
      sum(s$qval <.1 & s$in_CGC_new))
  })))
  
  df1$GenomicElement <- 'Coding'
  
  df2 <- data.frame(do.call(rbind, lapply(x_Noncoding, function(s){
    c(sum(s$qval <.1),
      sum(s$qval <.1 & s$in_CGC_new))
  })))
  df2$GenomicElement <- 'Non-coding'
  
  df <- rbind(df1, df2)
  colnames(df) <- c('nHits', 'nTPs', 'GenomicElement')
  df
}


save_table_nSigHits <- function(path_methods, methods, path_save){
  dir.create(dirname(path_save), recursive = T, showWarnings = F)
  
  df=create_per_cohort_nSigHits(path_methods, methods)
  
  fwrite(df, file = path_save, row.names = T, sep = '\t')
  
  
}


###################################### save nSigHits percohort #######################################

path_methods <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/Dig/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')
                  

methods <- c(
             "iDriver (eMET)", "iDriver(Dig)", 
             "iDriver (DriverPower)", "iDriver (Intergenic)")

df=create_per_cohort_nSigHits(path_methods, methods)

df$method <- gsub("[0-9]+$", "", rownames(df))


cohorts <- c( 
  "Biliary-AdenoCA",  "Bladder-TCC",  "Bone-Osteosarc",
  "Breast-AdenoCa", 
  # "Cervix-SCC" , "Thy-AdenoCA","Myeloid-MPN",
  "CNS-GBM",  "CNS-Medullo", #"CNS-Oligo" ,
  "CNS-PiloAstro" , "ColoRect-AdenoCA" ,
  "Eso-AdenoCa",  "Head-SCC",
  "Kidney-RCC", "Kidney-ChRCC",  "Liver-HCC",  "Lung-AdenoCA",
  "Lung-SCC",  "Lymph-BNHL",  "Lymph-CLL",
  "Ovary-AdenoCA",
  # "Pan_Cancer" ,
  "Panc-AdenoCA",  "Panc-Endocrine",
  "Prost-AdenoCA", "Stomach-AdenoCA",
  "Skin-Melanoma",  "Uterus-AdenoCA",
  "Pancan-no-skin-melanoma-lymph" 
)

get_paths <- function(cohort) {
  
  paths <- c(
    paste0('../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/FI_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/Burden_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/Rho0/rmHyperMuts/pooled_betaRho0_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/population_level/rmHyperMuts/pooled_betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv')
  )
  
  methods <- c(
    "iDriver (Intergenic)", "iDriver (DriverPower)", 'Only recurrence', 'Only FI',
    "iDriver (eMET)", 'Uncorrelated scores', 'Population-level'
  )
  
  
  # Add Dig only for cohorts where the file exists
  if (!cohort %in% c("Myeloid-MPN", "Cervix-SCC", "Thy-AdenoCA")) {
    
    dig_path <- paste0(
      '../extdata/output/observed/ablation/BMReffect/Dig/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_',
      cohort, '.tsv'
    )
    
    paths <- c(dig_path, paths)
    methods <- c("iDriver(Dig)", methods)
  }
  
  list(paths = paths, methods = methods)
}

for (cohort in cohorts) {
  
  message("Processing cohort: ", cohort)
  
  result_info <- get_paths(cohort)
  
  df=create_per_cohort_nSigHits(result_info$paths,
                                result_info$methods
                                )
  
  df$method <- gsub("[0-9]+$", "", rownames(df))
  
  df$cohort=cohort
  rownames(df) <- c()
}

                  
rm(list = ls())

library(data.table)
library(dplyr)


prepare_predRate_df <- function(path_predRate, path_test_Y){
  predRate <- fread(path_predRate)
  colnames(predRate)[which(colnames(predRate) %in% c('binID', 'ELT'))] <- 'binID'
  # colnames(predRate)[which(colnames(predRate) %in% c('length', 'ELT_SIZE'))] <- 'length'
  
  if (c('nMut') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('nMut'))] <- 'nMut0'
    
  }
  if (c('nSample') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('nSample'))] <- 'nSample0'
    
  }
  
  if (c('length') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('length'))] <- 'length0'
    
  }
  test_y <- fread(path_test_Y)
  
  df <- left_join(test_y, predRate, by = 'binID')
  predCol <- which(colnames(df) %in% c('predRate', 'pred_rates'))
  
  
  colnames(df)[predCol] <- 'predRate'
  N = df$N
  len = df$length
  
  predRate = df$predRate
  df$raw_nPred = predRate * len * N
  # df$obsRate = df$nMut/(df$length * df$N)
  # df$nPred <- pmin(df$nMut, df$raw_nPred)
  df$nPred <- df$raw_nPred
  df
}

# select_cohort <- function(path_donorInfo, 
#                           cohort, exclude_lymph_melanoma = TRUE,
#                           exclude_hyper_mutated = TRUE,
#                           only_hyperMut_pancancer = FALSE){
#   
#   donorInfo <- fread(path_donorInfo)
#   
#   if (only_hyperMut_pancancer) {
#     donorInfo <- donorInfo[which(donorInfo$HyperMut_donor),]
#   } else {
#     if (exclude_lymph_melanoma) {
#       exceptions <- c("Skin-Melanoma", "SKCM-US",
#                       "Lymph-NOS", 
#                       "Lymph-CLL", "CLLE-ES",
#                       "Lymph-BNHL", "MALY-DE", "DLBC-US")
#       donorInfo <- donorInfo[-which(donorInfo$cohort1 %in% exceptions),] # 2279 donors
#     }
#     
#     if (exclude_hyper_mutated) {
#       donorInfo <- donorInfo[which(!donorInfo$HyperMut_donor),] 
#     }
#     
#     if (!cohort %in% c('Pan_Cancer', 'Pancan-no-skin-melanoma-lymph')) {
#       donorInfo <- donorInfo[which(donorInfo$cohort1 == cohort),]
#     } 
#   }
#   
#   
#   
#   if ('sampleID' %in% colnames(donorInfo)) {
#     donorInfo <- donorInfo[,c('sampleID', "D_id","freq" )]
#     colnames(donorInfo) <- c('sampleID', 'donor_id', 'totalMutNrs')
#   } else {
#     donorInfo <- donorInfo[,c("D_id","freq" )]
#     colnames(donorInfo) <- c('donor_id', 'totalMutNrs')
#   }
#   
#   donorInfo
#   
#   
#   
# }
select_cohort <- function(path_donorInfo, 
                          cohort, exclude_lymph_melanoma = TRUE,
                          exclude_hyper_mutated = TRUE,
                          only_hyperMut_pancancer = FALSE){
  
  donorInfo <- fread(path_donorInfo)
  
  if (only_hyperMut_pancancer) {
    donorInfo <- donorInfo[which(donorInfo$HyperMut_donor),]
  } else {
    if (exclude_lymph_melanoma) {
      exceptions <- c("Skin-Melanoma", "SKCM-US",
                      "Lymph-NOS", 
                      "Lymph-CLL", "CLLE-ES",
                      "Lymph-BNHL", "MALY-DE", "DLBC-US")
      donorInfo <- donorInfo[-which(donorInfo$cohort1 %in% exceptions),] # 2279 donors
    }
    
    if (exclude_hyper_mutated) {
      donorInfo <- donorInfo[which(!donorInfo$HyperMut_donor),] 
    }
    
    if (!cohort %in% c('Pan_Cancer', 'Pancan-no-skin-melanoma-lymph')) {
      if (grepl('subsample', cohort)) {
        donorInfo <- donorInfo[which(donorInfo$subsample_id == cohort),]
      } else {
        donorInfo <- donorInfo[which(donorInfo$cohort1 == cohort),]
      }
      
    } 
  }
  
  
  
  if ('sampleID' %in% colnames(donorInfo)) {
    donorInfo <- donorInfo[,c('sampleID', "D_id","freq" )]
    colnames(donorInfo) <- c('sampleID', 'donor_id', 'totalMutNrs')
  } else {
    donorInfo <- donorInfo[,c("D_id","freq" )]
    colnames(donorInfo) <- c('donor_id', 'totalMutNrs')
  }
  
  donorInfo
  
  
  
}





create_pElemDF <- function(path_donorInfo, cohort, path_predRate, path_test_Y,
                           exclude_lymph_melanoma,  exclude_hyper_mutated, save_name){
  
  if (cohort == 'onlyHyperMuts') {
    donorInfo <- select_cohort(path_donorInfo = path_donorInfo,
                               only_hyperMut_pancancer = TRUE)
  } else {
    donorInfo <- select_cohort(path_donorInfo,
                               cohort,
                               exclude_lymph_melanoma,
                               exclude_hyper_mutated)
  }
  
  
  # create the mutData long format for the cohort of interest and scores of interest
  mutData <- fread(path_MutData)
  mutData <- left_join(donorInfo, mutData)
  
  # Add pElement to mutData
  predRates <- prepare_predRate_df(path_predRate, path_test_Y)
  mutData <- data.frame(mutData)
  df <- mutData[,c('donor_id', 'totalMutNrs')]
  df <- df[!duplicated(df),]
  
  all_cohort_mutsNr <- sum(df$totalMutNrs)
  predRates$pElement <- predRates$nPred/all_cohort_mutsNr
  
  mutData <- left_join(mutData, predRates, by = c('PCAWG_ID' = 'binID'))
  
  pElem_df <- mutData[,c("PCAWG_ID", "nMut", "length", "N", "predRate", "nPred", "pElement")]
  pElem_df <- pElem_df[!duplicated(pElem_df),]
  
  dir_path <- dirname(save_name)
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  
  fwrite(pElem_df, file = save_name, sep = '\t')
}

# ##################### ICGC ##########################################
cohorts <- c('Kidney')

path_MutData <- '../extdata/procInput/iDriverInputs_ICGC/mutData.tsv'
path_donorInfo <- '../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv'
exclude_hyper_mutated = TRUE


for (cohort in cohorts) {
  print(cohort)
  
  path_test_Y <- paste0('../extdata/procInput/BMRs/ICGC/rmHyperMutated/', cohort, '/test_y.tsv')
  
  exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)
  
  path_predRate <- paste0('../extdata/procInput/BMRs/ICGC/rmHyperMutated/', cohort, '/eMET/eMET_100_predTest.tsv')
  save_name = paste0('../extdata/procInput/BMRs/ICGC/rmHyperMutated/', cohort, '/pElems/eMET_orig_pElmens.tsv')
  
  if (file.exists(path_predRate)) {
    create_pElemDF(path_donorInfo, cohort, path_predRate, path_test_Y,
                   exclude_lymph_melanoma,  exclude_hyper_mutated, save_name)
  } else {
    message("Skipping ", cohort, " / ", model, ": ", path_predRate)
  }
  
  
  print('==========================================================')
}

# ##################### RUN ##########################################
cohorts <- c('Pan_Cancer',"Liver-HCC",  'Pancan-no-skin-melanoma-lymph', "Biliary-AdenoCA",
             "Bladder-TCC", "ColoRect-AdenoCA", "Lymph-BNHL",
             "Uterus-AdenoCA", "Kidney-RCC", "Lymph-CLL", "Lung-SCC",
             "Stomach-AdenoCA", "Skin-Melanoma", "Panc-Endocrine", "Head-SCC",
             "Breast-AdenoCa","Eso-AdenoCa", "CNS-GBM",
              "Lung-AdenoCA", "Ovary-AdenoCA",
             "Breast-LobularCa", "Thy-AdenoCA",  "Bone-Leiomyo",
             "Lymph-NOS", "CNS-Medullo", "Myeloid-AML", "CNS-Oligo", "Cervix-SCC",
             "CNS-PiloAstro", "Kidney-ChRCC", "Bone-Epith", "Bone-Osteosarc",
             "Cervix-AdenoCA", "Breast-DCIS", "Bone-Cart", "Myeloid-MDS",
"Panc-AdenoCA", "Prost-AdenoCA", "Myeloid-MPN")

path_MutData <- '../extdata/procInput/iDriverInputs/mutData.tsv'
path_donorInfo <- '../extdata/procInput/iDriverInputs/donorInfo.tsv'
exclude_hyper_mutated = TRUE


for (cohort in cohorts) {
  print(cohort)

  path_test_Y <- paste0('../extdata/procInput/BMRs/observed/rmHyperMutated/', cohort, '/test_y.tsv')

  exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)


  for (model in c( 'eMET', 'GBM', 'DP', 'Dig', 'Baseline')) { # 
    if (model == 'GBM') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/rmHyperMutated/', cohort, '/GBM/GBM_predTest.tsv')
      save_name <- paste0('../extdata/procInput/BMRs/observed/rmHyperMutated/', cohort, '/pElems/GBM_orig_pElmens.tsv')
    } else if (model == 'eMET') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/rmHyperMutated/', cohort, '/eMET/eMET_100_predTest.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/rmHyperMutated/', cohort, '/pElems/eMET_orig_pElmens.tsv')
    } else if (model == 'DP') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/', cohort, '/GBM/GBM_predTest.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/', cohort, '/pElems/DP_orig_pElmens.tsv')
    } else if (model == 'Dig') {
      # if (cohort == "Pancan-no-skin-melanoma-lymph") {
      #   cohort_name = 
      # }
      path_predRate = paste0('../extdata/procInput/BMRs/observed/Dig/rmHyperMutated/', cohort, 'predRates.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/Dig/rmHyperMutated/', cohort, '/pElems/Dig_orig_pElmens.tsv')
      
    } else if (model == 'Baseline') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/baseLine_localRates/rmHyperMutated/predRates/', cohort, '.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/baseLine_localRates/rmHyperMutated/pElems/', cohort, '_Baseline_orig_pElmens.tsv')
    }

    if (file.exists(path_predRate)) {
      create_pElemDF(path_donorInfo, cohort, path_predRate, path_test_Y,
                     exclude_lymph_melanoma,  exclude_hyper_mutated, save_name)
    } else {
      message("Skipping ", cohort, " / ", model, ": ", path_predRate)
    }
    
  }
  print('==========================================================')
}

# ##################### with hyperMutated samples ##################### 
cohorts=c('Pan_Cancer', 'Pancan-no-skin-melanoma-lymph', 'Biliary-AdenoCA',
  'Skin-Melanoma',  'Stomach-AdenoCA'  , 'Uterus-AdenoCA', 'Lymph-BNHL' ,
  'ColoRect-AdenoCA',  'Eso-AdenoCa', 'Head-SCC',     'Lung-AdenoCA', 'Lung-SCC',
  'CNS-GBM'
)


path_MutData <- '../extdata/procInput/iDriverInputs/mutData.tsv'
path_donorInfo <- '../extdata/procInput/iDriverInputs/donorInfo.tsv'
exclude_hyper_mutated = FALSE


for (cohort in cohorts) {
  print(cohort)

  path_test_Y <- paste0('../extdata/procInput/BMRs/observed/withHyperMutated/', cohort, '/test_y.tsv')

  exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)


  for (model in c( 'eMET', 'GBM', 'DP', 'Dig', 'Baseline')) { # 
    if (model == 'GBM') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/withHyperMutated/', cohort, '/GBM/GBM_predTest.tsv')
      save_name <- paste0('../extdata/procInput/BMRs/observed/withHyperMutated/', cohort, '/pElems/GBM_orig_pElmens.tsv')
    } else if (model == 'eMET') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/withHyperMutated/', cohort, '/eMET/eMET_100_predTest.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/withHyperMutated/', cohort, '/pElems/eMET_orig_pElmens.tsv')
    } else if (model == 'DP') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/DP/withHyperMutated/', cohort, '/GBM/GBM_predTest.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/DP/withHyperMutated/', cohort, '/pElems/DP_orig_pElmens.tsv')
    } else if (model == 'Dig') {
      path_predRate = paste0('../extdata/procInput/BMRs/observed/Dig/withHyperMutated/', cohort, 'predRates.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/Dig/withHyperMutated/', cohort, '/pElems/Dig_orig_pElmens.tsv')
      
    } else if (model == 'Baseline') {
      path_predRate <- paste0('../extdata/procInput/BMRs/observed/baseLine_localRates/withHyperMutated/predRates/', cohort, '.tsv')
      save_name = paste0('../extdata/procInput/BMRs/observed/baseLine_localRates/withHyperMutated/pElems/', cohort, '_Baseline_orig_pElmens.tsv')
    }
    
    if (file.exists(path_predRate)) {
      create_pElemDF(path_donorInfo, cohort, path_predRate, path_test_Y,
                     exclude_lymph_melanoma,  exclude_hyper_mutated, save_name)
    } else {
      message("Skipping ", cohort, " / ", model, ": ", path_predRate)
    }
    
  }
  print('==========================================================')
}
  


# #####################(sim) pan-cancer  ##########################################
# # path_predRate <- '../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/Pancan-no-skin-melanoma-lymph/eMET/eMET_100_predTest.tsv'
# # path_test_Y <- '../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/Pancan-no-skin-melanoma-lymph/test_y.tsv'
# path_MutData <- '../extdata/procInput/iDriverInputs/simulated/Sanger/mutData.tsv'
# path_donorInfo <- '../extdata/procInput/iDriverInputs/simulated/Sanger/donorInfo.tsv'
# exclude_hyper_mutated = TRUE
# 
# # exclude_lymph_melanoma = TRUE
# 
# # cohort <- 'Pancan-no-skin-melanoma-lymph'
# # path_save <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/', cohort, '/pElems/eMET_orig_pElmens.tsv')
# 
# # create_pElemDF(path_donorInfo, cohort, path_predRate, path_test_Y,
# #                exclude_lymph_melanoma,  exclude_hyper_mutated, path_save)
# 
# cohorts <- c(
#   'Pan_Cancer',"Liver-HCC",  'Pancan-no-skin-melanoma-lymph',
#              "Bladder-TCC", "ColoRect-AdenoCA", "Lymph-BNHL",
#              "Uterus-AdenoCA", "Kidney-RCC", "Lymph-CLL", "Lung-SCC",
#              "Stomach-AdenoCA", "Skin-Melanoma", "Panc-Endocrine", "Head-SCC",
#              "Breast-AdenoCa","Biliary-AdenoCA", "Eso-AdenoCa", "CNS-GBM",
#              "Panc-AdenoCA", "Lung-AdenoCA", "Prost-AdenoCA", "Ovary-AdenoCA",
#              "Breast-LobularCa", "Thy-AdenoCA", "Myeloid-MPN",
#   # "Bone-Leiomyo",  "Lymph-NOS","Bone-Cart",   "Myeloid-MDS"
#   "CNS-Medullo", "Myeloid-AML", "CNS-Oligo", "Cervix-SCC",
#              "CNS-PiloAstro", "Kidney-ChRCC", "Bone-Epith", "Bone-Osteosarc",
#              "Cervix-AdenoCA", "Breast-DCIS" )
# 
# 
# for (cohort in cohorts) {
#   print(cohort)
#   
#   path_test_Y <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/', cohort, '/test_y.tsv')
#   
#   exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)
#   
#   
#   for (model in c('eMET', 'GBM')) { 
#     if (model == 'GBM') {
#       
#       path_predRate <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/', cohort, '/GBM/GBM_predTest.tsv')
#       save_name <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/', cohort, '/pElems/GBM_orig_pElmens.tsv')
#     } else if (model == 'eMET') {
#       path_predRate <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/', cohort, '/eMET/eMET_100_predTest.tsv')
#       save_name = paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/', cohort, '/pElems/eMET_orig_pElmens.tsv')
#     }
#     
#     create_pElemDF(path_donorInfo, cohort, path_predRate, path_test_Y,
#                    exclude_lymph_melanoma,  exclude_hyper_mutated, save_name)
#     
#   }
#   print('==========================================================')
# }
# 
# #####################(sim) with hyperMuts pan-cancer  ##########################################
# # path_predRate <- '../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/Pancan-no-skin-melanoma-lymph/eMET/eMET_100_predTest.tsv'
# # path_test_Y <- '../extdata/procInput/BMRs_2024/simulated/Sanger_rmHyperMuts/Pancan-no-skin-melanoma-lymph/test_y.tsv'
# path_MutData <- '../extdata/procInput/iDriverInputs/simulated/Sanger/mutData.tsv'
# path_donorInfo <- '../extdata/procInput/iDriverInputs/simulated/Sanger/donorInfo.tsv'
# exclude_hyper_mutated = FALSE
# 
# 
# cohorts <- c(
#   # 'Pan_Cancer', 'Pancan-no-skin-melanoma-lymph',
#   "ColoRect-AdenoCA", "CNS-GBM",
#   "Head-SCC", "Skin-Melanoma", "Lung-AdenoCA",  "Lung-SCC",
#   "Stomach-AdenoCA",  "Uterus-AdenoCA", "Biliary-AdenoCA",
#     "Lymph-BNHL" # "Eso-AdenoCa",
#   )
# 
# 
# for (cohort in cohorts) {
#   print(cohort)
#   
#   path_test_Y <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_withHyperMuts/', cohort, '/test_y.tsv')
#   
#   exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)
#   
#   
#   for (model in c('eMET', 'GBM')) { 
#     if (model == 'GBM') {
#       
#       path_predRate <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_withHyperMuts/', cohort, '/GBM/GBM_predTest.tsv')
#       save_name <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_withHyperMuts/', cohort, '/pElems/GBM_orig_pElmens.tsv')
#     } else if (model == 'eMET') {
#       path_predRate <- paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_withHyperMuts/', cohort, '/eMET/eMET_100_predTest.tsv')
#       save_name = paste0('../extdata/procInput/BMRs_2024/simulated/Sanger_withHyperMuts/', cohort, '/pElems/eMET_orig_pElmens.tsv')
#     }
#     
#     create_pElemDF(path_donorInfo, cohort, path_predRate, path_test_Y,
#                    exclude_lymph_melanoma,  exclude_hyper_mutated, save_name)
#     
#   }
#   print('==========================================================')
# }
# 
# 

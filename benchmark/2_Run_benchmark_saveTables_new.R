############################################# with hypers #################################################
rm(list = ls())
library(pROC)
library(PRROC)
library(data.table)
library(dplyr)
source('benchmark/functions_benchmark.R')


based_on <- 'in_CGC_new'
path_ann_PCAWG_ID <- ('../extdata/procInput0//ann_PCAWG_ID_complement_2025_cancerTypes.csv')
path_save <- '../extdata/output/Benchmark/pooled_catQuartiles_withHyperMuts/'


sig_definition_method <- 'fdr'
sig_definition_threshold <- .1
baseMethod <- 'iDriver'
elements <- c('NC', 'CDS')



cohorts=c("Pan_Cancer", "Pancan-no-skin-melanoma-lymph" ,
          "Biliary-AdenoCA", "Lymph-BNHL",
          "ColoRect-AdenoCA","CNS-GBM",
          "Head-SCC", "Skin-Melanoma", "Lung-AdenoCA", "Lung-SCC",
          "Stomach-AdenoCA", "Uterus-AdenoCA" ,
          "Eso-AdenoCa"

)


# Original paths with placeholder for cohort
PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv')

all_paths <- lapply(cohorts, function(cohort) {
  gsub("\\{cohort\\}", cohort, PATHs_newResults_allCohorts)
})

names(all_paths) <- cohorts

newRESULTS <- c('iDriver', 'Dig')

for (tissue in cohorts) {
  print(tissue)
  if (tissue == 'Pan_Cancer') {
    cohort = 'Pancan'
  } else {
    cohort = tissue
  }
  print(cohort)
  path_pRes <- paste0('../extdata/procInput0/PCAWG_results/', cohort, '.RData')
  
  PATHs_newResults <- all_paths[[tissue]]
  
  for (element in elements) {
    save_Measures(path_save, newRESULTS, PATHs_newResults, path_pRes,
                  sig_definition_method, base_method = baseMethod,
                  sig_definition_threshold, path_ann_PCAWG_ID, tissue,
                  based_on, element,
                  selected_methods = NA,
                  compareRank_new = list(T, 'iDriver'))
  }
  
}


############################################# rmHypers #####################################################
rm(list = ls())
library(pROC)
library(PRROC)
library(data.table)
library(dplyr)
source('benchmark/functions_benchmark.R')


based_on <- 'in_CGC_new'
path_ann_PCAWG_ID <- ('../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv')
path_save <- '../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/'


sig_definition_method <- 'fdr'
sig_definition_threshold <- .1
baseMethod <- 'iDriver'
elements <- c('NC', 'CDS')

cohorts <- c(
  "Pan_Cancer", "Pancan-no-skin-melanoma-lymph" ,
  "Biliary-AdenoCA",  "Bladder-TCC", "Bone-Leiomyo",  "Bone-Osteosarc",
  "Breast-AdenoCa",  "CNS-GBM",   "CNS-Medullo",
  "CNS-PiloAstro",    "ColoRect-AdenoCA",
  "Eso-AdenoCa",  "Head-SCC",   "Kidney-RCC",
  "Liver-HCC", "Lung-AdenoCA", "Lung-SCC", "Lymph-BNHL",
  "Lymph-CLL" ,  "Myeloid-MPN", "Ovary-AdenoCA",
  "Panc-AdenoCA", "Panc-Endocrine", "Prost-AdenoCA", "Skin-Melanoma",
  "Stomach-AdenoCA" , "Thy-AdenoCA"  ,    "Uterus-AdenoCA",   "Cervix-SCC"
) # "CNS-Oligo", "Kidney-ChRCC"



# Original paths with placeholder for cohort

PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv')



all_paths <- lapply(cohorts, function(cohort) {
  gsub("\\{cohort\\}", cohort, PATHs_newResults_allCohorts)
})

names(all_paths) <- cohorts

newRESULTS <- c('iDriver', 'Dig')

for (tissue in cohorts) {
  newRESULTSs = newRESULTS
  print(tissue)
  if (tissue == 'Pan_Cancer') {
    cohort = 'Pancan'
  } else {
    cohort = tissue
  }
  print(cohort)
  path_pRes <- paste0('../extdata/procInput/PCAWG_results/', cohort, '.RData')
  
  PATHs_newResults <- all_paths[[tissue]]
  
  for (element in elements) {
    
    if (!file.exists(PATHs_newResults[2])) {
    warning(paste0(PATHs_newResults[2], ' doesnt exist...'))
      newRESULTSs= newRESULTS[1]
      PATHs_newResults = PATHs_newResults[1]
    }
    
    save_Measures(path_save, newRESULTSs, PATHs_newResults, path_pRes,
                  sig_definition_method, base_method = baseMethod,
                  sig_definition_threshold, path_ann_PCAWG_ID, tissue,
                  based_on, element,
                  selected_methods = NA,
                  compareRank_new = list(T, 'iDriver'))
  }
  
}

############################################# elemTypes with hypers  #################################################
rm(list = ls())
library(pROC)
library(PRROC)
library(data.table)
library(dplyr)
source('benchmark/revise/functions_benchmark_elemTypes.R')


based_on <- 'in_CGC_new'
path_ann_PCAWG_ID <- ('../extdata/procInput0//ann_PCAWG_ID_complement_2025_cancerTypes.csv')
path_save <- '../extdata/output/Benchmark/elemTypes/pooled_catQuartiles_withHyperMuts/'


sig_definition_method <- 'fixedNumberOfElems'
sig_definition_threshold <- 50
baseMethod <- 'iDriver'
elements <- c('NC', 'CDS')

cohorts <- c(
  "CNS-PiloAstro","Myeloid-MPN", "Thy-AdenoCA"  ,   "Cervix-SCC"
"Pan_Cancer", "Pancan-no-skin-melanoma-lymph" ,
  "Biliary-AdenoCA",  "Bladder-TCC", "Bone-Leiomyo",  "Bone-Osteosarc",
  "Breast-AdenoCa",  "CNS-GBM",   "CNS-Medullo",
   
  "ColoRect-AdenoCA",
  "Eso-AdenoCa",
  "Head-SCC",   "Kidney-RCC",
  "Liver-HCC", "Lung-AdenoCA", "Lung-SCC", "Lymph-BNHL",
  "Lymph-CLL" ,
   
  "Ovary-AdenoCA",
  "Panc-AdenoCA", "Panc-Endocrine", "Prost-AdenoCA", "Skin-Melanoma",
  "Stomach-AdenoCA" ,
   
  "Uterus-AdenoCA"
)

hypers= c( 
          "Pan_Cancer", "Pancan-no-skin-melanoma-lymph" ,
          "Biliary-AdenoCA", "Lymph-BNHL",
          "ColoRect-AdenoCA","CNS-GBM",
          "Head-SCC", "Skin-Melanoma", "Lung-AdenoCA", "Lung-SCC",
          "Stomach-AdenoCA",
          "Uterus-AdenoCA" ,
          "Eso-AdenoCa"
          
)


# Original paths with placeholder for cohort
PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv')
PATHs_newResults_allCohorts2 <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv')

all_paths <- lapply(hypers, function(cohort) {
  gsub("\\{cohort\\}", cohort, PATHs_newResults_allCohorts)
})

all_paths2 <- lapply(cohorts, function(cohort) {
  gsub("\\{cohort\\}", cohort, PATHs_newResults_allCohorts2)
})

names(all_paths2) <- cohorts
names(all_paths) <- hypers

newRESULTS <- c('iDriver', 'Dig')

for (tissue in cohorts) {
  print(tissue)
  if (tissue == 'Pan_Cancer') {
    cohort = 'Pancan'
  } else {
    cohort = tissue
  }
  print(cohort)
  path_pRes <- paste0('../extdata/procInput0/PCAWG_results/', cohort, '.RData')
  
  if (cohort %in% hypers) {
    PATHs_newResults <- all_paths[[tissue]]
  } else {
    PATHs_newResults <- all_paths2[[tissue]]
  }
  
  
  
  for (element in elements) {
    save_Measures(path_save, newRESULTS, PATHs_newResults, path_pRes,
                  sig_definition_method, base_method = baseMethod,
                  sig_definition_threshold, path_ann_PCAWG_ID, tissue,
                  based_on, element,
                  selected_methods = NA,
                  compareRank_new = list(T, 'iDriver'))
  }
  
}


# ################ Save heatmap plot ################
# 
# rm(list = ls())
# 
# library(data.table)
# library(ComplexHeatmap)
# library(dplyr)
# library(tidyr)
# library(circlize)
# library(grid)
# 
# # --------------------------------------------------
# # 1. Read and combine all benchmark tables
# # --------------------------------------------------
# 
# path <- "../extdata/output/Benchmark/elemTypes/pooled_catQuartiles_withHyperMuts/tables"
# 
# files <- list.files(
#   path,
#   pattern = "_table_GoldStd_basedon_in_CGC_new_(CDS|NC)_fixedNumberOfElems\\.csv$",
#   full.names = TRUE
# )
# 
# all_tables <- rbindlist(
#   lapply(files, function(f) {
#     
#     cancer_type <- sub(
#       "_table_GoldStd_basedon_in_CGC_new_(CDS|NC)_fixedNumberOfElems\\.csv$",
#       "",
#       basename(f)
#     )
#     
#     dt <- fread(f)
#     dt[, cancerType := cancer_type]
#     
#     dt
#   }),
#   use.names = TRUE,
#   fill = TRUE
# )
# 
# # Exclude ncDriver_combined
# all_tables <- all_tables[method != "ncDriver_combined"]
# 
# # --------------------------------------------------
# # 2. Prepare data
# # --------------------------------------------------
# 
# data <- all_tables[, .(
#   cohort = cancerType,
#   elemType,
#   Method = method,
#   Value = AUPR
# )]
# 
# data[, METHOD_elem := paste0(Method, "::", elemType)]
# 
# data <- data[, .(cohort, METHOD_elem, Value)]
# 
# # Rename pan-cancer cohorts
# data[cohort == "Pan_Cancer", cohort := "Pancancer"]
# 
# data[
#   cohort == "Pancan-no-skin-melanoma-lymph",
#   cohort := "Pancancer*"
#   ]
# 
# # Convert to wide format
# heatmap_data <- dcast(
#   data,
#   METHOD_elem ~ cohort,
#   value.var = "Value",
#   fun.aggregate = mean
# )
# 
# # Extract element types and method names
# heatmap_data[, element_type := sub(
#   ".*::", "", METHOD_elem
# )]
# 
# heatmap_data[, method := sub(
#   "::.*", "", METHOD_elem
# )]
# 
# # Rename methods for display
# heatmap_data[, method := dplyr::recode(
#   method,
#   oncodriveFML_cadd = "oncodriveFML (CADD)",
#   oncodriveFML_vest3 = "oncodriveFML (vest3)"
# )]
# 
# # --------------------------------------------------
# # 3. Element-type annotation
# # --------------------------------------------------
# 
# element_names <- c(
#   "Enhancer"        = "Enhancers",
#   "3UTR"     = "3' UTR",
#   "5UTR"       = "5' UTR",
#   "CDS"      = "CDS",
#   "Core promter" = "Core Promoter"
# )
# 
# element_colors <- c(
#   "3' UTR"        = "#FC8D62",
#   "CDS"           = "#A6D854",
#   "5' UTR"        = "#8DA0CB",
#   "Core Promoter" = "#E78AC3",
#   
#   "Enhancers"     = "#66C2A5"
# )
# 
# element_factor <- factor(
#   heatmap_data$element_type,
#   levels = names(element_names),
#   labels = unname(element_names)
# )
# 
# element_type_labels <- unname(
#   element_names[heatmap_data$element_type]
# )
# 
# element_type_annotation <- rowAnnotation(
#   `element type` = element_type_labels,
#   col = list(
#     `element type` = element_colors
#   )
# )
# 
# # --------------------------------------------------
# # 4. Method annotation
# # --------------------------------------------------
# 
# method_colors <- c(
#   DriverPower            = "#317d89",
#   Dig                    = "black",
#   dNdScv                 = "#247740",
#   iDriver                = "darkred",
#   ActiveDriverWGS        = "#b2df8a",
#   ExInAtor               = "grey80",
#   LARVA                  = "#a1cbd2",
#   MutSig                 = "#E2A9B2",
#   NBR                    = "darkblue",
#   ncdDetect              = "#d7c154",
#   `oncodriveFML (CADD)`  = "#653780",
#   `oncodriveFML (vest3)` = "#cab2d6",
#   regDriver              = "#F89F5B"
# )
# 
# # Check for missing method colors
# missing_colors <- setdiff(
#   unique(heatmap_data$method),
#   names(method_colors)
# )
# 
# if (length(missing_colors) > 0) {
#   stop(
#     "Missing colors for methods: ",
#     paste(missing_colors, collapse = ", ")
#   )
# }
# 
# method_annotation <- rowAnnotation(
#   Method = heatmap_data$method,
#   col = list(
#     Method = method_colors
#   )
# )
# 
# # --------------------------------------------------
# # 5. Create numeric heatmap matrix
# # --------------------------------------------------
# 
# metadata_cols <- c(
#   "METHOD_elem",
#   "element_type",
#   "method"
# )
# 
# cancer_cols <- setdiff(
#   names(heatmap_data),
#   metadata_cols
# )
# 
# # Ensure all cancer columns are numeric
# for (col in cancer_cols) {
#   set(
#     heatmap_data,
#     j = col,
#     value = as.numeric(heatmap_data[[col]])
#   )
# }
# 
# mat <- as.matrix(
#   heatmap_data[, ..cancer_cols]
# )
# 
# # Replace NA and NaN with zero
# mat[is.na(mat)] <- 0
# 
# # --------------------------------------------------
# # 6. Define heatmap colors
# # --------------------------------------------------
# 
# # Positive values: white to red
# max_value <- max(mat, na.rm = TRUE)
# 
# if (max_value <= 0) {
#   stop("No positive AUPR values found in the heatmap matrix.")
# }
# min(mat[mat !=0])
# col_fun <- circlize::colorRamp2(
#   c(min(mat[mat !=0]),  max_value),
#   c( "white", "#E78AC3")
# )
# 
# # --------------------------------------------------
# # 7. Cell labels and zero-cell coloring
# # --------------------------------------------------
# 
# METHODs <- heatmap_data$method
# 
# cell_function <- function(j, i, x, y, width, height, fill) {
#   
#   # Draw gray background for zero values
#   if (mat[i, j] == 0) {
#     grid.rect(
#       x = x,
#       y = y,
#       width = width,
#       height = height,
#       gp = gpar(
#         fill = "grey80",
#         col = NA
#       )
#     )
#   }
#   
#   # Display AUPR value inside each cell
#   grid.text(
#     sprintf("%.2f", mat[i, j]),
#     x = x,
#     y = y,
#     gp = gpar(
#       fontsize = 8,
#       col = "black"
#     )
#   )
# }
# 
# # --------------------------------------------------
# # 8. Generate heatmap
# # --------------------------------------------------
# 
# 
# ht <- Heatmap(
#   mat,
#   name = "AUPR",
#   col = col_fun,
#   na_col = "grey80",
#   
#   row_split = element_factor,
#   row_labels = METHODs,
#   
#   show_row_names = FALSE,
#   show_column_names = TRUE,
#   column_names_rot = 80,
#   row_title_rot = 0,
#   
#   cluster_rows = FALSE,
#   cluster_columns = FALSE,
#   
#   cell_fun = cell_function,
#   
#   left_annotation = element_type_annotation,
#   right_annotation = method_annotation,
#   
#   heatmap_legend_param = list(
#     title = "AUPR",
#     legend_direction = "horizontal"
#   )
# )
# 
# # --------------------------------------------------
# # 9. Save heatmap as PNG
# # --------------------------------------------------
# 
# output_file <- paste0(
#   "../extdata/output/Figures/Supplementary/",
#   "heatmap_cancerTypes_tools.png"
# )
# 
# dir.create(
#   dirname(output_file),
#   recursive = TRUE,
#   showWarnings = FALSE
# )
# 
# png(
#   filename = output_file,
#   width = 10,
#   height = 9,
#   units = "in",
#   res = 300
# )
# 
# draw(
#   ht,
#   annotation_legend_side = "bottom",
#   heatmap_legend_side = "bottom",
#   merge_legend = FALSE
# )
# 
# dev.off()
# 
# cat(
#   "Heatmap saved to: ",
#   output_file,
#   "\n"
# )

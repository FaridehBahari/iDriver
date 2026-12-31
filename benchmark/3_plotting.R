rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
library(dplyr)
source('benchmark/functions_benchmark.R')
source('benchmark/plot_functions.R')

################# final save methods color for the legend ####################
path_save <- "../extdata/output/Figures/method_legend2.png"
save_legend_methodColors(path_save)

############################ final Fig3a_c: AUPR grouped barplot  ################
nonHyperCancers <- c(
  "Biliary-AdenoCA",  "Bladder-TCC",# "Bone-Leiomyo",
  "Bone-Osteosarc", "Pancan-no-skin-melanoma-lymph",
  "Breast-AdenoCa",   "CNS-GBM",   "CNS-Medullo",
  #            "CNS-Oligo",   "Cervix-SCC", 
  "CNS-PiloAstro",   "ColoRect-AdenoCA",
  "Eso-AdenoCa",  "Head-SCC" ,  "Kidney-RCC",   "Pan_Cancer",
  "Liver-HCC", "Lung-AdenoCA", "Lung-SCC", "Lymph-BNHL",
  "Lymph-CLL",  "Myeloid-MPN", "Ovary-AdenoCA",
  "Panc-AdenoCA",     "Panc-Endocrine", "Prost-AdenoCA",
  "Skin-Melanoma",
  "Stomach-AdenoCA",  "Thy-AdenoCA", "Uterus-AdenoCA"
) #  for "Cervix-SCC" there is just one method to compare with 
hyperCancers <- c()

path_save_tables_rmHypers <- "../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/tables/{cancer}_table_GoldStd_basedon_in_CGC_new_{elem}_fdr.csv"

path_save_tables_withHypers <- NA

save_name <- ''
path_save <- '../extdata/output/Figures/MainFigures/'


for (measure in c( 'AUPR')) { # 'AUC', 'F1'
  
  for (element_type in c('CDS', 'NC')) {
    
    save_grouped_barPlotAllCohorts(save_name, path_save, hyperCancers, nonHyperCancers,
                                   path_save_tables_withHypers,
                                   path_save_tables_rmHypers, measure, k = 5,
                                   element_type)
    
  }
}

 
# ############################ final Fig3b_d: AUPR line plot  ################
PATH_newRes <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                '../../Dig/output/elemDriver/withHyper_final_pvals/Pancan-no-skin-melanoma-lymph.results.tsv')
path_save_plot <- '../extdata/output/Figures/MainFigures/'

for (element in c('CDS', 'NC')) {
  save_AUPR_singleCohort(n = 600, PATH_newRes, c('iDriver', 'Dig'),
                         element, path_save_plot, based_on = 'in_CGC_new',
                         selected_methods_plots = NA,
                         'Pancan-no-skin-melanoma-lymph',
                         base_method = 'iDriver',
                         path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                         selected_methods_tables = NA
  )
}


# PATH_newRes <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
#                  '../../Dig/output/elemDriver/withHyper_final_pvals/Pan_Cancer.results.tsv')
# path_save_plot <- '../extdata/output/Figures/MainFigures/'
# 
# for (element in c('CDS', 'NC')) {
#   save_AUPR_singleCohort(n = 600, PATH_newRes, c('iDriver', 'Dig'),
#                          element, path_save_plot, based_on = 'in_CGC_new',
#                          selected_methods_plots = NA,
#                          'Pan_Cancer',
#                          base_method = 'iDriver',
#                          path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
#                          selected_methods_tables = NA
#   )
# }
# ############################ final Fig3e_f: top-k methods heatmap ################
rm(list = ls())
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')

path_save_tables_rmHypers <- "../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/tables/{cancer}_table_GoldStd_basedon_in_CGC_new_{elem}_fdr.csv"
path_saveFig <- '../extdata/output/Figures/'

save_heatmap_kTop(path_save_tables_rmHypers, path_saveFig)

############################ final SuppFig (cancer type line plots ... rmHyper) ############################
rm(list = ls())

source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')


PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv'
)

nonHyperCancerss <- c(
  "Bladder-TCC", "Bone-Osteosarc", "Breast-AdenoCa", #"Bone-Leiomyo"
  "CNS-Medullo", "CNS-PiloAstro", "Kidney-RCC", "Liver-HCC",
  "Lymph-CLL",  "Ovary-AdenoCA" ,
  "Panc-AdenoCA", "Panc-Endocrine", "Prost-AdenoCA" ) # "Myeloid-MPN", "Thy-AdenoCA",

save_AUPR_allCohorts(n = 150, PATHs_newResults_allCohorts, newRESULTS = c('iDriver', 'Dig'),
                     path_save_plot =  '../extdata/output/Figures/Supplementary/linePlots_allcohorts_noHyperCohorts/',
                     based_on = 'in_CGC_new',
                     selected_methods_plots = NA,
                     cohorts = nonHyperCancerss,
                     base_method = 'iDriver',
                     path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                     selected_methods_tables = NA)
##########################################################
rm(list = ls())

source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')


PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv')

nonHyperCancerss <- c(
  "Myeloid-MPN", "Thy-AdenoCA" ) # 

save_AUPR_allCohorts(n = 150, PATHs_newResults_allCohorts, newRESULTS = c('iDriver'),
                     path_save_plot =  '../extdata/output/Figures/Supplementary/linePlots_allcohorts_noHyperCohorts_withoutDig/',
                     based_on = 'in_CGC_new',
                     selected_methods_plots = NA,
                     cohorts = nonHyperCancerss,
                     base_method = 'iDriver',
                     path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                     selected_methods_tables = NA)

##########################################################
rm(list = ls())

source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')


PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv'
)

hyper_rm_Cancers <- c( "ColoRect-AdenoCA","CNS-GBM",
                       "Head-SCC", "Skin-Melanoma", "Lung-AdenoCA", "Lung-SCC",
                       "Stomach-AdenoCA", "Uterus-AdenoCA" ,  "Biliary-AdenoCA",
                       "Eso-AdenoCa", "Lymph-BNHL")
save_AUPR_allCohorts(n = 150, PATHs_newResults_allCohorts, newRESULTS = c('iDriver', 'Dig'),
                     path_save_plot =  '../extdata/output/Figures/Supplementary/linePlots_allcohorts_rmHyperCohorts/',
                     based_on = 'in_CGC_new',
                     selected_methods_plots = NA,
                     cohorts = hyper_rm_Cancers,
                     base_method = 'iDriver',
                     path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                     selected_methods_tables = NA)

##############
rm(list = ls())

source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')


PATHs_newResults_allCohorts <- c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_{cohort}.tsv',
                                 '../../Dig/output/elemDriver/withHyper_final_pvals/{cohort}.results.tsv'
)


hyper_Cancers <- c( "ColoRect-AdenoCA","CNS-GBM",
                    "Head-SCC", "Skin-Melanoma", "Lung-AdenoCA", "Lung-SCC",
                    "Stomach-AdenoCA", "Uterus-AdenoCA" ,  "Biliary-AdenoCA",
                    "Eso-AdenoCa", "Lymph-BNHL")

save_AUPR_allCohorts(n = 150, PATHs_newResults_allCohorts, newRESULTS = c('iDriver', 'Dig'),
                     path_save_plot =  '../extdata/output/Figures/Supplementary/linePlots_allcohorts_HyperCohorts/',
                     based_on = 'in_CGC_new',
                     selected_methods_plots = NA,
                     cohorts = hyper_Cancers,
                     base_method = 'iDriver',
                     path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                     selected_methods_tables = NA)



############################final SuppFig (Pancancers line plots ... withHyper) ############################
rm(list = ls())
source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')

PATH_newResults_list <- list(c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                      '../../Dig/output/elemDriver/withHyper_final_pvals/Pancan-no-skin-melanoma-lymph.results.tsv'),
                      c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                      '../../Dig/output/elemDriver/withHyper_final_pvals/Pan_Cancer.results.tsv'))


path_save_plot <- '../extdata/output/Figures/withHyper_plots/'

tissues <- c('Pancan-no-skin-melanoma-lymph', 'Pan_Cancer')
# tissue = 'Pancan-no-skin-melanoma-lymph'

for (i in 1:length(tissues)) {
  
  tissue = tissues[i]
  print(tissue)
  
  PATH_newResults <- PATH_newResults_list[[i]]
  
  for (element in c('CDS', 'NC')) {
    
    save_AUPR_singleCohort(n = 600, PATH_newResults, newRESULT = c('iDriver', 'Dig'),
                           element, path_save_plot, based_on = 'in_CGC_new',
                           selected_methods_plots = NA,
                           tissue,
                           base_method = 'iDriver',
                           path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                           selected_methods_tables = NA
    )
    
  }
  
  
}



############################ final SuppFig (withHyper) ############################
nonHyperCancers <- c("Pan_Cancer", "Pancan-no-skin-melanoma-lymph" , "ColoRect-AdenoCA","CNS-GBM", 
                     "Head-SCC", "Skin-Melanoma", "Lung-AdenoCA", "Lung-SCC",
                     "Stomach-AdenoCA", "Uterus-AdenoCA" ,  "Biliary-AdenoCA",
                     "Eso-AdenoCa", "Lymph-BNHL")
hyperCancers <- c()
path_save_tables_rmHypers <-"../extdata/output/Benchmark/pooled_catQuartiles_withHyperMuts/tables/{cancer}_table_GoldStd_basedon_in_CGC_new_{elem}_fdr.csv"
path_save_tables_withHypers <- NA
save_name <- ''
path_save <- '../extdata/output/Figures/Supplementary/withHyper/'

for (measure in c( 'AUPR')) { # 'AUC', 'F1'
  
  for (element_type in c('CDS', 'NC')) {
    save_kTop_methods(save_name, path_save, hyperCancers, nonHyperCancers,
                      path_save_tables_withHypers,
                      path_save_tables_rmHypers, measure, k = 2, element_type)
    
    save_grouped_barPlotAllCohorts(save_name, path_save, hyperCancers, nonHyperCancers,
                                   path_save_tables_withHypers,
                                   path_save_tables_rmHypers, measure, k = 5,
                                   element_type)
    
  }
}


rm(list = ls())
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

source('benchmark/plot_functions.R')
source('benchmark/functions_benchmark.R')

path_save_tables_rmHypers <-"../extdata/output/Benchmark/pooled_catQuartiles_withHyperMuts/tables/{cancer}_table_GoldStd_basedon_in_CGC_new_{elem}_fdr.csv"

path_saveFig <- '../extdata/output/Figures/Supplementary/withHyper/'

save_heatmap_kTop(path_save_tables_rmHypers, path_saveFig, with_hypers = T,
                  save_name = 'supp_heatmapKtop') # Should change some lines in the prepare_data_kTop() from functions_benchmark.R

################# supp Fig OnlyHyper #####################
rm(list = ls())
source('OnlyHyperMuts/compare_onlyHyper_subsamples.R')
nTop <- 50
PATHs <- c('../extdata/output_release2.0/observed/onlyHyperMuts/update_eMET/observed_withHyperUpdate_cancerSpRho.tsv',
           '../extdata/output_release2.0/subsamples69/subsamples_subsample_1.tsv',
           '../extdata/output_release2.0/subsamples69/subsamples_subsample_2.tsv',
           '../extdata/output_release2.0/subsamples69/subsamples_subsample_3.tsv',
           '../extdata/output_release2.0/subsamples69/subsamples_subsample_4.tsv',
           '../extdata/output_release2.0/subsamples69/subsamples_subsample_5.tsv')

newRES <- c('Hypermutated ', "Subsample 1", "Subsample 2", "Subsample 3", "Subsample 4", "Subsample 5")

for(elem in c('CDS', 'non_coding')){
  save_onlyHyperPlo(elem, nTop, PATHs, newRES, 
                    path_save = '../extdata/output_release2.0/Figures/Supplementary/')
  
}

############################ final Fig1( scatter perElem cadd scores) ############################
rm(list = ls())
library(ggplot2)
library(data.table)
library(dplyr)
library(scales)
library(ggrepel)
source('benchmark/plot_functions.R')

path_res <- '../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv'
path_sigHits <- '../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/SigHits/allSigHits.tsv'
path_save <- '../extdata/output/Figures/MainFigures/'

save_scores_scatterPlots(path_res, path_sigHits, path_save, 'CDS',save_name = 'Fig1')
save_scores_scatterPlots(path_res, path_sigHits, path_save, 'NC',save_name = 'Fig1')

############################ final Fig1 (nMuts per cohort) ############################
rm(list = ls())

source('benchmark/plot_functions.R')
library(dplyr)
library(ggplot2)
library(data.table)

path_donorInfo <- '../extdata/procInput/iDriverInputs/donorInfo.tsv'
path_save <- '../extdata/output/Figures/MainFigures/'


nMuts_perCohort_stackedPlot(path_donorInfo, path_save, save_name = 'Fig1a')
############################ final Fig (Top 60 mutated genes accross samples with scores (stack)) ############################
rm(list = ls())

library(dplyr)
library(ggplot2)
library(ggpattern)
library(ggtext)
library(data.table)

source("main/functions_iDriver.R")
source("benchmark/functions_annotate_elements.R")

study <- 'observed'

path_MutData <- "../extdata/procInput/iDriverInputs/mutData.tsv"
path_donorInfo <- '../extdata/procInput/iDriverInputs/donorInfo.tsv'
path_pElem <- '../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/pElems/eMET_orig_pElmens.tsv'
path_Mu_sd <- '../extdata/procInput/Mu_sd/elemType/observed/Pancan-no-skin-melanoma-lymph_CADD6_elemTypeParams.tsv'

donorInfo <- select_cohort(path_donorInfo = path_donorInfo,
                           exclude_lymph_melanoma = T, exclude_hyper_mutated = T,
                           cohort = 'Pancan-no-skin-melanoma-lymph')

path_observed_scores <- "../extdata/procInput/iDriverInputs/cadd_scores.tsv"
mutData <- create_per_cohort_MutData(donorInfo, path_MutData, path_observed_scores)
df <- add_methodSpecific_params(mutData, path_Mu_sd, path_pElem)

df_counts <- df %>%
  group_by(PCAWG_ID) %>%
  summarise(nObs = n()) %>%
  arrange(desc(nObs))
df_counts <- df_counts[!duplicated(df_counts),]
df_counts <- df_counts[!grepl('lncrna', df_counts$PCAWG_ID),]
df_counts <- df_counts[!grepl('gc19_pc.ss', df_counts$PCAWG_ID),]
df_counts <- left_join(df_counts, df)
df_counts$geneSymbol <- extract_HugoSymbol(df_counts$PCAWG_ID)

path_ann <- 'data/drivers.csv'
path_sigHits <- '../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/SigHits/allSigHits.tsv'
sig <- fread(path_sigHits)
sig <- sig[sig$cohort == 'Pancan-no-skin-melanoma-lymph',]
ann <- fread(path_ann)
ann$sigHit <- ifelse(ann$PCAWG_IDs %in% sig$PCAWG_ID, T, F)




create_per_elem_PredObsBarplot <- function(df_counts, ann, elem) {
  
  # --------------------------------------------------
  # 1. Join annotations
  # --------------------------------------------------
  
  if (elem != "enhancers") {
    
    df_counts <- dplyr::left_join(
      df_counts,
      ann,
      by = c("geneSymbol", "PCAWG_ID" = "PCAWG_IDs")
    )
    
    rotLable <- 45
    
  } else {
    
    df_counts <- df_counts %>%
      dplyr::filter(grepl("enhancers", PCAWG_ID))
    
    df_counts <- dplyr::left_join(
      df_counts,
      ann,
      by = c("PCAWG_ID" = "PCAWG_IDs")
    )
    
    rotLable <- 70
  }
  
  # --------------------------------------------------
  # 2. Filter the requested element type
  # --------------------------------------------------
  
  df <- df_counts %>%
    dplyr::filter(GenomicElement == elem) %>%
    dplyr::distinct()
  
  # Extract gene symbol for enhancers
  if (elem == "enhancers") {
    
    df$geneSymbol <- vapply(
      strsplit(df$PCAWG_ID, "::"),
      function(x) {
        if (length(x) >= 2) x[2] else NA_character_
      },
      character(1)
    )
    
    df <- df %>%
      dplyr::filter(!is.na(geneSymbol))
  }
  
  # --------------------------------------------------
  # 3. Summarise counts and annotations per gene
  # --------------------------------------------------
  
  df_gene <- df %>%
    dplyr::group_by(geneSymbol) %>%
    dplyr::summarise(
      
      nObs_total = dplyr::first(nObs),
      nPred_total = dplyr::first(nPred),
      
      in_CGC_new = any(in_CGC_new %in% TRUE),
      in_oncoKB = any(in_oncoKB %in% TRUE),
      in_pcawg = any(in_pcawg %in% TRUE),
      sigHit = any(sigHit %in% TRUE),
      
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(nObs_total))
  
  # --------------------------------------------------
  # 4. Select top 60 genes
  # --------------------------------------------------
  
  df_gene <- df_gene %>%
    dplyr::slice_head(n = 60)
  
  df <- df %>%
    dplyr::filter(geneSymbol %in% df_gene$geneSymbol)
  
  # --------------------------------------------------
  # 5. Assign annotation-dependent colors
  # --------------------------------------------------
  
  df_gene$gene_colors <- vapply(
    seq_len(nrow(df_gene)),
    function(i) {
      
      in_CGC <- df_gene$in_CGC_new[i]
      in_onco <- df_gene$in_oncoKB[i]
      in_pcawg <- df_gene$in_pcawg[i]
      sigHit <- df_gene$sigHit[i]
      
      if (!in_CGC && !in_onco && !in_pcawg && !sigHit) {
        
        "grey60"
        
      } else if (in_CGC) {
        
        "#238b45"
        
      } else if (in_onco) {
        
        "#08306b"
        
      } else if (in_pcawg) {
        
        "black"
        
      } else if (sigHit) {
        
        "red"
        
      }
      
    },
    character(1)
  )
  
  # --------------------------------------------------
  # 6. Create gene labels
  # --------------------------------------------------
  
  df_gene <- df_gene %>%
    dplyr::mutate(
      geneSymbol = as.character(geneSymbol),
      
      gene_label = ifelse(
        sigHit,
        paste0("*", geneSymbol),
        geneSymbol
      )
    )
  
  # --------------------------------------------------
  # 7. Set gene order
  # --------------------------------------------------
  
  gene_levels <- df_gene$geneSymbol
  
  df_gene <- df_gene %>%
    dplyr::mutate(
      geneSymbol = factor(
        geneSymbol,
        levels = gene_levels
      )
    )
  
  df <- df %>%
    dplyr::mutate(
      geneSymbol = factor(
        as.character(geneSymbol),
        levels = gene_levels
      )
    ) %>%
    dplyr::arrange(geneSymbol, score)
  
  # --------------------------------------------------
  # 8. Create named HTML labels
  # --------------------------------------------------
  
  label_map <- stats::setNames(
    
    paste0(
      "<span style='color:",
      df_gene$gene_colors,
      "'>",
      df_gene$gene_label,
      "</span>"
    ),
    
    as.character(df_gene$geneSymbol)
  )
  
  # --------------------------------------------------
  # 9. Generate plot
  # --------------------------------------------------
  
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = geneSymbol,
      y = 1,
      fill = score
    )
  ) +
    
    # Observed mutations with score gradient
    ggplot2::geom_bar(
      stat = "identity",
      position = "stack"
    ) +
    
    # Score gradient
    ggplot2::scale_fill_gradient2(
      low = "#2171B5",
      mid = "white",
      high = "#C41E1E",
      midpoint = unique(df$Mu)[1],
      name = "Score"
    ) +
    
    # Predicted mutation counts
    ggpattern::geom_col_pattern(
      data = df_gene,
      
      ggplot2::aes(
        x = geneSymbol,
        y = nPred_total,
        fill = NA
      ),
      
      inherit.aes = FALSE,
      colour = "grey60",
      fill = NA,
      pattern = "stripe",
      pattern_spacing = 0.02,
      pattern_colour = "grey60",
      pattern_density = 0.03
    ) +
    
    # Observed mutation counts
    ggpattern::geom_col_pattern(
      data = df_gene,
      
      ggplot2::aes(
        x = geneSymbol,
        y = nObs_total,
        fill = NA
      ),
      
      inherit.aes = FALSE,
      colour = "darkred",
      fill = NA,
      pattern = "none",
      pattern_density = 0.05
    ) +
    
    # X-axis labels
    ggplot2::scale_x_discrete(
      labels = label_map,
      drop = FALSE
    ) +
    
    # Theme
    theme_minimal(base_size = 14) +
    
    theme(
      axis.text.x = ggtext::element_markdown(
        angle = rotLable,
        hjust = 1,
        vjust = 1,
        size = 13
      ),
      
      # This is the important addition for ggplot2 4.0+
      axis.text.x.bottom = ggtext::element_markdown(
        angle = rotLable,
        hjust = 1,
        vjust = 1,
        size = 13
      ),
      axis.text.y = element_text(
        size = 14  # Y-axis numbers
      ),
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black")
    )
  
  
  return(p)
}


# --------------------------------------------------
# 10. Generate plots
# --------------------------------------------------
dir.create("../extdata/output/Figures/MainFigures/predObs/",
           recursive = T, showWarnings = F)


# Element types and corresponding output filenames
elem_types <- c(
  "gc19_pc.cds",
  "gc19_pc.3utr",
  "enhancers",
  "gc19_pc.promCore",
  "gc19_pc.5utr"
)

file_names <- c(
  "CDS",
  "3UTR",
  "enhancer",
  "promCore",
  "5UTR"
)

# Output directory
out_dir <- "../extdata/output/Figures/MainFigures/predObs"

# Generate and save plots
plots <- list()

for (i in seq_along(elem_types)) {
  
  elem <- elem_types[i]
  
  message("Generating plot for: ", elem)
  
  p <- create_per_elem_PredObsBarplot(
    df_counts,
    ann,
    elem = elem
  )
  
  plots[[elem]] <- p
  
  ggsave(
    filename = file.path(
      out_dir,
      paste0(file_names[i], "_PredObs.png")
    ),
    plot = p,
    width = 18,
    height = 7,
    dpi = 300
  )
}




################### nFPs heatmap ######################
rm(list = ls())
library(circlize)
library(ggtext)
library(ggplot2)
library(data.table)

source('benchmark/plot_functions.R')

path_all_methods_nFPs <- '../extdata/output_release2.0/simulated/all_methods_nFPs/nFPs_vsPCAWG_dpIdrBase_codingNCoding.tsv'
path_save <- '../extdata/output_release2.0/Figures/MainFigures/'
save_nFPs_heatmap(path_all_methods_nFPs, elem = 'Coding',path_save)
save_nFPs_heatmap(path_all_methods_nFPs, elem = 'Non-coding',path_save)
save_nFPs_heatmap(path_all_methods_nFPs = '../extdata/output_release2.0/simulated/all_methods_nFPs/nFPs_vsPCAWG.tsv', elem = '',path_save)

################### final stacked Bar Ablation ######################
rm(list = ls())
library(data.table)
library(ggplot2)

source('benchmark/plot_functions.R')

path_tables <- '../extdata/output/Benchmark/iDriver_variations/finalTabs/'
path_save <- '../extdata/output/Figures/MainFigures/'

save_ablation_stackedPlot(path_tables, path_save)



################### final upset Ablation ######################
rm(list = ls())

library(data.table)
library(UpSetR)
library(dplyr)

source('benchmark/plot_functions.R')

path_files <- c('../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/SigHits/allSigHits.tsv',
                '../extdata/output/Benchmark/populationLevel_catQuartiles_rmHyperMuts/SigHits/allSigHits_popLvl.tsv',
                '../extdata/output/Benchmark/only_rec_SigHits_allSigHits.tsv'
                )
path_save <- '../extdata/output/Figures/MainFigures/'


save_upsetAblations(path_files, path_save, save_name = 'x', Just_cds = T)
save_upsetAblations(path_files, path_save, save_name = 'xallElems', Just_cds = F)



rm(list = ls())

library(data.table)
library(UpSetR)
library(dplyr)
library(ComplexHeatmap)

get_gene_color <- function(gene, df) {
  gene_rows <- df[df$geneSymbol == gene, ]
  in_CGC_new <- any(gene_rows$in_CGC_new)
  in_onco <- any(gene_rows$in_oncoKB)
  in_pcawg <- any(gene_rows$in_pcawg)
  
  if (!in_CGC_new && !in_onco && !in_pcawg) {
    "red"
  } else if (in_CGC_new) {
    "#238b45"
  } else if (in_onco) {
    "#08306b"
  } else {
    "black"
  }
}

path_files <- c('../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/SigHits/allSigHits.tsv',
                '../extdata/output/Benchmark/populationLevel_catQuartiles_rmHyperMuts/SigHits/allSigHits_popLvl.tsv',
                '../extdata/output/Benchmark/only_rec_SigHits_allSigHits.tsv')

dfs <- lapply(path_files, function(s){
  df <- fread(s)
  df <- df[which(!df$cohort %in% c('Pan_Cancer', 'Lymph-BNHL', 'Pancan-no-skin-melanoma-lymph')),]
  df <- df[grepl('gc19_pc.cds', df$PCAWG_ID),]
  df
})

df1 <- dfs[[1]]
df2 <- dfs[[2]]
df3 <- dfs[[3]]

# --- Create a combined list ---
gene_list <- list(
  iDriver = df1$geneSymbol,
  `Population-level` = df2$geneSymbol,
  `Only-recurrence` = df3$geneSymbol
)



exclusive_iDriver <- setdiff(
  gene_list$iDriver,
  union(gene_list$`Population-level`, gene_list$`Only-recurrence`)
)
x <- unique(union(union(gene_list$`Population-level`, gene_list$`Only-recurrence`), gene_list$iDriver))
length(exclusive_iDriver)   # number of exclusive genes
(exclusive_iDriver) 

excls <- df1[(df1$geneSymbol %in% exclusive_iDriver) & df1$type_of_element == 'gc19_pc.cds',]



# Make wide matrix: genes x cohorts
mat <- table(excls$geneSymbol)  # 1 if present, 0 otherwise
mat <- ifelse(mat > 0, 1, 0)   # binary matrix
mat <- as.matrix(mat)

# Assign all cells white
col_fun <- c("0"="white","1"="white")

# Row labels colors
gene_colors <- sapply(rownames(mat), get_gene_color, df=excls)

# Build heatmap
ht_main <- Heatmap(mat,
        name = "presence",
        col = col_fun,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_column_names = F,
        row_labels = rownames(mat),
        row_names_gp = gpar(col = gene_colors, fontsize = 20, fontface = "italic"),
        show_heatmap_legend = FALSE)

draw(ht_main)



################### compare FI only methods (CADD) ################### 
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('benchmark/functions_benchmark.R')
source('benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output_release1.0/observed/burdenFree_rmHypermutated_Rho0/observed_observed_Pancan-no-skin-melanoma-lymph_betaRho0.tsv',
                     # '../extdata/output_release2.0/observed/Burden_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                     '../extdata/output_release1.0_tmp_testing/observed/compCADD/output.tsv',
                     '../extdata/output_release1.0_tmp_testing/observed/compCADD/pcawg_oncodriveFML_pancannoLnoM.tsv')

newRES <- c('iDriver', 'compositeDriverCADD', "oncodriveFML_cadd")
tissue <- 'Pancan-no-skin-melanoma-lymph'
path_save_plot <- '../extdata/output_release1.0/Benchmark/iDriver_onlyFI_plots/'#'../extdata/output_release2.0/Benchmark/iDriver_onlyFI_plots/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        tissue, base_method = 'iDriver',
                                        path_ann_PCAWG_ID = '../extdata/procInput/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}
#################### iDriver variations (rmHyper--AUPR line plots) #################### 
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('benchmark/functions_benchmark.R')
source('benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output_release2.0/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                     '../extdata/output_release2.0/observed/Burden_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                     '../extdata/output_release2.0/observed/population_level/pooled_betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                     '../extdata/output_release2.0/observed/Rho0/pooled_betaRho0_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                     '../extdata/output_release2.0/observed/FI_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')

newRES <- c('iDriver', "iDriver (FI-Only)", "iDriver (Population-level)",
            "iDriver (Uncorrelated)", "iDriver (Recurrence-Only)")

path_save_plot <- '../extdata/output_release2.0/Benchmark/iDriver_variations/LinePlots/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        'Pancan-no-skin-melanoma-lymph', base_method = 'iDriver',
                                        path_ann_PCAWG_ID = '../extdata/procInput/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}

###################
library(data.table)
library(dplyr)
source('benchmark/functions_benchmark.R')
source('benchmark/plot_functions.R')

cancer_types <- c(#"Bone-Leiomyo", "CNS-PiloAstro",  "Myeloid-MPN",
  "Biliary-AdenoCA",  "Bladder-TCC", 
  "Bone-Osteosarc", 
  "Breast-AdenoCa",   "CNS-GBM",   "CNS-Medullo",
  # "CNS-Oligo",   "Cervix-SCC", 
  "ColoRect-AdenoCA",
  "Eso-AdenoCa",  "Head-SCC" ,  "Kidney-RCC", 
  "Liver-HCC", "Lung-AdenoCA", "Lung-SCC", "Lymph-BNHL",
  "Lymph-CLL",  
  "Ovary-AdenoCA",
  "Panc-AdenoCA",     "Panc-Endocrine",   "Prost-AdenoCA",
  "Skin-Melanoma",
  "Stomach-AdenoCA",  "Thy-AdenoCA", "Uterus-AdenoCA"
) 

path_save_tables_rmHypers <- "../extdata/output_release2.0/Benchmark/pooled_catQuartiles_rmHyperMuts/tables/{cancer}_table_GoldStd_basedon_in_CGC_new_{elem}_fdr.csv"



get_topCohorts <- function(path_save_tables_rmHypers, cancer_types){
  methods <- extract_topK_methods(cancer_types, measure = 'AUPR', k = 1,
                                  path_save_tables_rmHypers, element_type = 'CDS')
  methods <- methods[methods$method == 'iDriver',]
  
  methods_nc <- extract_topK_methods(cancer_types, measure = 'AUPR', k = 1,
                                     path_save_tables_rmHypers, element_type = 'NC')
  methods_nc <- methods_nc[methods_nc$method == 'iDriver',]
  both_top <- intersect(methods$cancer_type, methods_nc$cancer_type)
  nc_top <- methods_nc$cancer_type[!methods_nc$cancer_type %in% both_top]
  
  list('nc_top' = nc_top,
       'both_top' = both_top)
}

get_topCohorts(path_save_tables_rmHypers, cancer_types)
############################################ Save heatmap per elemType legends (final) #################################################


############################################
# Heatmap with element-specific AUPR legends
# and Bold black values for maximum AUPR
############################################

rm(list = ls())

library(data.table)
library(ComplexHeatmap)
library(dplyr)
library(tidyr)
library(circlize)
library(grid)

# --------------------------------------------------
# 1. Read and combine all benchmark tables
# --------------------------------------------------

path <- "../extdata/output/Benchmark/elemTypes/pooled_catQuartiles_withHyperMuts/tables"

files <- list.files(
  path,
  pattern = "_table_GoldStd_basedon_in_CGC_new_(CDS|NC)_fixedNumberOfElems\\.csv$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No benchmark CSV files found in: ", path)
}

all_tables <- rbindlist(
  lapply(files, function(f) {
    
    cancer_type <- sub(
      "_table_GoldStd_basedon_in_CGC_new_(CDS|NC)_fixedNumberOfElems\\.csv$",
      "",
      basename(f)
    )
    
    dt <- fread(f)
    dt[, cancerType := cancer_type]
    
    dt
  }),
  use.names = TRUE,
  fill = TRUE
)

# Exclude ncDriver_combined
all_tables <- all_tables[method != "ncDriver_combined"]


# --------------------------------------------------
# 2. Prepare data
# --------------------------------------------------

data <- all_tables[, .(
  cohort = cancerType,
  elemType,
  Method = method,
  Value = AUPR
)]

data[, METHOD_elem := paste0(Method, "::", elemType)]

data <- data[, .(cohort, METHOD_elem, Value)]

# Rename pan-cancer cohorts
data[cohort == "Pan_Cancer", cohort := "Pancancer"]

data[
  cohort == "Pancan-no-skin-melanoma-lymph",
  cohort := "Pancancer*"
]

# Convert to wide format
heatmap_data <- dcast(
  data,
  METHOD_elem ~ cohort,
  value.var = "Value",
  fun.aggregate = mean
)

# Extract element types and method names
heatmap_data[, element_type := sub(
  ".*::", "", METHOD_elem
)]

heatmap_data[, method := sub(
  "::.*", "", METHOD_elem
)]

# Rename methods for display
heatmap_data[, method := dplyr::recode(
  method,
  oncodriveFML_cadd = "oncodriveFML (CADD)",
  oncodriveFML_vest3 = "oncodriveFML (vest3)"
)]


# --------------------------------------------------
# 3. Element-type annotation
# --------------------------------------------------

element_names <- c(
  "Enhancer"       = "Enhancers",
  "3UTR"           = "3' UTR",
  "5UTR"           = "5' UTR",
  "CDS"            = "CDS",
  "Core promter"   = "Core Promoter"
)

element_colors <- c(
  "3' UTR"        = "#FC8D62",
  "CDS"           = "#A6D854",
  "5' UTR"        = "#8DA0CB",
  "Core Promoter" = "#E78AC3",
  "Enhancers"     = "#66C2A5"
)

element_type_labels <- unname(
  element_names[heatmap_data$element_type]
)

# Check element-type mappings
if (anyNA(element_type_labels)) {
  
  missing_types <- unique(
    heatmap_data$element_type[is.na(element_type_labels)]
  )
  
  stop(
    "Missing element type mappings: ",
    paste(missing_types, collapse = ", ")
  )
}

element_factor <- factor(
  element_type_labels,
  levels = unname(element_names)
)

element_type_annotation <- rowAnnotation(
  `element type` = element_type_labels,
  col = list(
    `element type` = element_colors
  )
)


# --------------------------------------------------
# 4. Method annotation
# --------------------------------------------------

method_colors <- c(
  DriverPower            = "#317d89",
  Dig                    = "black",
  dNdScv                 = "#247740",
  iDriver                = "darkred",
  ActiveDriverWGS        = "#b2df8a",
  ExInAtor               = "grey80",
  LARVA                  = "#a1cbd2",
  MutSig                 = "#E2A9B2",
  NBR                    = "darkblue",
  ncdDetect              = "#d7c154",
  `oncodriveFML (CADD)`  = "#653780",
  `oncodriveFML (vest3)` = "#cab2d6",
  regDriver              = "#F89F5B"
)

missing_colors <- setdiff(
  unique(heatmap_data$method),
  names(method_colors)
)

if (length(missing_colors) > 0) {
  stop(
    "Missing colors for methods: ",
    paste(missing_colors, collapse = ", ")
  )
}

method_annotation <- rowAnnotation(
  Method = heatmap_data$method,
  col = list(
    Method = method_colors
  )
)


# --------------------------------------------------
# 5. Create numeric AUPR matrix
# --------------------------------------------------

metadata_cols <- c(
  "METHOD_elem",
  "element_type",
  "method"
)

cancer_cols <- setdiff(
  names(heatmap_data),
  metadata_cols
)

# Ensure cancer columns are numeric
for (col in cancer_cols) {
  
  set(
    heatmap_data,
    j = col,
    value = as.numeric(heatmap_data[[col]])
  )
}

# Original AUPR matrix
mat <- as.matrix(
  heatmap_data[, ..cancer_cols]
)

storage.mode(mat) <- "numeric"

# Treat missing values as zero
mat[is.na(mat) | is.nan(mat)] <- 0

# Convert AUPR to percentage
mat <- mat * 100

if (any(mat < 0, na.rm = TRUE)) {
  stop("AUPR values cannot be negative.")
}

METHODs <- heatmap_data$method


# --------------------------------------------------
# 6. Identify maximum AUPR for each cancer type
#    within each element type
# --------------------------------------------------

max_cells <- matrix(
  FALSE,
  nrow = nrow(mat),
  ncol = ncol(mat),
  dimnames = dimnames(mat)
)

for (el in unique(element_type_labels)) {
  
  rows <- which(element_type_labels == el)
  
  for (j in seq_len(ncol(mat))) {
    
    values <- mat[rows, j]
    
    max_value <- max(values, na.rm = TRUE)
    
    # Highlight all tied maximum values
    if (is.finite(max_value) && max_value > 0) {
      
      max_rows <- rows[values == max_value]
      
      max_cells[max_rows, j] <- TRUE
    }
  }
}

cat("\nNumber of highlighted cells:",
    sum(max_cells), "\n")


# --------------------------------------------------
# 7. Define independent color scales for each
#    element type
# --------------------------------------------------

low_color  <- "white"
high_color <- "#E78AC3" 

element_types_present <- unique(element_type_labels)

element_color_functions <- list()
element_ranges <- list()

for (el in element_types_present) {
  
  rows <- which(element_type_labels == el)
  
  values <- as.numeric(
    mat[rows, , drop = FALSE]
  )
  
  positive_values <- values[
    is.finite(values) & values > 0
  ]
  
  if (length(positive_values) == 0) {
    
    actual_min <- 0
    actual_max <- 0
    
    scale_min <- 0
    scale_max <- 1
    
  } else {
    
    actual_min <- min(positive_values)
    actual_max <- max(positive_values)
    
    scale_min <- actual_min
    scale_max <- actual_max
    
    # colorRamp2 requires distinct breakpoints
    if (scale_min == scale_max) {
      
      delta <- max(abs(scale_min) * 0.01, 1e-6)
      
      scale_min <- max(0, scale_min - delta)
      scale_max <- scale_max + delta
    }
  }
  
  element_ranges[[el]] <- c(
    min = actual_min,
    max = actual_max
  )
  
  element_color_functions[[el]] <- circlize::colorRamp2(
    c(scale_min, scale_max),
    c(low_color, high_color)
  )
}

# Print AUPR ranges
cat("\nAUPR ranges by element type:\n")

for (el in element_types_present) {
  
  r <- element_ranges[[el]]
  
  cat(
    sprintf(
      "%-16s min = %.4f; max = %.4f\n",
      el,
      r["min"],
      r["max"]
    )
  )
}


# --------------------------------------------------
# 8. Cell drawing function
#    Original colors + corrected diagonal hatching
# --------------------------------------------------

# --------------------------------------------------
# 8. Cell drawing function
#    Bold numbers for maximum AUPR
# --------------------------------------------------

cell_function <- function(j, i, x, y, width, height, fill) {
  
  value <- mat[i, j]
  
  el <- element_type_labels[i]
  
  # Determine original cell color
  if (value == 0) {
    
    cell_fill <- "grey80"
    
  } else {
    
    cell_fill <- element_color_functions[[el]](value)
  }
  
  # Draw cell background
  grid.rect(
    x = x,
    y = y,
    width = width,
    height = height,
    gp = gpar(
      fill = cell_fill,
      col = NA
    )
  )
  
  # Bold font for maximum AUPR
  is_max <- max_cells[i, j]
  
  grid.text(
    sprintf("%.2f", value),
    x = x,
    y = y,
    gp = gpar(
      fontsize = 8,
      fontface = if (is_max) "bold" else "plain",
      col = if (value == 0) "grey80" else if (is_max) "black" else "#48494B"
    )
  )
}

# --------------------------------------------------
# 9. Create separate legends for element types
# --------------------------------------------------

element_legends <- list()

for (el in element_types_present) {
  
  r <- element_ranges[[el]]
  
  if (r["min"] == r["max"]) {
    
    legend_at <- r["min"]
    
  } else {
    
    legend_at <- pretty(
      c(r["min"], r["max"]),
      n = 3
    )
    
    legend_at <- legend_at[
      legend_at >= r["min"] &
        legend_at <= r["max"]
    ]
    
    legend_at <- sort(unique(c(
      r["min"],
      legend_at,
      r["max"]
    )))
  }
  
  element_legends[[el]] <- Legend(
    title = paste0(
      el,
      "\nAUPR"
    ),
    col_fun = element_color_functions[[el]],
    at = legend_at,
    labels = formatC(
      legend_at,
      format = "fg",
      digits = 3
    ),
    direction = "horizontal",
    legend_width = unit(3, "cm")
  )
}


# --------------------------------------------------
# 10. Create legend for maximum AUPR hatching
# --------------------------------------------------

max_legend <- Legend(
  title = "Best performing method",
  labels = "Maximum AUPR",
  type = "points",
  pch = 4,
  legend_gp = gpar(
    col = "black",
    lwd = 1.5
  )
)


# --------------------------------------------------
# 11. Generate heatmap
# --------------------------------------------------

global_range <- range(
  mat[mat > 0],
  finite = TRUE
)

if (length(global_range) < 2 ||
    diff(global_range) == 0) {
  
  center <- if (length(global_range) == 0) {
    0.5
  } else {
    global_range[1]
  }
  
  global_range <- c(
    max(0, center - 1e-6),
    center + 1e-6
  )
}

global_col_fun <- circlize::colorRamp2(
  global_range,
  c(low_color, high_color)
)

ht <- Heatmap(
  mat,
  name = "AUPR",
  col = global_col_fun,
  
  show_heatmap_legend = FALSE,
  
  na_col = "grey80",
  
  row_split = element_factor,
  row_labels = METHODs,
  
  show_row_names = FALSE,
  show_column_names = TRUE,
  column_names_rot = 80,
  row_title_rot = 0,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  cell_fun = cell_function,
  
  left_annotation = element_type_annotation,
  right_annotation = method_annotation
)


# --------------------------------------------------
# 12. Save heatmap as PNG
# --------------------------------------------------

output_file <- paste0(
  "../extdata/output/Figures/Supplementary/",
  "heatmap_cancerTypes_tools_elemTypeRange_maxBold.png"
)

dir.create(
  dirname(output_file),
  recursive = TRUE,
  showWarnings = FALSE
)

png(
  filename = output_file,
  width = 14,
  height = 10,
  units = "in",
  res = 300
)

draw(
  ht,
  annotation_legend_side = "bottom",
  annotation_legend_list = c(
    element_legends,
    list(max_legend)
  ),
  merge_legend = FALSE
)

dev.off()

cat(
  "\nHeatmap saved to: ",
  output_file,
  "\n"
)


# --------------------------------------------------
# 13. Save each element-type legend separately
# --------------------------------------------------

legend_dir <- paste0(
  "../extdata/output/Figures/Supplementary/",
  "element_type_legends"
)

dir.create(
  legend_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

for (el in names(element_legends)) {
  
  safe_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    el
  )
  
  legend_file <- file.path(
    legend_dir,
    paste0(
      "AUPR_legend_",
      safe_name,
      ".png"
    )
  )
  
  png(
    filename = legend_file,
    width = 5,
    height = 1.8,
    units = "in",
    res = 300
  )
  
  grid.newpage()
  
  grid.draw(
    element_legends[[el]]
  )
  
  dev.off()
  
  cat(
    "Legend saved to:",
    legend_file,
    "\n"
  )
}


# --------------------------------------------------
# 14. Save maximum-AUPR legend separately
# --------------------------------------------------

png(
  filename = file.path(
    legend_dir,
    "Maximum_AUPR_hatching_legend.png"
  ),
  width = 4,
  height = 1.5,
  units = "in",
  res = 300
)

grid.newpage()
grid.draw(max_legend)

dev.off()

cat("\nAll heatmaps and legends saved successfully.\n")

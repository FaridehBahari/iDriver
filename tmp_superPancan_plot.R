#######################################################################################################################
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('../iDriver/benchmark/functions_benchmark.R')
source('../iDriver/benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
'../extdata/output/ICGC_final/rmHyper/observed_Pan_Cancer.tsv',
                     
'../extdata/output/ICGC_final/withHyper/observed_Pan_Cancer.tsv',
'../extdata/output/SuperPancan_final/rmHyperMutated/Pan_Cancer/iDriver_SuperPancan_final.tsv',
'../extdata/output/SuperPancan_final/withHyperMutated/Pan_Cancer/iDriver_SuperPancan_final.tsv'
)

newRES <- c("PCAWG (non-hypermutated)", "PCAWG (with hypermutated)", 
"ICGC (non-hypermutated)", "ICGC (with hypermutated)",
 "Meta (non-hypermutated)", "Meta (with hypermutated)")
tissue <- 'Pan_Cancer'
path_save_plot <- '../extdata/output/Figures/ICGC_pcawg/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        tissue, base_method = 'Meta (with hypermutated)',
                                        path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}

#######################################################################################################################
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('../iDriver_beforeRevision/benchmark/functions_benchmark.R')
source('../iDriver_beforeRevision/benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/observed_Pan_Cancer.tsv',
                     '../extdata/output/Meta/withHyper/observed_Pan_Cancer.tsv',
                     '../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/rmHypers/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_final/withHyper/observed_Pan_Cancer.tsv',
'../extdata/output/ICGC/withHyper/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv'
                     
)

newRES <- c('iDriver',  'Dig', 'NBR', 'DriverPower', 'ActiveDriverWGS', 'MutSig', 'ncdDetect')
tissue <- 'Pan_Cancer'
path_save_plot <- '../extdata/output/Figures/ICGC_final/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        tissue, base_method = 'NBR',
                                        path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}

#######################################################################################################################
rm(list = ls())
source('../iDriver_beforeRevision/benchmark/plot_functions.R')
source('../iDriver_beforeRevision/benchmark/functions_benchmark.R')

PATH_newResults_list <- list(c('../extdata/output/observed/pooled_withHyperMuts//betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                               # '../../Dig/output/elemDriver/withHyper_final_pvals/Pan_Cancer.results.tsv',
                               # '../extdata/output/SuperPancan/withHyperMutated/Pan_Cancer/iDriver_SuperPancan.tsv',
                               '../extdata/output/ICGC_somatic_mutData/observed_Pan_Cancer.tsv'
                               ))


path_save_plot <- '../extdata/output/Figures/plots_ICGC_somatic/'

tissues <- c('Pan_Cancer')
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
                           base_method = 'Dig',
                           path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                           selected_methods_tables = NA
    )
    
  }
  
  
}

#######################################################################################################################
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('../iDriver_beforeRevision/benchmark/functions_benchmark.R')
source('../iDriver_beforeRevision/benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output/observed/ablation/BMReffect/GBM/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     # '../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/rmHypers/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/observed_Pan_Cancer.tsv',
                     '../extdata/output/Meta/withHyper/observed_Pan_Cancer.tsv'
                     
                     )

newRES <- c('iDriver',  
            # "DriverPower",
            "ActiveDriverWGS", 'Dig', 'NBR')
tissue <- 'Pan_Cancer'
path_save_plot <- '../extdata/output/Figures/Meta_rmWith/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        tissue, base_method = 'NBR',
                                        path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}

#######################################################################################################################
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('../iDriver_beforeRevision/benchmark/functions_benchmark.R')
source('../iDriver_beforeRevision/benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/observed_Pan_Cancer.tsv',
                     '../extdata/output/Meta/withHyper/observed_Pan_Cancer.tsv',
                     '../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/rmHypers/observed_Pan_Cancer.tsv'
                     
)

newRES <- c('iDriver',  'Dig', 'NBR', 'DriverPower', 'ActiveDriverWGS')
tissue <- 'Pan_Cancer'
path_save_plot <- '../extdata/output/Figures/Meta2/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        tissue, base_method = 'NBR',
                                        path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}

#######################################################################################################################
rm(list = ls())

library(data.table)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(grid)  
source('../iDriver_beforeRevision/benchmark/functions_benchmark.R')
source('../iDriver_beforeRevision/benchmark/plot_functions.R')

PATH_newResults <- c('../extdata/output/observed/pooled_withHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv',
                     '../extdata/output/ICGC_somatic_mutData/observed_Pan_Cancer.tsv'
                     
)

newRES <- c('iDriver',  'Dig')
tissue <- 'Pan_Cancer'
path_save_plot <- '../extdata/output/Figures/plots_ICGC_somatic2/'


for (element in c('CDS', 'NC')) {
  
  PATH_newRes = PATH_newResults
  save_AUPR_singleCohort_woPCAWGmeyhods(n = 600, PATH_newRes, newRES, 
                                        element, path_save_plot, based_on = 'in_CGC_new',
                                        tissue, base_method = 'Dig',
                                        path_ann_PCAWG_ID = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv',
                                        include_legend = T
  )
}

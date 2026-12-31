rm(list = ls())

library(data.table)
library(pROC)
library(PRROC)
library(ggplot2)
library(dplyr)
library(tidyr)


prepare_aupr_ablation <- function(x){
  
  predicted <- lapply(x, function(s){ 1- s$pvals})
  predicted <- predicted[which(unlist(lapply(predicted,
                                             function(s) length(s))) != 0)]
  
  label <- lapply(x, function(s){ s$in_CGC_new})
  label <- label[which(unlist(lapply(label,
                                     function(s) length(s))) != 0)]
  
  list("predicted" = predicted, "label" = label)
}

computeStat_2_ablation <- function(x){
  
  AU_required_list <- prepare_aupr_ablation(x)
  
  
  AUC = AUPR = c()
  PR_curve = list()
  for (i in 1:length(AU_required_list$predicted)) {
    
    tmpAUC <- auc(factor(AU_required_list$label[[i]], levels = c(TRUE, FALSE)), 
                  AU_required_list$predicted[[i]])
    tmpAUPR <- pr.curve(scores.class0 = AU_required_list$predicted[[i]], 
                        weights.class0 = AU_required_list$label[[i]], curve=TRUE)
    
    AUC <- c(AUC, tmpAUC)
    AUPR <- c(AUPR, tmpAUPR$auc.integral)
    PR_curve <- append(PR_curve, list(tmpAUPR$curve))
  }
  
  
  AU <- data.frame(AUC, AUPR)
  AU$method <- names(AU_required_list$label)
  
  list("table" = AU, "curve" = PR_curve)
  
}


create_method_colours_ablation <- function(){
  
  METHODs <- c("iDriver(Dig)", 
               "iDriver (eMET)", "iDriver (Intergenic)", "iDriver (DriverPower)",
               "iDriver (Baseline)",
               "DriverPower (Intergenic)", "DriverPower (DriverPower)"
  )
  
  all_colors <- c("black",
                  "darkred", "#EF7B7B", "#F8D0D0",
                  
                  '#d8b365', 
                  "darkblue", 'steelblue')
  
  METHODs <- factor(METHODs, levels = unique(METHODs))
  method_colors <- all_colors[1:length(METHODs)]
  names(method_colors) <- levels(METHODs)
  
  return(method_colors)
}


BMR_ablation_pRes_like <- function(path_methods, methods,
                                   path_ann = '../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv'){
  x <- lapply(path_methods, fread)
  names(x) <- methods

  if(sum(names(x) %in% c("DriverPower (Intergenic)")) !=0 ) {
    setnames(x[["DriverPower (Intergenic)"]],
             old = c("binID", "p_value", "CADD_p"),
             new = c("PCAWG_ID", "raw_p", "pvals"))
  }

  if(sum(names(x) %in% c("DriverPower (DriverPower)"))!=0 ){
    setnames(x[["DriverPower (DriverPower)"]],
             old = c("binID", "p_value", "CADD_p"),
             new = c("PCAWG_ID", "raw_p", "pvals"))
  }
  # Find PCAWG_IDs present in all data frames
  common_ids <- Reduce(
    intersect,
    lapply(x, function(df) df$PCAWG_ID)
  )

  # Subset all data frames to the common IDs
  x <- lapply(x, function(df) {
    df[PCAWG_ID %in% common_ids]
  })



  x <- lapply(x, function(df) {
    df_cds <- df[grepl('gc19_pc.cds', df$PCAWG_ID),]
    df_cds$qval <- p.adjust(df_cds$pvals, method = 'fdr')

    df_nc <- df[!grepl('gc19_pc.cds', df$PCAWG_ID),]
    df_nc$qval <- p.adjust(df_nc$pvals, method = 'fdr')

    df <- rbind(df_cds, df_nc)

    df
  })


  # lapply(x, function(df){
  #   sum(df$qval <.1)
  # })

  ann <- fread(path_ann)
  ann <- ann[, c('PCAWG_IDs', 'in_CGC_new')]


  x_all <- lapply(x, function(df) {
    df <- left_join(df, ann, by = c("PCAWG_ID" = "PCAWG_IDs"))
    setorder(df, pvals)
    df
  })
  x_all

}

#############################################

AUPR_LinePlot_ablationBMR <- function(x_all, n, elem, include_legend = F, 
                                      selected_methods_plots = NULL,
                                      include_lable = F, font_size = c(26, 26, 26),
                                      by_nTop = 100){
  
  
  x_coding <- lapply(x_all, function(s){
    s[grepl('gc19_pc.cds', s$PCAWG_ID),]
    
  })
  
  x_Noncoding <- lapply(x_all, function(s){
    
    s_Noncode = s[!grepl('gc19_pc.cds', s$PCAWG_ID),]
    
  })
  
  if (is.null(elem)){
    x = x_all
  } else if (elem == 'Coding') {
    x =  x_coding
  } else if (elem == 'Noncoding'){
    x = x_Noncoding
  }  
  
  METHODs <- names(x)
  
  
  AUPR_tab <- prepare_aupr_ablation(x)
  
  
  is_TP <- AUPR_tab$label
  
  
  recall_fraction <- lapply(is_TP, function(s){
    X=c()
    for (i in 1:n) {
      x <- sum(s[1:i])
      X=c(X,x)
    }
    X
  })
  
  x0 <- data.frame(t(do.call(cbind, recall_fraction)))
  colnames(x0) <- paste0("Top ", 1:n)
  x0$method <- names(recall_fraction)
  
  dat.m <- reshape2::melt(x0,id.vars="method",
                          measure.vars=paste0("Top ", 1:n))
  
  
  colnames(dat.m) <- c("method", "top_n", "#True Positives")
  
  p <- ggplot(dat.m, aes(x = top_n, y = `#True Positives`, group = method)) +
    geom_line(aes(color = method), linewidth = 1) +
    scale_color_manual(values = create_method_colours_ablation()) +
    scale_x_discrete(breaks = paste0("Top ", seq(0, n, by = by_nTop))) 
  
  # Remove legend
  if (TRUE) { #(multiPanel == T
    p <- p+ theme_bw() + theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = font_size[1]),  # x-axis text size
      axis.text.y = element_text(size = font_size[2]),                         # y-axis text size
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),                       # y-axis title size
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank())
  } else {
    p <- p+ theme(axis.text.x = element_text(angle = 45, hjust = 1, size = font_size[1]),
                  axis.text.y = element_text(size = font_size[2]),
                  axis.title.x = element_blank(),
                  axis.title.y = element_blank(),
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.border = element_blank(),           # remove box border
                  panel.background = element_blank(),       # ensure no background override
                  axis.line = element_line(colour = "black")
                  
    )          
  }
  if (include_legend) {
    p <- p+ guides(color = guide_legend(title = NULL))  # Show legend without title
  } else {
    p <- p + theme(legend.position = "none" )     
  }
  
  if (include_lable) {
    p <- p + labs(title = paste0( tissue))+
      theme(plot.title = element_text(size = 20))
  }
  
  p
}

save_ablationBMR_plot <- function(path_methods, methods, path_save_plot,
                                  elem, 
                                  n = 300 ){
  x_all = BMR_ablation_pRes_like(path_methods, methods)
  
  if (elem == 'All') {
    elemType = NULL
  } else{
    elemType = elem
  }
  
  p = AUPR_LinePlot_ablationBMR(x_all, elemType, n = 300)
  
  
  dir.create(paste0(path_save_plot, 'ablationBMR_AUPR_linePlots/'),
             showWarnings = F,
             recursive = T)
  
  
  ggsave(paste0(elem,"_" , n, "_nTPs_Plot.png"), device = "png",
         width = 10,
         #height = 9,
         path = paste0(path_save_plot))
}

save_table_nSigHits <- function(path_methods, methods, path_save){
  dir.create(dirname(path_save), recursive = T, showWarnings = F)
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
  
  fwrite(df, file = path_save, row.names = T, sep = '\t')
  
  
}

plot_ablation_BMR <- function(path_df, path_save) {
  
  df <- fread(path_df)
  rownames(df) <- df$V1
  
  methods <- c(
    "iDriver (DriverPower)",
    "iDriver (Intergenic)",
    "iDriver (eMET)",
    "DriverPower (DriverPower)",
    "DriverPower (Intergenic)"
  )
  
  plot_df <- as.data.frame(df) %>%
    mutate(
      Method = gsub("[0-9]+$", "", rownames(df)),
      Method = trimws(Method)
    ) %>%
    filter(Method %in% methods) %>%
    pivot_longer(
      cols = c(nHits, nTPs),
      names_to = "Metric",
      values_to = "Count"
    ) %>%
    mutate(
      Metric = factor(
        Metric,
        levels = c("nHits", "nTPs"),
        labels = c(
          "Number of identified drivers",
          "Number of true positives"
        )
      ),
      Method = factor(Method, levels = methods),
      GenomicElement = factor(
        GenomicElement,
        levels = c("Coding", "Non-coding")
      )
    )
  
  p <- ggplot(
    plot_df,
    aes(x = Method, y = Count, fill = Metric)
  ) +
    geom_col(
      position = position_dodge(width = 0.8),
      width = 0.7
    ) +
    facet_wrap(
      ~GenomicElement,
      scales = "free_y",
      nrow = 1
    ) +
    scale_fill_manual(
      values = c(
        "Number of identified drivers" = "grey70",
        "Number of true positives" = "#317d89"
      )
    ) +
    labs(
      x = NULL,
      y = "Number of elements",
      fill = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x = element_text(
        angle = 65,
        hjust = 1
      ),
      strip.text = element_text(face = "bold"),
      legend.position = "top"
    )
  
  ggsave(
    filename = path_save,
    plot = p,
    width = 8,
    height = 5,
    units = "in",
    dpi = 300
  )
  
  return(p)
}


save_ablation_BMR_legend <- function(path_save) {
  
  library(grid)
  library(gridExtra)
  
  method_colors <- create_method_colours_ablation()
  
  # Create legend
  legend_grobs <- lapply(seq_along(method_colors), function(i) {
    
    arrangeGrob(
      pointsGrob(
        x = 0.1, y = 0.5,
        pch = 16,
        size = unit(4, "mm"),
        gp = gpar(col = method_colors[i])
      ),
      textGrob(
        names(method_colors)[i],
        x = 0, y = 0.5,
        just = "left",
        gp = gpar(fontsize = 12)
      ),
      ncol = 2,
      widths = unit.c(
        unit(0.4, "cm"),
        grobWidth(textGrob(names(method_colors)[i])) + unit(0.2, "cm")
      )
    )
  })
  
  legend <- arrangeGrob(
    grobs = legend_grobs,
    nrow = 3,
    padding = unit(0.3, "cm")
  )
  
  # Save legend
  png(
    filename = path_save,
    width = 2100,
    height = 400,
    res = 300
  )
  
  grid.newpage()
  grid.draw(legend)
  dev.off()
  
  invisible(legend)
}

###################################### save nSigHits pancancer #######################################

path_methods <- c('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  '../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  '../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/Dig/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/baseLine_localRates/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')

methods <- c("DriverPower (DriverPower)", "DriverPower (Intergenic)",
             "iDriver (eMET)", "iDriver(Dig)", 
             "iDriver (DriverPower)", "iDriver (Intergenic)",
             "iDriver (Baseline)")

save_table_nSigHits(path_methods, methods,
                    path_save = '../extdata/output/Figures/Supplementary/Ablation_BMR_final/table_nSighits.tsv')


########################### save barplot nsighits ######################################

path_df <- '../extdata/output/Figures/Supplementary/Ablation_BMR_final/table_nSighits.tsv'
path_save <- '../extdata/output/Figures/Supplementary/Ablation_BMR_final/ablationBMR_nHits.png'

plot_ablation_BMR(path_df, path_save)

########################### save AUPR BMR effect ######################################
path_save_plot <- '../extdata/output/Figures/Supplementary/Ablation_BMR_final/withoutBaselineAUPR/'

path_methods <- c('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  '../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  '../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/Dig/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')

methods <- c("DriverPower (DriverPower)", "DriverPower (Intergenic)",
             "iDriver (eMET)", "iDriver(Dig)", 
             "iDriver (DriverPower)", "iDriver (Intergenic)")


for (elem in c('Coding', 'All', 'Noncoding')) {
  save_ablationBMR_plot(path_methods, methods, path_save_plot,
                        elem, n = 300 )
}


save_ablation_BMR_legend(
  path_save = "../extdata/output/Figures/Supplementary/Ablation_BMR_final/BMRmethod_legend.png"
)
########################### Finished ######################################

################################ Fig.6 (panel-d)#############################################
rm(list = ls())
library(pROC)
library(PRROC)
library(data.table)
library(dplyr)
source('benchmark/functions_benchmark.R')

based_on <- 'in_CGC_new'
path_ann_PCAWG_ID <- ('../extdata/procInput0/ann_PCAWG_ID_complement_2025_cancerTypes.csv')

path_save <- '../extdata/output/Benchmark/iDriver_variations/BMR_effect_allCohorts/'
sig_definition_method <- 'fdr'
sig_definition_threshold <- .1
baseMethod <- 'iDriver'
elements <- c('NC', 'CDS')

create_pRes_MyRes <- function(PATH_newResults, newRES){
  
  res <- lapply(PATH_newResults, fread)
  names(res) <- newRES
  class(res) = "pRes"
  
  res <- lapply(res, function(s){
    s <- data.frame(s)
    s <- s[,which(colnames(s) %in% c("PCAWG_ID", "pvals", "binID", "CADD_p"))]
    colnames(s) = c("PCAWG_IDs",  "p_value")
    s
  })
  
  
  res
}



cohorts <- c( 
  "Pancan-no-skin-melanoma-lymph" #,"Biliary-AdenoCA", 
  #  "Bladder-TCC",  "Bone-Osteosarc",
  # "Breast-AdenoCa", 
  # "Cervix-SCC" , "Thy-AdenoCA","Myeloid-MPN",
  # "CNS-GBM",  "CNS-Medullo", #"CNS-Oligo" ,
  # "CNS-PiloAstro" , "ColoRect-AdenoCA" ,
  # "Eso-AdenoCa",  "Head-SCC",
  # "Kidney-RCC", "Kidney-ChRCC",  "Liver-HCC",  "Lung-AdenoCA",
  # "Lung-SCC",  "Lymph-BNHL",  "Lymph-CLL",
  # "Ovary-AdenoCA",
  # # "Pan_Cancer" ,
  # "Panc-AdenoCA",  "Panc-Endocrine",
  # "Prost-AdenoCA", "Stomach-AdenoCA",
  # "Skin-Melanoma",  "Uterus-AdenoCA"
  
)

# ---- paths to new results (same for all cohorts except cohort name) ----


# ---- paths to new results ----
get_paths <- function(cohort) {
  
  paths <- c(
    paste0('../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/FI_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/Burden_free/rmHyperMuts/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/Rho0/rmHyperMuts/pooled_betaRho0_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
    paste0('../extdata/output/observed/population_level/rmHyperMuts/pooled_betaRhoPancan_lengthCat_quartilesElemType/observed_', cohort, '.tsv'),
           '../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
           '../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv'
    
  )
  
  methods <- c('iDriver (Intergenic-BMR)', 'iDriver (DriverPower-BMR)', 
    
    'Only recurrence', 'Only FI',
    'iDriver', 'Uncorrelated scores', 'Population-level',
    'DriverPower (DriverPower-BMR)', 'DriverPower (Intergenic-BMR)'
  )
  
  # Add Dig only for cohorts where the file exists
  if (!cohort %in% c("Myeloid-MPN", "Cervix-SCC", "Thy-AdenoCA")) {
    
    dig_path <- paste0(
      '../extdata/output/observed/ablation/BMReffect/Dig/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_',
      cohort, '.tsv'
    )
    
    paths <- c(dig_path, paths)
    methods <- c('iDriver(Dig-BMR)', methods)
  }
  
  list(paths = paths, methods = methods)
}




# ---- loop over cohorts and elements ----
for (cohort in cohorts) {
  
  message("Processing cohort: ", cohort)
  
  tissue <- cohort
  
  result_info <- get_paths(cohort)
  
  for (element in elements) {
    
    save_Measures2(
      path_save,
      result_info$methods,
      result_info$paths,
      sig_definition_method,
      base_method = baseMethod,
      sig_definition_threshold,
      path_ann_PCAWG_ID,
      cohort,
      based_on,
      element,
      selected_methods = NA,
      compareRank_new = list(TRUE, 'iDriver')
    )
  }
}


#####################################
rm(list=ls())
library(data.table)

create_method_colours_ablation <- function(){
  
  METHODs <- c("iDriver(Dig-BMR)", "iDriver",
               "iDriver (eMET-BMR)", "iDriver (Intergenic-BMR)",
               "iDriver (DriverPower-BMR)",
               #"iDriver (Baseline)",
               "DriverPower (Intergenic-BMR)", "DriverPower (DriverPower-BMR)",
               "Only recurrence", "Population-level"
  )
  
  all_colors <- c("black", "darkred",
                  "darkred", "#EF7B7B", 
                  "#F8D0D0",
                  "darkblue" , 'steelblue',
                  'grey', '#d8b365'
                    )
  
  METHODs <- factor(METHODs, levels = unique(METHODs))
  method_colors <- all_colors[1:length(METHODs)]
  names(method_colors) <- levels(METHODs)
  
  return(method_colors)
}



df <- data.frame(fread('../extdata/output/Benchmark/iDriver_variations/BMR_effect_allCohorts/tables/Pancan-no-skin-melanoma-lymph_table_GoldStd_basedon_in_CGC_new_CDS_fdr.csv'))

df_nc <- data.frame(fread('../extdata/output/Benchmark/iDriver_variations/BMR_effect_allCohorts/tables/Pancan-no-skin-melanoma-lymph_table_GoldStd_basedon_in_CGC_new_NC_fdr.csv'))
df_nc<- df_nc[!df_nc$method %in% c('Uncorrelated scores', 'Only FI'),]
idx <- which(colnames(df_nc) %in% c('method', 'AUPR'))
df_nc <- df_nc[,idx]

df <- df[!df$method %in% c('Uncorrelated scores', 'Only FI'),]
idx <- which(colnames(df) %in% c('method', 'AUPR'))
df <- df[,idx]



library(ggplot2)
library(dplyr)

# Define method colors
method_colors <- create_method_colours_ablation()

# Map Dig to iDriver(Dig-BMR) color
df_plot_nc <- df_nc %>%
  mutate(method = recode(method,
                         "Dig" = "iDriver(Dig-BMR)"))

# # Create barplot
 p_nc <- ggplot(df_plot_nc , aes(x = method, y = AUPR, fill = method)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = method_colors) +
   scale_x_discrete(limits = df_plot_nc$method) +
   labs(x = NULL, y = "AUPR") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                               size = 13, color = "black"),
    axis.text.y = element_text(size = 13, color = "black"),
    axis.title.y = element_text(size = 14),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  ) 
p_nc

ggsave("../extdata/output/Figures/MainFigures/bmreffect_AUPR_barplotNC_Vert.png", plot = p_nc,
       width = 8, height = 5, units = "in",
       dpi = 600)

df_plot <- df %>%
  mutate(method = reorder(method, AUPR))

p <- ggplot(df_plot, aes(x = method, y = AUPR, fill = method)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = method_colors) +
  labs(x = NULL, y = "AUPR") +
  coord_flip() +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 13, color = "black"),
    axis.title.x = element_text(size = 13)
  )

p

ggsave("../extdata/output/Figures/MainFigures/bmreffect_AUPR_barplotCDS_horiz.png", plot = p,
       width = 5, height = 8, units = "in",
       dpi = 600)


####################################################################

rm(list = ls())

library(data.table)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(grid)


cancer_sp_hits_plot <- function(cohort, raw_df) {
  
  element_types <- c(
    "gc19_pc.cds", "gc19_pc.3utr", "gc19_pc.5utr",
    "gc19_pc.promCore", "enhancers", "gc19_pc.ss"
  )
  
  # Mapping for nicer labels
  element_labels <- c(
    "gc19_pc.cds" = "CDS",
    "gc19_pc.3utr" = "3'UTR",
    "gc19_pc.5utr" = "5'UTR",
    "gc19_pc.promCore" = "promoter",
    "enhancers" = "enhancer",
    "gc19_pc.ss" = "splice-site"
  )
  
  raw_df <- data.frame(raw_df)
  # Subset cohort
  cancer_sp_df <- raw_df[which(raw_df$cohort == cohort), ]
  
  # Prepare data
  cancer_sp_df <- cancer_sp_df %>%
    mutate(
      is_novel = !(in_CGC_new | in_oncoKB | in_pcawg)
    ) %>%
    filter(type_of_element %in% element_types)
  
  # List of genes in order: novel first
  gene_order <- cancer_sp_df %>%
    select(geneSymbol, is_novel) %>%
    distinct() %>%
    arrange(desc(is_novel)) %>%
    pull(geneSymbol)
  
  # Prepare main matrix
  mat <- matrix(1, nrow = length(gene_order), ncol = 1)
  rownames(mat) <- gene_order
  colnames(mat) <- "Gene"
  
  # Function for font color rules
  get_gene_color <- function(gene, df) {
    
    gene_rows <- df[df$geneSymbol == gene, ]
    
    in_CGC_new <- any(gene_rows$in_CGC_new, na.rm = TRUE)
    in_onco <- any(gene_rows$in_oncoKB, na.rm = TRUE)
    in_pcawg <- any(gene_rows$in_pcawg, na.rm = TRUE)
    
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
  
  
  # --------------------------------------------------
  # Main gene heatmap
  # --------------------------------------------------
  
  ht <- Heatmap(
    mat,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    show_row_dend = FALSE,
    show_row_names = FALSE,
    
    cell_fun = function(j, i, x, y, width, height, fill) {
      
      gene <- rownames(mat)[i]
      
      gene_rows <- cancer_sp_df[
        cancer_sp_df$geneSymbol == gene, ]
      
      types <- unique(gene_rows$type_of_element)
      type_labels <- element_labels[types]
      
      # Fill background: pink for novel, grey otherwise
      fill_color <- if (any(gene_rows$is_novel)) {
        "pink"
      } else {
        "grey90"
      }
      
      grid.rect(
        x, y, width, height,
        gp = gpar(fill = fill_color, col = "black", lwd = 1)
      )
      
      # Gene name with element types
      label_text <- paste0(
        gene, " (",
        paste(type_labels, collapse = ", "),
        ")"
      )
      
      font_col <- get_gene_color(gene, cancer_sp_df)
      
      grid.text(
        label_text, x, y,
        gp = gpar(
          fontsize = 17,
          col = font_col,
          fontface = "italic"
        )
      )
    },
    
    column_title = cohort,
    column_title_gp = gpar(fontsize = 26, fontface = "bold"),
    
    width = unit(8, "cm"),
    height = unit(length(gene_order) * 11, "mm")
  )
  
  
  # --------------------------------------------------
  # Prepare gene annotations
  # --------------------------------------------------
  
  main_mat <- mat
  main_genes <- rownames(main_mat)
  
  gene_info <- cancer_sp_df %>%
    group_by(geneSymbol) %>%
    summarise(
      in_cgc_new_any = any(in_CGC_new, na.rm = TRUE),
      
      same_cohort = any(
        in_CGC_new & grepl(cohort, tissue_CGC_pcawg),
        na.rm = TRUE
      ),
      
      DS_Triplo = any(DS_Triplo, na.rm = TRUE),
      DS_haplo = any(DS_haplo, na.rm = TRUE),
      
      .groups = "drop"
    )
  
  # Reindex to match main heatmap row order
  gene_info_matched <- gene_info %>%
    filter(geneSymbol %in% main_genes) %>%
    arrange(match(geneSymbol, main_genes))
  
  # Dummy matrix
  dummy_mat <- matrix(1, nrow = length(main_genes), ncol = 1)
  
  rownames(dummy_mat) <- main_genes
  colnames(dummy_mat) <- "Annotation"
  
  
  # --------------------------------------------------
  # CGC annotation circles
  # --------------------------------------------------
  
  circle_type <- ifelse(
    gene_info_matched$in_cgc_new_any,
    ifelse(gene_info_matched$same_cohort, "filled", "open"),
    "none"
  )
  
  names(circle_type) <- main_genes
  
  ht_circles <- Heatmap(
    dummy_mat,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    width = unit(0.6, "cm"),
    col = NULL,
    
    cell_fun = function(j, i, x, y, width, height, fill) {
      
      grid.rect(
        x, y, width, height,
        gp = gpar(fill = "white", col = NA)
      )
      
      gene <- rownames(dummy_mat)[i]
      type <- circle_type[gene]
      
      if (type == "filled") {
        
        grid.points(
          x, y,
          pch = 21,
          size = unit(6, "mm"),
          gp = gpar(fill = "black", col = "black")
        )
        
      } else if (type == "open") {
        
        grid.points(
          x, y,
          pch = 21,
          size = unit(6, "mm"),
          gp = gpar(fill = "white", col = "black", lwd = 1.5)
        )
      }
    }
  )
  
  
  # --------------------------------------------------
  # DS_Triplo annotation: blue triangle (pch = 25)
  # --------------------------------------------------
  
  ht_triplo <- Heatmap(
    dummy_mat,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    width = unit(0.6, "cm"),
    col = NULL,
    
    cell_fun = function(j, i, x, y, width, height, fill) {
      
      grid.rect(
        x, y, width, height,
        gp = gpar(fill = "white", col = NA)
      )
      
      if (gene_info_matched$DS_Triplo[i]) {
        
        grid.points(
          x, y,
          pch = 25,
          size = unit(5, "mm"),
          gp = gpar(fill = "blue", col = "blue")
        )
      }
    }
  )
  
  
  # --------------------------------------------------
  # DS_haplo annotation: red triangle (pch = 24)
  # --------------------------------------------------
  
  ht_haplo <- Heatmap(
    dummy_mat,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    width = unit(0.6, "cm"),
    col = NULL,
    
    cell_fun = function(j, i, x, y, width, height, fill) {
      
      grid.rect(
        x, y, width, height,
        gp = gpar(fill = "white", col = NA)
      )
      
      if (gene_info_matched$DS_haplo[i]) {
        
        grid.points(
          x, y,
          pch = 24,
          size = unit(5, "mm"),
          gp = gpar(fill = "red", col = "red")
        )
      }
    }
  )
  
  
  # --------------------------------------------------
  # Save plot
  # --------------------------------------------------
  
  path_save <- "../extdata/output/Figures/sigHits_cancerTypes/"
  
  dir.create(
    path_save,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  height_plot <- ifelse(
    cohort %in% c("Eso-AdenoCa", "Skin-Melanoma", "Liver-HCC"),
    18000,
    12000
  )
  
  png(
    paste0(path_save, cohort, "_sigHitsPlot.png"),
    width = 3300,
    height = height_plot,
    res = 900
  )
  
  # Order: Triplo | Haplo | Main gene heatmap | CGC
  draw(
    ht_triplo + ht_haplo + ht + ht_circles,
    show_heatmap_legend = FALSE,
    merge_legends = FALSE
  )
  
  dev.off()
  
}




# Load data
df <- fread('../extdata/output/Benchmark/pooled_catQuartiles_rmHyperMuts/SigHits/allSigHits.tsv')
x <- data.frame(df[(!df$cohort %in% c("Pancan-no-skin-melanoma-lymph", "Pan_Cancer")),])

setDT(x)


ds <- fread('../extdata/rawInput/DosageSensitive/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz')
ds$DS_haplo <- ds$pHaplo >= 0.86
ds$DS_Triplo <- ds$pTriplo >= 0.94
setDT(ds)

# Preserve original row IDs
x[, row_id := .I]

# Split multiple gene symbols into separate rows
x_long <- x[, .(
  geneSymbol = if (is.na(geneSymbol)) NA_character_ else
    trimws(unlist(strsplit(geneSymbol, ",", fixed = TRUE)))
), by = setdiff(names(x), "geneSymbol")]

# Left join with dosage sensitivity data
raw_df <- merge(
  x_long,
  ds,
  by.x = "geneSymbol",
  by.y = "#gene",
  all.x = TRUE,
  sort = FALSE
)





# Set cancer type
cohort <- "Liver-HCC"


cohorts <- unique(raw_df$cohort)

cohorts <- c("Lymph-CLL", "Myeloid-MPN" , "Ovary-AdenoCA", "Panc-AdenoCA",
             "Panc-Endocrine", "Prost-AdenoCA", "Skin-Melanoma", "Stomach-AdenoCA",
             "Thy-AdenoCA", "Uterus-AdenoCA","Kidney-ChRCC"    )
cohorts <- c('Myeloid-MPN', 'Ovary-AdenoCA', 'Panc-Endocrine')

for (cohort in cohorts) {
  cancer_sp_hits_plot(cohort, raw_df)
}
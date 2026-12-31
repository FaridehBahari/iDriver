rm(list = ls())

library(data.table)

# Read and combine all simulated data
path <- "../extdata/output_release2.0/simulated/rmHyperMuts_betaRhoPancan_lengthCat_quartilesElemType/"

x <- list.files(path, full.names = TRUE)
df <- rbindlist(lapply(x, fread), fill = TRUE)

elements <- c(
  "gc19_pc.cds",
  "enhancers",
  "gc19_pc.3utr",
  "gc19_pc.5utr",
  "gc19_pc.promCore"
)

# Directory to save plots
path_save <- '../extdata/output/Figures/Supplementary/'
out_dir <- file.path(path_save, "QQplots_per_element")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Save each element's QQ plot separately
for (elem in elements) {
  
  # Filter by element type
  df_elem <- df[grepl(elem, PCAWG_ID, fixed = TRUE)]
  
  # Remove invalid p-values
  p <- df_elem$pvals
  p <- p[!is.na(p) & is.finite(p) & p >= 0 & p <= 1]
  
  # inflation
  thresholds <- c(0.001, 0.01, 0.05, 0.1, 0.5)
  
  inf_df = data.table(
    threshold = thresholds,
    observed_fraction = sapply(thresholds, function(t) mean(p <= t)),
    expected_fraction = thresholds
  )[, inflation_ratio := observed_fraction / expected_fraction][]
  
  fwrite(inf_df, file = file.path(out_dir, paste0("Inflation_", elem, ".tsv")), sep = '\t')
  
  # Skip if no valid p-values
  if (length(p) == 0) {
    warning("No valid p-values for: ", elem)
    next
  }
  
  # Sort observed p-values
  p_obs <- sort(p)
  n <- length(p_obs)
  
  # Expected p-values under the null
  p_exp <- (seq_len(n) - 0.5) / n
  
  # Transform to -log10 scale
  obs <- -log10(pmax(p_obs, .Machine$double.xmin))
  exp <- -log10(p_exp)
  
  # Clean filename
  filename <- gsub("[^[:alnum:]_.-]", "_", elem)
  
  # Save as PNG
  png(
    filename = file.path(out_dir, paste0("QQplot_", filename, ".png")),
    width = 1800,
    height = 1600,
    res = 300
  )
  
  plot(
    exp, obs,
    pch = 16,
    cex = 0.6,
    xlab = expression(Expected ~ -log[10](p)),
    ylab = expression(Observed ~ -log[10](p)),
    main = paste("QQ plot:", elem)
  )
  
  abline(0, 1, col = "grey", lwd = 2, lty = 2)
  
  dev.off()
}
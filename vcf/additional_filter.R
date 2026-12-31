library(data.table)

#--------------------------------------------------
# 1. Read file
#--------------------------------------------------

file <- "chr15_PIAS1_allDonors_QC.tsv"

dat <- fread(
  file,
  sep = "\t",
  colClasses = "character",
  na.strings = c("", "NA", "."),
  quote = ""
)

dat <- dat[dat$FILTER == 'PASS',]
#--------------------------------------------------
# 2. Parse comma-separated fields
#--------------------------------------------------

parse_counts <- function(x) {
  t(vapply(
    as.character(x),
    function(z) {
      if (is.na(z) || z == "") return(rep(NA_real_, 4))
      as.numeric(strsplit(z, ",", fixed = TRUE)[[1]])
    },
    numeric(4)
  ))
}

# Two-value fields: ref, alt
parse_two <- function(x) {
  t(vapply(
    as.character(x),
    function(z) {
      if (is.na(z) || z == "") return(rep(NA_real_, 2))
      as.numeric(strsplit(z, ",", fixed = TRUE)[[1]])
    },
    numeric(2)
  ))
}

# Four-value fields: ref-forward, ref-reverse,
#                    alt-forward, alt-reverse

SB <- parse_counts(dat$tumor_SB)
F1R2 <- parse_two(dat$tumor_F1R2)
F2R1 <- parse_two(dat$tumor_F2R1)

normal_SB <- parse_counts(dat$normal_SB)
normal_F1R2 <- parse_two(dat$normal_F1R2)
normal_F2R1 <- parse_two(dat$normal_F2R1)

#--------------------------------------------------
# 3. Extract allele-specific counts
#--------------------------------------------------

# Tumor strand counts
dat$tumor_ref_F <- SB[, 1]
dat$tumor_ref_R <- SB[, 2]
dat$tumor_alt_F <- SB[, 3]
dat$tumor_alt_R <- SB[, 4]

# Tumor read orientation counts
dat$tumor_alt_F1R2 <- F1R2[, 2]
dat$tumor_alt_F2R1 <- F2R1[, 2]

# Normal strand counts
dat$normal_alt_F <- normal_SB[, 3]
dat$normal_alt_R <- normal_SB[, 4]

# Normal read orientation counts
dat$normal_alt_F1R2 <- normal_F1R2[, 2]
dat$normal_alt_F2R1 <- normal_F2R1[, 2]

#--------------------------------------------------
# 4. Calculate quality metrics
#--------------------------------------------------

dat[, `:=`(
  tumor_alt_forward_fraction =
    tumor_alt_F / (tumor_alt_F + tumor_alt_R),
  
  tumor_F1R2_fraction =
    tumor_alt_F1R2 / (tumor_alt_F1R2 + tumor_alt_F2R1),
  
  normal_alt_reads =
    normal_AD %>% as.character()
)]

# Extract alternate allele depth from AD
dat[, tumor_alt_reads := vapply(
  strsplit(as.character(tumor_AD), ",", fixed = TRUE),
  function(x) as.numeric(x[2]), numeric(1)
)]

dat[, normal_alt_reads := vapply(
  strsplit(as.character(normal_AD), ",", fixed = TRUE),
  function(x) as.numeric(x[2]), numeric(1)
)]

# Mapping quality: second value is alternate allele
dat[, tumor_alt_MMQ := vapply(
  strsplit(as.character(MMQ), ",", fixed = TRUE),
  function(x) as.numeric(x[2]), numeric(1)
)]

#--------------------------------------------------
# 5. Calculate strand-bias Fisher test
#--------------------------------------------------

dat[, strand_bias_p := mapply(
  function(rf, rr, af, ar) {
    if (anyNA(c(rf, rr, af, ar))) return(NA_real_)
    
    fisher.test(
      matrix(c(rf, rr, af, ar), nrow = 2, byrow = TRUE)
    )$p.value
  },
  tumor_ref_F, tumor_ref_R,
  tumor_alt_F, tumor_alt_R
)]


########################
# Recalculate SB metrics from the original SB matrix

dat$tumor_ref_F <- SB[, 1]
dat$tumor_ref_R <- SB[, 2]
dat$tumor_alt_F <- SB[, 3]
dat$tumor_alt_R <- SB[, 4]

# Alternate read counts
dat$tumor_alt_reads_SB <- dat$tumor_alt_F + dat$tumor_alt_R

# Fraction of alternate reads on forward strand
dat$alt_forward_fraction <- with(
  dat,
  tumor_alt_F / tumor_alt_reads_SB
)

# Fisher's exact test for strand bias
dat$SB_pvalue <- mapply(
  function(rf, rr, af, ar) {
    
    if (anyNA(c(rf, rr, af, ar)))
      return(NA_real_)
    
    if ((af + ar) == 0)
      return(NA_real_)
    
    fisher.test(
      matrix(c(rf, rr, af, ar), nrow = 2, byrow = TRUE)
    )$p.value
  },
  dat$tumor_ref_F,
  dat$tumor_ref_R,
  dat$tumor_alt_F,
  dat$tumor_alt_R
)

# Multiple-testing correction
dat$SB_FDR <- p.adjust(dat$SB_pvalue, method = "BH")


dat$pass_SB <- with(
  dat,
  tumor_alt_reads_SB >= 3 &
    alt_forward_fraction >= 0.10 &
    alt_forward_fraction <= 0.90 &
    SB_FDR >= 0.05
)


cat("Total variants:", nrow(dat), "\n")

cat("Variants with sufficient alternate reads:",
    sum(dat$tumor_alt_reads_SB >= 3, na.rm = TRUE), "\n")

cat("Variants passing SB filter:",
    sum(dat$pass_SB, na.rm = TRUE), "\n")

cat("Variants removed:",
    sum(!dat$pass_SB, na.rm = TRUE), "\n")




#--------------------------------------------------
# 6. Define filtering criteria
#--------------------------------------------------

dat[, pass_filter := (
  FILTER == "PASS" &
    tumor_DP >= 20 &
    tumor_alt_reads >= 3 &
    tumor_AF >= 0.05 &
    normal_alt_reads <= 1 &
    # normal_AF <= 0.05 &
    tumor_alt_F >= 1 &
    tumor_alt_R >= 1 &
    tumor_alt_F1R2 >= 1 &
    tumor_alt_F2R1 >= 1 &
    tumor_alt_forward_fraction >= 0.10 &
    tumor_alt_forward_fraction <= 0.90 &
    tumor_F1R2_fraction >= 0.10 &
    tumor_F1R2_fraction <= 0.90 &
    tumor_alt_MMQ >= 30
)]

# Retain filtered variants
dat_filtered <- dat[pass_filter == TRUE]


# Apply the strand-bias criteria
dat_SB_filtered <- dat_filtered[
  !is.na(SB_FDR) &
    !is.na(alt_forward_fraction) &
    tumor_alt_reads_SB >= 3 &
    alt_forward_fraction >= 0.10 &
    alt_forward_fraction <= 0.90 &
    SB_FDR >= 0.05
  ]
#--------------------------------------------------
# 7. Summarize results
#--------------------------------------------------

cat("Original records:", nrow(dat), "\n")
cat("GATK PASS records:", sum(dat$FILTER == "PASS", na.rm = TRUE), "\n")
cat("Records after additional filtering:", nrow(dat_filtered), "\n")

cat("Unique donors before filtering:",
    uniqueN(dat$donor_id), "\n")

cat("Unique donors after filtering:",
    uniqueN(dat_filtered$donor_id), "\n")


cat("Before SB filtering:\n")
cat("Variants:", uniqueN(dat_filtered[, paste(CHROM, POS, REF, ALT)]), "\n")
cat("Donors:", uniqueN(dat_filtered$donor_id), "\n")

cat("\nAfter SB filtering:\n")
cat("Variants:", uniqueN(dat_SB_filtered[, paste(CHROM, POS, REF, ALT)]), "\n")
cat("Donors:", uniqueN(dat_SB_filtered$donor_id), "\n")


# Number of donors carrying each variant
variant_counts <- dat_filtered[, .(
  n_donors = uniqueN(donor_id)
), by = .(CHROM, POS, REF, ALT)]



variant_counts <- variant_counts[order(-n_donors)]
variant_counts

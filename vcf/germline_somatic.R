
# prepare_veps.R in iDriver windows

library(data.table)
library(dplyr)

hg38 <- do.call(rbind, lapply(list.files('../..//../../Projects/bahari_work/ICGC_ARGO/QC_1kFiltered/', full.names = T), fread))
don_samp <- fread('../extdata/procInput/donor_cohort_ICGCargo.tsv')

hg38 <- hg38[hg38$sample_id %in% don_samp$`sample_id(s)`,]

hg38_cols=hg38[,c('variant_id', 'donor_id', 'CHROM_hg19', 'POS_hg19', 'normal_AF')]


mutData <- fread('../extdata/procInput/iDriverInputs_ICGC_wonormAF/mutData.tsv')
bed <- fread('../extdata/rawInput/PCAWG_test_genomic_elements.bed12.gz')
bed <- bed[,c('V1', 'V4')]

mutData <- left_join(mutData, bed, by = c('PCAWG_ID' = 'V4'))

mutData <- mutData[mutData$GenomicElement %in% c("gc19_pc.3utr","gc19_pc.cds", 
                               "gc19_pc.promCore", "enhancers",
                               "gc19_pc.5utr")]

idx <- which(duplicated(mutData$var_ID))

# # Identify duplicated var_IDs and check their PCAWG_ID mappings
# dup_check <- mutData[
#   , .(
#     n_rows = .N,
#     n_unique_PCAWG_ID = uniqueN(PCAWG_ID),
#     PCAWG_IDs = paste(unique(PCAWG_ID), collapse = "; ")
#   ),
#   by = var_ID
#   ][n_rows > 1]
# 
# # Check whether all duplicated var_IDs map to different PCAWG_IDs
# dup_check[, different_PCAWG_IDs := n_unique_PCAWG_ID == n_rows]
# 
# # Summary
# table(dup_check$different_PCAWG_IDs)


vep5 <- read.delim(
  "../..//../../Projects/bahari_work/ICGC_ARGO/unique_variants.tsv",
  comment.char = "#",
  header = F,
  sep = "\t",
  stringsAsFactors = FALSE
)

vep2_4 <- read.delim(
  "../..//../../Projects/bahari_work/ICGC_ARGO/unique_variants_to4.tsv",
  comment.char = "#",
  header = F,
  sep = "\t",
  stringsAsFactors = FALSE
)

vep <- rbind(vep5, vep2_4)

vep1 <- read.delim(
  "../..//../../Projects/bahari_work/ICGC_ARGO/unique_variants_1occure.tsv",
  comment.char = "#",
  header = F,
  sep = "\t",
  stringsAsFactors = FALSE
)

vep <- rbind(vep, vep1)
vep <- vep[vep$V1 %in% hg38$variant_id,]

vep = left_join(vep, hg38_cols, by = c('V1'='variant_id'))



result <- merge(
  mutData,
  vep,
  by.x = c("donor_id", "position", "V1"),
  by.y = c("donor_id", "POS_hg19", "CHROM_hg19"),
  all.x = TRUE
)


# Extract middle nucleotide from Alt
result[, middle_Alt := substr(Alt, 2, 2)]

# Extract chromosome and position from V2
result[, `:=`(
  V2_CHROM = sub(":.*$", "", V2),
  V2_POS = suppressWarnings(
    as.integer(sub("^.*:", "", V2))
  )
)]


# Prepare hg38 matching table
hg38_match <- hg38[, .(
  donor_id,
  POS_hg19,
  ALT,
  CHROM,
  POS
)]

# Add row identifier
result[, row_id := .I]

# Find exact matches using all five conditions
matched <- merge(
  result[, .(
    row_id,
    donor_id,
    position,
    middle_Alt,
    V1,
    V2_CHROM,
    V2_POS
  )],
  hg38_match,
  by.x = c(
    "donor_id", "position", "middle_Alt",
    "V1", "V2_POS"
  ),
  by.y = c(
    "donor_id", "POS_hg19", "ALT",
    "CHROM", "POS"
  ),
  all = FALSE
)

# Identify matching rows
matched_ids <- unique(matched$row_id)

# Count rows and distinct PCAWG_IDs per var_ID
result[, `:=`(
  n_rows = .N,
  n_pca = uniqueN(PCAWG_ID)
), by = var_ID]

# Retain unique IDs, different PCAWG_ID mappings,
# and rows satisfying all five matching conditions
result <- result[
  n_rows == 1 |
    n_pca > 1 |
    row_id %in% matched_ids
  ]

# Remove temporary columns
result[, c(
  "middle_Alt", "V2_CHROM", "V2_POS",
  "row_id", "n_rows", "n_pca"
) := NULL]




















# Extract chromosome from V2 and compare with V1
result[, chr_match := sub("^chr", "", V1) ==
         sub(":.*$", "", V2)]

# Keep rows where chromosomes match
result <- result[chr_match == TRUE]

# Remove temporary column
result[, chr_match := NULL]


# Identify duplicated var_IDs and check their PCAWG_ID mappings
dup_check <- result[
  , .(
    n_rows = .N,
    n_unique_PCAWG_ID = uniqueN(PCAWG_ID),
    PCAWG_IDs = paste(unique(PCAWG_ID), collapse = "; ")
  ),
  by = var_ID
  ][n_rows > 1]

# Check whether all duplicated var_IDs map to different PCAWG_IDs
dup_check[, different_PCAWG_IDs := n_unique_PCAWG_ID == n_rows]

# Summary
table(dup_check$different_PCAWG_IDs)

dups <- dup_check[different_PCAWG_IDs == FALSE]

result[result$var_ID == 'M_76288291',]

library(data.table)


####################################
library(data.table)

setDT(result)
setDT(hg38)

# 1. Extract chromosome and position from V2
result[, `:=`(
  V2_CHROM = paste0("chr", sub(":.*$", "", V2)),
  V2_POS = suppressWarnings(
    as.integer(sub("^.*:", "", V2))
  )
)]

# 2. Add unique row identifier
result[, row_id := .I]

# 3. Match against hg38 using all five criteria
matched <- merge(
  result[, .(
    row_id,
    donor_id,
    V1.y,
    V2_CHROM,
    V2_POS,
    V3
  )],
  hg38[, .(
    variant_id,
    donor_id,
    CHROM,
    POS,
    ALT
  )],
  by.x = c(
    "donor_id",
    "V1.y",
    "V2_CHROM",
    "V2_POS",
    "V3"
  ),
  by.y = c(
    "donor_id",
    "variant_id",
    "CHROM",
    "POS",
    "ALT"
  ),
  all = FALSE
)

# 4. Identify rows with exact hg38 matches
matched_ids <- unique(matched$row_id)

# 5. Count rows and distinct PCAWG_IDs within each var_ID
result[, `:=`(
  n_rows = .N,
  n_pca = uniqueN(PCAWG_ID)
), by = var_ID]

# 6. Retain rows:
# - Unique var_IDs
# - Duplicated var_IDs with multiple PCAWG_IDs:
#   check hg38 match separately within each PCAWG_ID
# - Duplicated var_IDs with a single PCAWG_ID:
#   retain exact hg38 matches only

result <- result[
  n_rows == 1 |
    row_id %in% matched_ids
  ]

# 7. Remove temporary columns
result[, c(
  "V2_CHROM",
  "V2_POS",
  "row_id",
  "n_rows",
  "n_pca"
) := NULL]
#####################################
result0=result[!result$var_ID %in% c('M_76288291', 'M_76288292'),]
d1= result[result$var_ID %in% c('M_76288291', 'M_76288292'),]
d1=d1[d1$V2 == '17:21405241',]
d1 <- d1[!duplicated(d1),]
d1=d1[1:2,]
result0 <- rbind(result0, d1)

resultOrig=result
result <- result0


missed <- mutData[!mutData$var_ID %in% result$var_ID,]
missed$var_ID[1]


result_final <- rbindlist(list(result, missed), fill = TRUE)


result_final <- result_final[!duplicated(result_final),]


fwrite(result_final, file = '../extdata/procInput/iDriverInputs_ICGC_wonormAF/ann_mutData.tsv')

#########################################################################################################

rm(list = ls())
library(data.table)

library(dplyr)

x <- fread('../extdata/procInput/iDriverInputs_ICGC_wonormAF/ann_mutData.tsv')

# x <- x[!is.na(x$V1.y),]

x <- x[x$GenomicElement %in% c("gc19_pc.3utr","gc19_pc.cds",  "gc19_pc.promCore", "enhancers", "gc19_pc.5utr")]

annotate_variant_type <- function(data, threshold = 0.001) {
  
  freq_cols <- paste0("V", 5:15)
  
  # data[, (freq_cols) := lapply(.SD, function(x) {
  #   as.numeric(fifelse(x == "-", NA_character_, x))
  # }), .SDcols = freq_cols]
  data[, (freq_cols) := lapply(.SD, function(x) {
    x[x == "-"] <- NA
    as.numeric(x)
  }), .SDcols = freq_cols]
  data[, mean_AF := rowMeans(.SD, na.rm = TRUE),
       .SDcols = freq_cols]
  
  data[is.nan(mean_AF), mean_AF := NA_real_]
  
  data[, gene := fifelse(
    is.na(mean_AF) | mean_AF < threshold,
    "Somatic",
    "Germline"
  )]
  
  return(data)
}

xx <- annotate_variant_type(x, threshold = 0.0001)

soamtics <- xx[xx$gene == 'Somatic',]


# Total number of donors
N <- uniqueN(soamtics$donor_id)

# Summarize mutations by PCAWG_ID
final <- soamtics[
  ,
  .(
    nMut = uniqueN(var_ID),
    nSample = uniqueN(donor_id),
    length = unique(elemenntLength)[1]
  ),
  by = PCAWG_ID
  ]

# Rename PCAWG_ID to binID
setnames(final, "PCAWG_ID", "binID")

# Add total number of donors
final[, N := N]

# Reorder columns
setcolorder(final, c("binID", "nMut", "nSample", "length", "N"))

test_y <- fread('../extdata/procInput/BMRs/ICGC_wonormAF/withHyperMutated/Pan_Cancer/test_y.tsv')

test_y0 <- test_y[test_y$nMut ==0,]

final <- rbind(final, test_y0)

fwrite(final, file = '../extdata/procInput/BMRs/ICGC/withHyperMutated/Pan_Cancer/test_y.tsv', sep = '\t')

soamtics <- data.frame(soamtics)
muts <- soamtics[,which(colnames(soamtics) %in% colnames(mutData)),]

fwrite(muts, file = '../extdata/procInput/iDriverInputs_ICGC/mutData.tsv', sep = '\t')

###############################################################

cadd <- fread('../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv')

mu_sd <- fread('../extdata/procInput/Mu_sd_ICGC/elemType/Pan_Cancer_CADD6_elemTypeParams.tsv')

muts <- fread('../extdata/procInput/iDriverInputs_ICGC/mutData.tsv')

x <- left_join(muts, mu_sd)
x <- left_join(x, cadd)
x_cadd <- x[,c("var_ID", "score", "Mu")]
x_cadd <- x_cadd[!duplicated(x_cadd),]

x_cadd$score <- ifelse(is.na(x_cadd$score), x_cadd$Mu, x_cadd$score)

x_cadd <- x_cadd[,c('var_ID', 'score')]
fwrite(x_cadd, file = '../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv', sep = '\t')

#donorInfo & cadd scores from wonormAF_icgc

# but calculating mu-sd on the set of somatic variants


# Rscript main/iDriver.R "observed" "../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv" "../extdata/procInput/BMRs/ICGC_wonormAF/withHyperMutated/Pan_Cancer/pElems/GBM_orig_pElmens.tsv" "../extdata/procInput/Mu_sd_ICGC/elemType/Pan_Cancer_CADD6_elemTypeParams.tsv" "Pan_Cancer" 30 "Pan_Cancer" "../extdata/output/ICGC_somatic_mutData/" FALSE FALSE 4 "Original"
Rscript main/iDriver.R "observed" "../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv" "../extdata/procInput/BMRs/ICGC_wonormAF/rmHyperMutated/Pan_Cancer/pElems/GBM_orig_pElmens.tsv" "../extdata/procInput/Mu_sd_ICGC/elemType/Pan_Cancer_CADD6_elemTypeParams.tsv" "Pan_Cancer" 30 "Pan_Cancer" "../extdata/output/ICGC_somatic_mutData/rmHypers/" FALSE TRUE 4 "Original" "../extdata/output/ICGC_somatic_mutData/observed_Pan_Cancer.tsv"

############################################################################################
# y <- data.frame(table(soamtics$PCAWG_ID))
# 
# # test_y <- fread('../extdata/procInput/BMRs/ICGC_wonormAF/withHyperMutated/Pan_Cancer/test_y.tsv')
# test_y <- fread('../../tmp_001_01_0001_popAF_somatic.tsv')
# 
# 
# compare <- left_join(test_y, y , by = c('binID'= 'Var1'))
# 
# sigs <- fread('../extdata/output/ICGC/withHyper/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv')
# sigs <- sigs[,c('PCAWG_ID', 'pvals', 'nPred')]
# 
# compare <- left_join( sigs, compare, by = c('PCAWG_ID' = 'binID'))
# 
# ann <- fread('data/drivers.csv')
# ann <- ann[,c('PCAWG_IDs', 'in_CGC_new', 'in_pcawg', 'in_oncoKB')]
# 
# compare <- left_join(compare, ann, by = c('PCAWG_ID'='PCAWG_IDs'))
# 
# compare$ratio0 <- compare$nMut/compare$nPred.x
# compare$ratio1 <- compare$Freq.y.y/compare$nPred.x
# L=compare[compare$length > 100,]
# 
# 
# ID='enhancers::chr1:161605600-161607600::NA::NA'
# gene=xx[xx$PCAWG_ID == ID,]
# 
# table(gene$gene)
# gene <- data.frame(gene)
# gene_som <- gene[gene$gene == 'Somatic',]
# sort(table(gene_som$position))

rm(list = ls())


library(data.table)
library(dplyr)

hg38 <- do.call(rbind, lapply(list.files('../..//../../Projects/bahari_work/ICGC_ARGO/QC_1kFiltered/', full.names = T), fread))
don_samp <- fread('../extdata/procInput/donor_cohort_ICGCargo.tsv')
hg38 <- hg38[hg38$sample_id %in% don_samp$`sample_id(s)`,]

vep_input=hg38[,c('CHROM', 'POS', 'variant_id', 'REF', 'ALT')]
vep_input$variant_id <- as.character(vep_input$variant_id)
vep_input$variant_id <- '.'
vep_input <- vep_input[!duplicated(vep_input),]
vep_input$variant_id <- 1:nrow(vep_input)
vep_input$variant_id <- paste0('t', vep_input$variant_id )

# Remove chr prefix and sort by chromosome and position
vep_vcf <- vep_input %>%
  mutate(
    CHROM = sub("^chr", "", CHROM),
    CHROM_order = match(CHROM, c(as.character(1:22), "X", "Y", "MT"))
  ) %>%
  select(CHROM, POS, variant_id, REF, ALT, CHROM_order) %>%
  arrange(CHROM_order, POS) %>%
  select(-CHROM_order)

# Write VCF
output_file <- "../../../../Projects/bahari_work/ICGC_ARGO/allVars_vepInput.vcf"

con <- file(output_file, "w")

writeLines(c(
  "##fileformat=VCFv4.2",
  "##source=ICGC_ARGO",
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
), con)

write.table(
  data.frame(
    vep_vcf$CHROM,
    vep_vcf$POS,
    vep_vcf$variant_id,
    vep_vcf$REF,
    vep_vcf$ALT,
    ".",
    ".",
    "."
  ),
  file = con,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

close(con)


vep   -i ../../Projects/bahari_work/ICGC_ARGO/allVars_vepInput.vcf   --tab   --cache   --offline   --assembly GRCh38  --fork 16  --check_existing   --symbol   --canonical   --af_gnomadg   --fields "Uploaded_variation,Location,Allele,Existing_variation,gnomADg_AF,gnomADg_AFR_AF,gnomADg_AMI_AF,gnomADg_AMR_AF,gnomADg_ASJ_AF,gnomADg_EAS_AF,gnomADg_FIN_AF,gnomADg_MID_AF,gnomADg_NFE_AF,gnomADg_REMAINING_AF,gnomADg_SAS_AF,CLIN_SIG,SOMATIC"   --force_overwrite   -o STDOUT | awk -F'\t' '
    /^##/ {print; next}
    /^#Uploaded_variation/ {print; next}
    !seen[$1]++ {print}
' > ../../Projects/bahari_work/ICGC_ARGO/all_variants_vepAnn.tsv


# vep5 <- fread('../../../../Projects/bahari_work/ICGC_ARGO/5HotSpots_vepInput.vcf')
# vep2 <- fread('../../../../Projects/bahari_work/ICGC_ARGO/to4HotSpots_vepInput.vcf')
# veps <- rbind(vep2, vep5)
# vep1 <- fread('../../../../Projects/bahari_work/ICGC_ARGO/vepInput_uniqueVars.vcf')
# veps <- rbind(veps, vep1)
# veps$ID = as.character(veps$ID)
# veps$ID = '.'
# veps <- veps[!duplicated(veps),]
# 
# 
# hg38_1 <- hg38[!hg38$variant_id %in% vep5$ID,]
# hg38_1 <- hg38_1[!hg38_1$variant_id %in% vep2$ID,]
# hg38_1 <- hg38_1[!hg38_1$variant_id %in% vep1$ID,]

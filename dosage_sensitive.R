################################################# ClinGen #####################################################
rm(list = ls())

library(data.table)
library(GenomicRanges)
library(rtracklayer)

path_bed <- '../../../../Projects/bahari_work/make_features/external/database/bins/proccessed/PCAWG_callable.bed6'
clingen <- fread('../extdata/rawInput/ClinGen_region_curation_list_GRCh37.tsv')



# Extract genomic coordinates
coords <- tstrsplit(
  sub("^chr", "", clingen$`Genomic Location`),
  "[:-]"
)

# Create GRanges
gr_clingen <- GRanges(
  seqnames = coords[[1]],
  ranges = IRanges(
    start = as.integer(coords[[2]]),
    end   = as.integer(coords[[3]])
  ),
  strand = "*"
)

# Add the remaining columns as metadata
metadata <- as.data.frame(clingen[, c("Haploinsufficiency Score", "Haploinsufficiency Description",
                                      "Triplosensitivity Score", "Triplosensitivity Description")])

mcols(gr_clingen) <- metadata

gr_clingen
testGE_gr <- import.bed(path_bed)


#########################################################

# Ensure chromosome naming conventions match
seqlevelsStyle(testGE_gr) <- "UCSC"
seqlevelsStyle(gr_clingen) <- "UCSC"

# Find overlaps
hits <- findOverlaps(
  query = testGE_gr,
  subject = gr_clingen,
  ignore.strand = TRUE
)

##################################################################

idx_testGE <- queryHits(hits)
idx_clingen <- subjectHits(hits)

GEs_mapped_Cingen <- testGE_gr[idx_testGE]

mcols(GEs_mapped_Cingen) <- DataFrame(GE= GEs_mapped_Cingen$name,
                                      ClinGen_HI_Score= gr_clingen$`Haploinsufficiency Score`[idx_clingen],
                                      ClinGen_TS_Score = gr_clingen$`Triplosensitivity Score`[idx_clingen],
                                      ClinGen_HI_Description = gr_clingen$`Haploinsufficiency Description`[idx_clingen],
                                      ClinGen_TS_Description = gr_clingen$`Triplosensitivity Description`[idx_clingen]
                                )
names(GEs_mapped_Cingen) <- GEs_mapped_Cingen$GE
clinGen_ann_GE <- split(GEs_mapped_Cingen, names(GEs_mapped_Cingen))


pcawg_ID <- 'gc19_pc.cds::gencode::TTN::ENSG00000155657.19'
pcawg_ID <- 'gc19_pc.cds::gencode::TP53::ENSG00000141510.11'
pcawg_ID <- 'gc19_pc.cds::gencode::KRAS::ENSG00000133703.7'
pcawg_ID <- "enhancers::chr10:47748800-47749600::NA::NA"
x <- clinGen_ann_GE[[2000]]
names(x) <- 1:length(x)
df <- as.data.frame(DataFrame(x))
df <- df[,c("GE", "ClinGen_HI_Score", "ClinGen_TS_Score",
            "ClinGen_HI_Description", "ClinGen_TS_Description")]
df[!duplicated(df),]


# xx <- lapply(clinGen_ann_GE, function(x){
#   names(x) <- 1:length(x)
#   df <- as.data.frame(DataFrame(x))
#   df <- df[,c("GE", "ClinGen_HI_Score", "ClinGen_TS_Score",
#               "ClinGen_HI_Description", "ClinGen_TS_Description")]
#   df[!duplicated(df),]
#   
#   
# })
t0 <- proc.time()

dt <- c()

for (i in 1:length(clinGen_ann_GE)) {
  x <- clinGen_ann_GE[[i]]
  names(x) <- 1:length(x)
  df <- as.data.frame(DataFrame(x))
  df <- df[,c("GE", "ClinGen_HI_Score", "ClinGen_TS_Score",
              "ClinGen_HI_Description", "ClinGen_TS_Description")]
  df <- df[!duplicated(df),]
  dt <- rbind(dt, df)
}

proc.time() - t0

length(unique(dt$GE))
fwrite(dt, '../extdata/procInput/dosageSensitive.tsv', sep = '\t')
##################################################################
library(dplyr)
x <- fread('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')
# x <- fread('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pan_Cancer.tsv')
x$qvals <- p.adjust(x$pvals, method = 'fdr')

dt <- fread('../extdata/procInput/dosageSensitive.tsv')

x <- left_join(x, dt, by = c('PCAWG_ID' = 'GE'))
ann <- fread('data/drivers.csv')

x <- left_join(x, ann, by = c('PCAWG_ID' = 'PCAWG_IDs'))

################################################# 2022 Collins #####################################################
rm(list = ls())

library(data.table)
library(dplyr)

ds <- fread('../extdata/rawInput/DosageSensitive/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz')
ds$DS_haplo <- ds$pHaplo >= 0.86
ds$DS_Triplo <- ds$pTriplo >= 0.94

x <- fread('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')
x$qvals <- p.adjust(x$pvals, method = 'fdr')

ann <- fread('data/drivers.csv')

x <- left_join(x, ann, by = c('PCAWG_ID' = 'PCAWG_IDs'))


setDT(x)
setDT(ds)

# Preserve original row IDs
x[, row_id := .I]

# Split multiple gene symbols into separate rows
x_long <- x[, .(
  geneSymbol = if (is.na(geneSymbol)) NA_character_ else
    trimws(unlist(strsplit(geneSymbol, ",", fixed = TRUE)))
), by = setdiff(names(x), "geneSymbol")]

# Left join with dosage sensitivity data
result <- merge(
  x_long,
  ds,
  by.x = "geneSymbol",
  by.y = "#gene",
  all.x = TRUE,
  sort = FALSE
)

res <- result[result$qvals<.1,]
res2 <- res[
  !in_CGC & !in_CGC_new & !in_oncoKB & !in_pcawg
  ]

# sum(res2$DS_haplo | res2$DS_Triplo, na.rm=T)
# [1] 16
# > sum(is.na(res2$geneSymbol))
# [1] 2
# > sum(is.na(res2$DS_haplo))
# [1] 6
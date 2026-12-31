rm(list = ls())

library(data.table)
library(dplyr)


path_online_sets1 <- list.files('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/Indels_nonHypers/',
                                full.names = T)

path_online_sets2 <- list.files('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/Indels_Hypers/',
                                full.names = T)

path_online_sets3 <- list.files('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/remainingIndels/',
                                full.names = T)

y= lapply(path_online_sets3, fread)


idx <- unlist(lapply(y, function(s){
  nrow(s)>1
}))

all_paths <- c(path_online_sets1, path_online_sets2, path_online_sets3[idx])

x <- do.call(rbind, lapply(all_paths, fread))

x=x[!duplicated(x),]

dim(x)
 # 18626990         6

all_indels <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_indels_unique.vcf.gz')

colnames(all_indels)=c('Chrom','Pos', 'ID', 'Ref', 'Alt')
colnames(x)=c('Chrom','Pos', 'Ref', 'Alt', 'RawScore', 'PHRED')

library(dplyr)
y <- left_join(all_indels, x)
y <- y[y$Chrom %in% c('X', 'Y', as.character(1:22)),]
final_1 = y <- y[y$Chrom %in% c('X',  as.character(1:22)),]


Ychrom=y[y$Chrom == 'Y',]

y_upload <- fread('../../chuncks_CADD_upload/CADD_upload_Y.tsv')
y_scores <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/YChromosome_indels.tsv.gz')


all_vars <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_indels_unique.vcf.gz')
all_vars_included <- all_vars[all_vars$V1 %in% c(as.character(1:22), 'X', 'Y'),]
  
y_orig <- all_vars[all_vars$V1 == "Y",]
y_orig$V3 <- '.'
y_orig <- y_orig[!duplicated(y_orig),]
y_orig$ID <- paste0('varID_Y', 1:nrow(y_orig))
  
y_upload_orig <- left_join(y_orig, y_upload, by = c('ID' = 'V3'))
y_upload_orig$V1.y <- gsub('chr', '', y_upload_orig$V1.y)

colnames(y_scores) <- c('V1.y', 'V2.y', 'V4.y', 'V5.y', 'RawScore', 'PHRED')
full_y <- left_join(y_upload_orig, y_scores)
full_y <- full_y[,c('V1.x',   'V2.x', 'V4.x',   'V5.x' , 'RawScore', 'PHRED')]
colnames(full_y) <- c('Chrom','Pos', 'Ref', 'Alt', 'RawScore', 'PHRED')
head(full_y)

Ychrom_final <- Ychrom[,c('Chrom','Pos', 'ID', 'Ref', 'Alt')]
head(Ychrom_final)

Ychrom_final <- left_join(Ychrom_final, full_y)

FINAL=rbind(final_1, Ychrom_final)
sum(is.na(FINAL$PHRED))

fwrite(FINAL, file = '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/Indel_annotated.tsv', sep = '\t')

# y_na=y[is.na(y$RawScore),]
# dim(y_na)
#  # 876477       7
# y_na=y_na[y_na$Chrom != 'Y',]
# 
# y_na$ID='.'
# y_na=y_na[!duplicated(y_na),]
# dim(y_na)
# #  761595      7
# 
# # fwrite(y_na, '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/remaind_indels.tsv', sep = '\t')

########################################################## final mnvs ######################################################
rm(list = ls())

library(data.table)
library(dplyr)

mnvs <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_mnvs_unique.tsv')
mnvs_nonY=mnvs[mnvs$V1 != 'Y',]

all_paths <- list.files('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/MNVs/', full.names = T)
x <- do.call(rbind, lapply(all_paths, fread))

x=x[!duplicated(x),]

colnames(mnvs_nonY)=c('Chrom','Pos', 'ID', 'Ref', 'Alt')
colnames(x)=c('Chrom','Pos', 'Ref', 'Alt', 'RawScore', 'PHRED')

library(dplyr)
y <- left_join(mnvs_nonY, x)

NAs <- y[is.na(y$RawScore),]

failed <- NAs[NAs$Chrom %in% c(as.character(1:22), "X"),]
# fwrite(failed, file = '../../chuncks_CADD_upload/MNVs/failed.tsv', sep = '\t')
failed$ID <- paste0('f', 1:nrow(failed))    
uploaded <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/MNVs/failed_mnvs.gz')
colnames(uploaded) <- c('Chrom',      'Pos','Ref',    'Alt', 'RawScore', 'PHRED')

############################################################################
library(data.table)

# Work on a copy to preserve the original data
failed_snvs <- copy(failed)

# Function to trim matching bases from both ends
trim_mnv <- function(ref, alt) {
  
  # Require equal-length alleles
  if (nchar(ref) != nchar(alt)) {
    return(list(
      Ref = ref,
      Alt = alt,
      offset = 0L
    ))
  }
  
  ref_chars <- strsplit(ref, "", fixed = TRUE)[[1]]
  alt_chars <- strsplit(alt, "", fixed = TRUE)[[1]]
  
  # Count matching bases at the beginning
  prefix <- 0L
  
  while (prefix < length(ref_chars) &&
         ref_chars[prefix + 1L] == alt_chars[prefix + 1L]) {
    prefix <- prefix + 1L
  }
  
  # Count matching bases at the end
  suffix <- 0L
  
  while (suffix < length(ref_chars) - prefix &&
         ref_chars[length(ref_chars) - suffix] ==
         alt_chars[length(alt_chars) - suffix]) {
    suffix <- suffix + 1L
  }
  
  # Retain the remaining alleles
  start <- prefix + 1L
  end <- length(ref_chars) - suffix
  
  # Handle cases where the alleles are identical
  if (start > end) {
    return(list(
      Ref = ref,
      Alt = alt,
      offset = 0L
    ))
  }
  
  list(
    Ref = paste0(ref_chars[start:end], collapse = ""),
    Alt = paste0(alt_chars[start:end], collapse = ""),
    offset = prefix
  )
}

# Apply the function to all variants
trimmed <- mapply(
  trim_mnv,
  failed_snvs$Ref,
  failed_snvs$Alt,
  SIMPLIFY = FALSE
)

# Update alleles and genomic positions
failed_snvs[, `:=`(
  Ref = vapply(trimmed, `[[`, character(1), "Ref"),
  Alt = vapply(trimmed, `[[`, character(1), "Alt"),
  Pos = Pos + vapply(trimmed, `[[`, integer(1), "offset")
)]


###########################################################################
head(failed_snvs)


xx <- left_join(failed_snvs, failed, by = c('ID', 'Chrom', 'RawScore', 'PHRED'))
head(xx)
colnames(xx) <- c('Chrom',    'Pos', 'ID', 'Ref',  'Alt', 'RawScore', 'PHRED',    'Pos.y',  'Ref.y',  'Alt.y')
xx <- xx[,c('Chrom',    'Pos', 'ID', 'Ref',  'Alt',  'Pos.y',  'Ref.y',  'Alt.y')]
final <- left_join(uploaded, xx )


final <- final[,c('Chrom', 'Pos.y.y', 'ID', 'Ref.y.y',  'Alt.y.y', 'RawScore', 'PHRED')]
colnames(final) <- c("Chrom",    "Pos" ,     "ID" ,      "Ref" ,     "Alt" ,     "RawScore", "PHRED")

non_NAs_nonY <- y[!is.na(y$RawScore),]

final_all_mnvs <- rbind(final, non_NAs_nonY)
final_all_mnvs$ID <- '.'


##################### Y-MNVs ######################## 
mnvs_Y=mnvs[mnvs$V1 == 'Y',]
mnvs_Y$V3 <- '.'
mnvs_Y <- mnvs_Y[!duplicated(mnvs_Y),]
mnvs_Y$ID <- paste0('varID_Y', 1:nrow(mnvs_Y))


uploaded <- fread('../../chuncks_CADD_upload/MNVsY/CADD_upload_Y.tsv')
colnames(uploaded) <- c("Chrom",    "Pos" ,     "ID" ,      "Ref" ,     "Alt" )
uploaded$Chrom <- gsub('chr', '', uploaded$Chrom)

online_scores <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/onlineScores/MNVs/Y_MNVs.gz')
colnames(online_scores) <- c("Chrom",    "Pos" ,   "Ref" ,     "Alt" ,     "RawScore", "PHRED")

onlines <- left_join(uploaded, online_scores)
mnvs_Y_cadd <- left_join(mnvs_Y, onlines, by = 'ID')
mnvs_Y_cadd <- mnvs_Y_cadd[,c('V1', 'V2', 'V3', 'V4', 'V5', 'RawScore', 'PHRED')]
colnames(mnvs_Y_cadd) <- c("Chrom",    "Pos" ,  "ID", "Ref" ,     "Alt" ,     "RawScore", "PHRED")

FINAL <- rbind(mnvs_Y_cadd, final_all_mnvs)
FINAL=FINAL[,c("Chrom",    "Pos" , "Ref" ,     "Alt", "RawScore", "PHRED")]

mnvs_included <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_snvs_unique.vcf.gz')
mnvs_included <- mnvs_included[nchar(mnvs_included$V4) !=1,]
mnvs_included <- mnvs_included[mnvs_included$V1 %in% c(as.character(1:22), "X", "Y"),]

colnames(mnvs_included) <- c("Chrom",    "Pos" ,  "ID", "Ref" ,     "Alt" )

MNV_annotated <- left_join(mnvs_included, FINAL)
MNV_annotated <- MNV_annotated[!duplicated(MNV_annotated),]
MNV_annotated[is.na(MNV_annotated$PHRED),]


known_failed_y <- data.table(
  Chrom = "Y",
  Pos = 21153539L,
  Ref = "GC",
  Alt = "AC",
  RawScore = 0.531076,
  PHRED = 9.691
)
  
  
MNV_annotated[
  known_failed_y,
  on = .(Chrom, Pos, Ref, Alt),
  `:=`(
    RawScore = i.RawScore,
    PHRED = i.PHRED
  )
  ]

fwrite(MNV_annotated, file = '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/MNV_annotated.tsv',
       sep = '\t')

# convert_to_X_PAR <- function(all_vars, out_dir = "chuncks_CADD_upload") {
#   
#   Y_vars <- all_vars[all_vars$V1 == "Y",]
#   print(paste0('Total number of variants on Y chromosome: ', nrow(Y_vars)))
#   print('**************************')
#   
#   Y_vars$V3 <- '.'
#   Y_vars <- Y_vars[!duplicated(Y_vars),]
#   Y_vars$ID <- paste0('varID_Y', 1:nrow(Y_vars))
#   
#   
#   gr <- GenomicRanges::GRanges(seqnames = "chrY", 
#                                IRanges::IRanges(start = Y_vars$V2,
#                                                 width = nchar(Y_vars$V4)),
#                                ref_al = Y_vars$V4,
#                                alt_al = Y_vars$V5,
#                                D_id = Y_vars$V3
#   )
#   
#   strand(gr) <- Rle(rep("+", nrow(Y_vars)))
#   
#   # Define the PAR regions on Y and corresponding X regions
#   PAR1_Y <- IRanges(start = 10001, end = 2649520)
#   PAR2_Y <- IRanges(start = 59034050, end = 59373566)
#   PAR1_X_start <- 60001
#   PAR2_X_start <- 154931044
#   
#   seqnames <- as.character(seqnames(gr))
#   starts <- start(gr)
#   ends <- end(gr)
#   
#   for (i in seq_along(seqnames)) {
#     if (seqnames[i] == "chrY") {
#       if (starts[i] >= 10001 & ends[i] <= 2649520) { # PAR1 on Y
#         new_start <- starts[i] - 10001 + PAR1_X_start
#         new_end <- ends[i] - 10001 + PAR1_X_start
#         seqnames[i] <- "chrX"
#         starts[i] <- new_start
#         ends[i] <- new_end
#       } else if (starts[i] >= 59034050 & ends[i] <= 59373566) { # PAR2 on Y
#         new_start <- starts[i] - 59034050 + PAR2_X_start
#         new_end <- ends[i] - 59034050 + PAR2_X_start
#         seqnames[i] <- "chrX"
#         starts[i] <- new_start
#         ends[i] <- new_end
#       }
#     }
#   }
#   gr_new <- GRanges(seqnames = Rle(seqnames), ranges = IRanges(start = starts, end = ends), strand = strand(gr))
#   
#   
#   Y_vars$chr <- as.character(seqnames(gr_new))
#   Y_vars$start <- start(gr_new)
#   Y_vars$end <- end(gr_new)
#   
#   final <- Y_vars[, .(chr, start, ID, V4, V5)]
#   
#   chunk_size <- 100000
#   
#   dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
#   
#   n <- nrow(final)
#   
#   if (n <= chunk_size) {
#     
#     fwrite(
#       final,
#       file = file.path(out_dir, "CADD_upload_Y.tsv"),
#       sep = "\t",
#       col.names = FALSE,
#       row.names = FALSE,
#       quote = FALSE
#     )
#     
#   } else {
#     
#     for (i in seq_len(ceiling(n / chunk_size))) {
#       
#       first <- (i - 1) * chunk_size + 1
#       last  <- min(i * chunk_size, n)
#       
#       fwrite(
#         final[first:last],
#         file = file.path(out_dir, paste0("chunk_", i - 1, ".tsv")),
#         sep = "\t",
#         col.names = FALSE,
#         row.names = FALSE,
#         quote = FALSE
#       )
#     }
#   }
#   
#   cat("Total rows:", n, "\n")
#   cat("Number of output files:", if (n == 0) 0 else ceiling(n / chunk_size), "\n")
# }
# convert_to_X_PAR(mnvs_Y, out_dir = "../../chuncks_CADD_upload/MNVsY/")

############################################## final SNVs ###################################################
rm(list = ls())

library(data.table)
library(dplyr)

path_mut_cadd <- '../extdata/rawInput/cadd/whole_genome_SNVs.tsv.gz'
vcf_all <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_snvs_unique.vcf.gz')
vcf <- vcf_all[vcf_all$V1 == 'Y',]
vcf <- vcf[nchar(vcf$V4) == 1,]


vcf$V3 <- '.'
vcf <- vcf[!duplicated(vcf),]
vcf$ID <- paste0('varID_Y', 1:nrow(vcf))


path_ys <- list.files('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/offlineScores_SNVs/justY/',
                      full.names = T)

Y_scores <- do.call(rbind, lapply(path_ys, fread))

Y_final <- left_join(vcf, Y_scores)
Y_final <- Y_final[,c('V1',     'V2',          'V4' ,    'V5', 'RawScore', 'PHRED')]
fwrite(Y_final, file = '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/offlineScores_SNVs/y.tsv', sep = '\t')

head(vcf_all)


x <- list.files('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/offlineScores_SNVs/nonY/', full.names = T)
snv_scores <- do.call(rbind, lapply(x, fread))
head(snv_scores)


colnames(Y_final) <- c("Chrom"  ,  "Pos"   ,   "Ref"  ,    "Alt"   ,   "RawScore" , "PHRED")
snv_scores <- snv_scores[, c("Chrom"  ,  "Pos"   ,   "Ref"  ,    "Alt"   ,   "RawScore" , "PHRED")]

all_scores <- rbind(snv_scores, Y_final)

vcf_included <- vcf_all[vcf_all$V1 %in% c(as.character(1:22), 'X', 'Y'),]
colnames(vcf_included) <- c("Chrom"  ,  "Pos"  , "ID",     "Ref" ,     "Alt"  )
FINAL <- left_join(vcf_included, all_scores)

FINAL <- FINAL[nchar(FINAL$Ref) == 1,]

fwrite(FINAL, file = '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/SNV_annotated.tsv',
       sep = '\t')
head(FINAL)

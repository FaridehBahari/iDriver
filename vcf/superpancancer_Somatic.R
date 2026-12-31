rm(list = ls())

library(data.table)
library(dplyr)

mutData_icgc <- fread('../extdata/procInput/iDriverInputs_ICGC/mutData.tsv')
cadd_icgc <- fread('../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv')
donICGC <- fread('../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv')


mutData_pcawg <- fread('../extdata/procInput/iDriverInputs/mutData.tsv')
cadd_pcawg <- fread('../extdata/procInput/iDriverInputs/cadd_scores.tsv')
donPCAWG <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')

#################### restrict icgc to non-pcawg donors ###########################
donICGC <- donICGC[!(donICGC$D_id %in% donPCAWG$D_id),]
mutData_icgc <- mutData_icgc[mutData_icgc$donor_id %in% donICGC$D_id,]
cadd_icgc <- cadd_icgc[cadd_icgc$var_ID %in% mutData_icgc$var_ID,]

mutData_icgc$var_ID <- gsub('M', 'I', mutData_icgc$var_ID)
cadd_icgc$var_ID <- gsub('M', 'I', cadd_icgc$var_ID)

###################################### save superPancancer input ##########################################
mutData <- rbind(mutData_icgc, mutData_pcawg)
cadd <- rbind(cadd_icgc, cadd_pcawg)
don <- rbind(donICGC, donPCAWG)
mutData <- mutData[mutData$GenomicElement %in% c( "gc19_pc.promCore","gc19_pc.cds",  
                                "gc19_pc.5utr" , "gc19_pc.3utr", 
                                "enhancers"),]

dir.create('../extdata/procInput/iDriverInputs_Meta/', recursive = T, showWarnings = F)

fwrite(mutData, file = '../extdata/procInput/iDriverInputs_Meta/mutData.tsv', sep = '\t')
fwrite(cadd, file = '../extdata/procInput/iDriverInputs_Meta/cadd_scores.tsv', sep = '\t')
fwrite(don, file = '../extdata/procInput/iDriverInputs_Meta/donorInfo.tsv', sep = '\t')

###################################### save test_y from mutData ##########################################
library(data.table)
library(dplyr)

soamtics <- fread('../extdata/procInput/iDriverInputs_Meta/mutData.tsv')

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

dir.create('../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/', recursive = T, showWarnings = F)
fwrite(final, file = '../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/test_y.tsv', sep = '\t')

###################################### save ICGC_woPCAWG intergenic response  ###################################
rm(list = ls())

library(data.table)
library(rtracklayer)
library(dplyr)
source('main/functions_iDriver.R')


donICGC <- fread('../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv')
donPCAWG <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')

donICGC <- donICGC[!(donICGC$D_id %in% donPCAWG$D_id),]

ann_VCF <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/annotated_mutation_file_furtherFilter.tsv')
ann_VCF <- ann_VCF[ann_VCF$donorID %in% donICGC$D_id, ]

# Create GRanges
gr <- GRanges(
  seqnames = paste0("chr", ann_VCF$Chrom),
  ranges = IRanges(
    start = ann_VCF$Pos,
    end = ann_VCF$Pos + nchar(ann_VCF$Ref) - 1L
  ),
  # strand = "*",
  ref_al = ann_VCF$Ref,
  alt_al = ann_VCF$Alt,
  CADD_RawScore = ann_VCF$RawScore,
  CADD_PHRED = ann_VCF$PHRED,
  D_id = ann_VCF$donorID,
  sampleID = ann_VCF$sampleID,
  cohort = ann_VCF$cohort
)
strand(gr) <- Rle(rep("+", nrow(ann_VCF)))

map_muts <- function(gr, path_bed, is_gr_tetsGE = F){
  
  if (!is_gr_tetsGE) {
    testGE_gr <- import.bed(path_bed)
  } else {
    testGE_gr = path_bed
  }
  
  
  names(testGE_gr) = testGE_gr$name
  
  GenomicElement <- unlist(lapply(strsplit(names(testGE_gr), "[::]"), function(x){x[1]}))
  
  lenElement <- width(testGE_gr)
  
  mcols(testGE_gr) <- DataFrame(mcols(testGE_gr), GenomicElement, lenElement)
  
  callable_GE <- split(testGE_gr, names(testGE_gr))
  lenElement_new <- sum(width(callable_GE))
  
  ov <- findOverlaps(gr, callable_GE, ignore.strand = TRUE)
  
  idx_gr <- queryHits(ov)
  idx_callable_GE <- subjectHits(ov)
  
  gr_mappedGE <- gr[idx_gr]
  
  GE_col=unique(mcols(callable_GE, level = "within")[,"GenomicElement"])[idx_callable_GE]
  EL_col = sum(mcols(callable_GE, level = "within")[,"lenElement"])[idx_callable_GE]
  name_col = names(callable_GE)[idx_callable_GE]
  
  mcols(gr_mappedGE) <- DataFrame(mcols(gr_mappedGE),
                                  GenomicElement=GE_col,
                                  elemenntLength = EL_col,
                                  name = name_col)
  
  idx_completely_black <- which(lenElement_new == 0)
  
  
  
  if(length(idx_completely_black) != 0){
    lenElement_new <- lenElement_new[-idx_completely_black]
    callable_GE <- callable_GE[-idx_completely_black]
  }
  
  
  list(MAF_GE_mapped = gr_mappedGE, all_GEs_grl = callable_GE,
       lenAllTests = lenElement_new)
  
}



create_response <- function(all_elements, n_donors){
  
  obs_Muts <- all_elements$MAF_GE_mapped
  df <- as.data.frame(DataFrame(obs_Muts))
  df <- df[,c('name', 'D_id')]
  
  
  resTab <- df %>% 
    count(name, D_id) %>%
    filter(n != 0) %>%
    group_by(binID = name) %>%
    summarise(nMut = sum(n), nSample = n(), .groups = "drop")
  
  idx_lenElement <- resTab$binID
  all_lmnt_length <- all_elements$lenAllTests
  ElementLength <- all_lmnt_length[idx_lenElement]
  resTab$length <- ElementLength
  
  resTab$N <- n_donors
  
  all_binIds <- names(all_elements[["lenAllTests"]])
  nonMut_ids <- all_binIds[which(!all_binIds %in% resTab$binID)]
  res_nonMutated <- data.frame(cbind('binID' = nonMut_ids, 
                                     'nMut' = rep(0, length(nonMut_ids)),
                                     'nSample' = rep(0, length(nonMut_ids)),
                                     'length' = all_lmnt_length[!names(all_lmnt_length) %in% resTab$binID], 
                                     'N' = rep(n_donors, length(nonMut_ids))))
  
  resTab <- rbind(resTab, res_nonMutated)
  
  return(resTab)
}



save_responseTable <- function(gr, path_bed, path_out, save_name){
  
  all_elements <- map_muts(gr, path_bed)
  
  # print("************************ mutations mapped to the genomic intervals************************")
  n_donors <- length(unique(gr$D_id))
  resTab <- create_response(all_elements, n_donors)
  # print("************************ response table was generated ************************")
  dir.create(paste0(path_out, "/"), showWarnings = FALSE, recursive = TRUE)
  
  fwrite(resTab, paste0(path_out, "/", save_name,
                        ".tsv"), 
         sep = "\t", row.names = F) 
  # print("************************file saved************************")
  
}




path_bed <- '../../../../Projects/bahari_work/make_features/external/database/bins/proccessed/callable_intergenic_intervals_wo_pcawg.bed6'
path_out <- '../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/'

save_name <- 'Intergenic_icgc_woPCAWG_response'
save_responseTable(gr, path_bed, path_out, save_name)


####################################### save train_y Meta cohort #####################################
icgc_y <- fread('../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/Intergenic_icgc_woPCAWG_response.tsv')
pcawg_y <- fread('../extdata/procInput/BMRs/observed/withHyperMutated/Pan_Cancer/train_y.tsv')


x <- full_join(icgc_y, pcawg_y, by = c('binID', 'length'))

nMut_cols <- grep('nMut', colnames(x)) 
nSample_cols <- grep('nSample', colnames(x)) 
N_cols <- grep('N', colnames(x)) 

x <- as.data.frame(x)
y <- x


y$nMut <- rowSums(x[, nMut_cols], na.rm = TRUE)
y$nSample <- rowSums(x[, nSample_cols], na.rm = TRUE)
y$N <- rowSums(x[, N_cols], na.rm = TRUE)

y <- y[,c("binID", "nMut",  "nSample","length",  "N" )]

fwrite(y, file = '../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/train_y.tsv', sep = '\t')

# 
##################################### save Mu-sd (functions main/saveMu-Sd.R )################################################

cohort = "Pan_Cancer"

score_method <- 'CADD6'
path_observed_scores = '../extdata/procInput/iDriverInputs_Meta/cadd_scores.tsv'

calc_elemType_observedScore_params(study = 'Meta',
                                   path_observed_scores,
                                   cohort, score_method)
##############################################save pElems ############################################
path_MutData <- '../extdata/procInput/iDriverInputs_Meta/mutData.tsv'

cohort = 'Pan_Cancer'
save_name = paste0('../extdata/procInput/BMRs/Meta/withHyperMutated/', cohort, '/pElems/GBM_orig_pElmens.tsv')

create_pElemDF(path_donorInfo='../extdata/procInput/iDriverInputs_Meta/donorInfo.tsv', 
               cohort, 
               path_predRate = '../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/GBM/GBM_predTest.tsv', 
               path_test_Y='../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/test_y.tsv',
               exclude_lymph_melanoma=F,  exclude_hyper_mutated=F, save_name)

############################################## Run iDriver  ############################################
# Rscript main/iDriver.R "observed" "../extdata/procInput/iDriverInputs_Meta/cadd_scores.tsv" "../extdata/procInput/BMRs/Meta/withHyperMutated/Pan_Cancer/pElems/GBM_orig_pElmens.tsv" "../extdata/procInput/Mu_sd_Meta/elemType/Pan_Cancer_CADD6_elemTypeParams.tsv" "Pan_Cancer" 30 "Pan_Cancer" "../extdata/output/Meta/" FALSE FALSE 4 "Original"
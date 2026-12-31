########################## save gr ############################

rm(list = ls())
library(data.table)
library(rtracklayer)
library(dplyr)
source('main/functions_iDriver.R')


ann_VCF <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/annotated_mutation_file_furtherFilter.tsv')


ann_VCF <- ann_VCF %>%
  group_by(donorID) %>%
  mutate(
    cohort = {
      valid_cohort <- cohort[!is.na(cohort) & cohort != ""]
      
      if (length(valid_cohort) > 0) {
        replace(cohort, is.na(cohort) | cohort == "", valid_cohort[1])
      } else {
        rep("not_specified_inICGC", length(cohort))
      }
    }
  ) %>%
  ungroup()



dons <- fread('../extdata/procInput/donor_cohort_ICGCargo.tsv')
dons <- dons[,c("donor_id"       ,  "sample_id(s)", "cancer_type")]
colnames(dons) = c( "donorID", "sampleID", "cohort")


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
  cohort = ann_VCF$cohort,
  normal_AF = ann_VCF$normal_AF
)
strand(gr) <- Rle(rep("+", nrow(ann_VCF)))

# dir.create("../extdata/procInput/mut_ICGC/", showWarnings = F, recursive = T)
# save(gr, file = "../extdata/procInput/mut_ICGC/all_samples.RData")


########################## create mutData, donorInfo, ... ############################
map_muts <- function(gr, path_to_GEs, path_to_callable, element,callable_GE_train, 
                     count_blocks=TRUE, test=NULL, train=NULL){
  
  if (element == "test") {
    
    load(path_to_GEs)
    
    
    testGE_gr <- unlist(testGE)
    
    g <- names(testGE_gr)
    s <- strsplit(g, "[::]")
    GenomicElement <- unlist(lapply(s, function(x){x[1]}))
    
    lenElement <- width(testGE_gr)
    
    mcols(testGE_gr) <- DataFrame(mcols(testGE_gr), GenomicElement, lenElement)
    
    callable_GE <- relist(testGE_gr, testGE)
    lenElement_new <- sum(width(callable_GE))
    
  } else if (element == "train") {
    
    #callable_GE <- make_callable_trainGE(path_to_GEs, path_to_callable)
    callable_GE <- callable_GE_train
    lenElement_new <- sum(width(callable_GE))
  }
  
  
  
  ov <- findOverlaps(gr, callable_GE, ignore.strand = TRUE)
  
  # if we run this function for each element, length(unique(queryHits(ov))) is nMut and
  # length(unique(subjectHits(ov))) is number of mutated blocks. >>> ov <- findOverlaps(gr, testGE$`gc19_pc.cds::gencode::ARID1A::ENSG00000117713.13`, ignore.strand = TRUE)
  
  idx_gr <- queryHits(ov)
  idx_callable_GE <- subjectHits(ov)
  
  gr_mappedGE <- gr[idx_gr]
  
  GE_Mutated <- callable_GE[idx_callable_GE]  
  
  if (element == "test") {
    mcols(gr_mappedGE) <- DataFrame(mcols(gr_mappedGE), 
                                    GenomicElement=unique(mcols(GE_Mutated, level = "within")[,"GenomicElement"]), 
                                    elemenntLength = sum(mcols(GE_Mutated, level = "within")[,"lenElement"]),
                                    name = names(GE_Mutated))
  } else if (element == "train") {
    mcols(gr_mappedGE) <- DataFrame(mcols(gr_mappedGE), 
                                    name = names(GE_Mutated))
  }
  
  idx_completely_black <- which(lenElement_new == 0)
  
  
  
  if(length(idx_completely_black) != 0){
    lenElement_new <- lenElement_new[-idx_completely_black]
    callable_GE <- callable_GE[-idx_completely_black]
  }
  
  if (count_blocks) {
    
    GE_blocks <- unlist(callable_GE)
    
    ov_block <- findOverlaps(gr, GE_blocks, ignore.strand = TRUE)
    idx_gr_block <- queryHits(ov_block)
    idx_GE_block <- subjectHits(ov_block)
    
    gr_blocks_mappedGE <- gr[idx_gr_block]
    GE_blocks_mutated <- GE_blocks[idx_GE_block]
    
    mcols(gr_blocks_mappedGE) <- DataFrame(mcols(gr_blocks_mappedGE), 
                                           binID=names(GE_blocks_mutated),
                                           block_ID=paste0(names(GE_blocks_mutated), "**",1:length(gr_blocks_mappedGE)),
                                           block_length=width(GE_blocks_mutated))
    
    list(MAF_GE_mapped = gr_mappedGE, all_GEs_grl = callable_GE, 
         lenAllTests = lenElement_new, gr_blocks = gr_blocks_mappedGE)
  } else {
    list(MAF_GE_mapped = gr_mappedGE, all_GEs_grl = callable_GE, 
         lenAllTests = lenElement_new)
  }
  
}

get_ref_context <- function(genome, chr, position, context_range = 10){
  getSeq(genome, chr, start = position - context_range, end = position + context_range)
}

replace_second_char <- function(original_string, new_char, var_type) {
  if (!var_type %in% c('SNP', 'SNV')) {
    return(original_string)  # Return original if string is indel, mnv, ...
  }
  first_part <- substr(original_string, 1, 1)
  last_part <- substr(original_string, 3, nchar(original_string))
  new_string <- paste0(first_part, new_char, last_part)
  return(new_string)
}


generate_cohort_DonorID <- function(gr){
  
  info <- data.frame(table(gr$cohort, gr$D_id))
  colnames(info) <- c("cohort", "D_id", "freq")
  info <- info[info$freq !=0,]
  
  # Grouping by 'D_id' and aggregating the cohorts
  grouped_df <- info %>%
    group_by(D_id) %>%
    summarise(
      cohorts = paste(unique(cohort), collapse = ", "),
      freq = sum(freq)
    ) %>%
    ungroup()
  
  # Splitting the cohorts into two columns
  grouped_df <- grouped_df %>%
    separate(cohorts, into = c("cohort1", "cohort2"), sep = ", ", fill = "right", extra = "merge")
  
  grouped_df <- grouped_df[, c("D_id", "cohort1", "cohort2")]
  grouped_df
}


prepareMutData_icgc <- function(gr, path_to_GEs, path_to_callable){
  
  # load(path_gr)
  gr$var_ID <- paste0('M_', 1:length(gr))
  
  
  all_elements <- map_muts(gr, path_to_GEs, path_to_callable, element = 'test',
                           callable_GE_train = '', count_blocks = F)
  
  obs_Muts <- all_elements$MAF_GE_mapped
  
  genome <- BSgenome.Hsapiens.UCSC.hg19
  
  if (is.null(obs_Muts$Ref)) {
    
    obs_Muts$Ref <- as.character(get_ref_context(genome, as.character(seqnames(obs_Muts)), 
                                                 start(obs_Muts), 
                                                 context_range = 1))
    # names(obs_Muts$Ref) <- c()
  } else {
    obs_Muts$Ref <- toupper(substr(obs_Muts$Ref_cntxt, 10, 12))
  }
  
  if (is.null(obs_Muts$var_type)) {
    
    print('Determine varaiant type ---------')
    
    ref_len <- nchar(obs_Muts$ref_al)
    alt_len <- nchar(obs_Muts$alt_al)
    
    obs_Muts$var_type <- ifelse(
      ref_len == 1 & alt_len == 1, "SNV",
      ifelse(
        ref_len == alt_len, "MNV",
        "Indel"
      )
    )
    
  }
  
  obs_Muts$Alt <- mapply(replace_second_char, obs_Muts$Ref, obs_Muts$alt_al, obs_Muts$var_type)
  
  
  
  obs_Muts$Ref <- ifelse(!obs_Muts$var_type %in% c('SNP', 'SNV'), NA, obs_Muts$Ref)
  obs_Muts$Alt <- ifelse(!obs_Muts$var_type %in% c('SNP', 'SNV'), NA, obs_Muts$Alt)
  
  obs_Muts$triCntx <- paste0(obs_Muts$Ref, ' > ', obs_Muts$Alt)
  
  df <- as.data.frame(DataFrame(obs_Muts))
  
  
  mutData2 <- df[,c('D_id' ,
                    # 'sampleID', 
                    'name', 'Ref','Alt', 'triCntx', 'var_type', 
                    'GenomicElement', 'X.start', "var_ID", "elemenntLength" )]
  
  
  colnames(mutData2) <- c('donor_id',
                          # "sampleID", 
                          "PCAWG_ID", 'Ref','Alt', 'triCntx', 
                          'var_type', 'GenomicElement', 'position',
                          "var_ID", "elemenntLength")
  
  
  info2 <- data.frame(table(gr$cohort, gr$D_id))
  info2 <- info2[info2$Freq !=0,]
  colnames(info2) <- c("project_code", "donor_id", "freq")
  
  
  info2$HyperMut_donor <- (info2$freq/3000 >30)
  colnames(info2) <- c("cohort1", "D_id", "freq", "HyperMut_donor")
  
  cadd_scores <- df[,c("var_ID", "CADD_RawScore")]
  colnames(cadd_scores) <- c('var_ID', 'score')
  
  list('mutData' = mutData2,
       'donorInfo' = info2,
       'CADD_scores' = cadd_scores)
}

################################## Run #######################################

# Bronchus and lung                    Pancreas
# 192                         276
# Rectum                       Colon
# 285                         779
# Esophagus Kidney, except renal pelvis
# 920                         936


######## save iDriver input data #############

library(data.table)
library(rtracklayer)
library(readxl)
library(BSgenome.Hsapiens.UCSC.hg19)
library(dplyr)
library(tidyr)


path_to_GEs = "../extdata/procInput0/callable_testGE.RData"
path_to_callable = "../extdata/procInput0/callable_regenerated.bed"
# path_gr <- '../extdata/procInput/mut_ICGC/all_samples.RData'

mut_list <- prepareMutData_icgc(gr, path_to_GEs, path_to_callable)

dir.create('../extdata/procInput/iDriverInputs_ICGC/', recursive = T, showWarnings = F)
fwrite(mut_list$mutData, file = '../extdata/procInput/iDriverInputs_ICGC/mutData.tsv', sep = '\t')
fwrite(mut_list$donorInfo, file = '../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv', sep = '\t')
fwrite(mut_list$CADD_scores, file = '../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv', sep = '\t')

########################## Save response tables #########################
source('prepareInput/4_Functions_responseTable.R')
path_beds <- c('../../../../Projects/bahari_work/make_features/external/database/bins/proccessed/PCAWG_callable.bed6',
               '../../../../Projects/bahari_work/make_features/external/database/bins/proccessed/callable_intergenic_intervals_wo_pcawg.bed6')

path_donorInfo <- '../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv'
base_dir <- '../extdata/procInput/BMRs/ICGC/'

save_names = c('test_y', 'train_y')


# study = 'observed'

exclude_hyper_mutated =F
only_hyperMut_pancancer <- F

if (exclude_hyper_mutated ) {
  base_dir <- paste0(base_dir, 'rmHyperMutated/')
  
  cohorts = c("Breast", "Bronchus and lung", "Colon",  "Corpus uteri",               
              "Esophagus",  "Kidney, except renal pelvis", "Pan_Cancer",                 
              "Pancreas",  "Rectum")
} else {
  if (only_hyperMut_pancancer) {
    base_dir <- paste0(base_dir, 'OnlyHyperMutated/')
  } else {
    base_dir <- paste0(base_dir, 'withHyperMutated/')
    
    cohorts=c("Pan_Cancer"
              
    )
  }
  
}


for (cohort in cohorts) {
  
  print(cohort)
  path_out <- paste0(base_dir, cohort, '/')
  exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)
  
  project_code = cohort
  
  
  print(project_code)
  donor_info <- select_cohort(path_donorInfo,
                              cohort, exclude_lymph_melanoma,
                              exclude_hyper_mutated)
  gr_cohort <- gr[which(gr$D_id %in% donor_info$donor_id)]
  
  
  
  for(i in 1:length(path_beds)){
    save_responseTable(gr_cohort, path_beds[i], path_out, save_names[i])
  }
  print("************************files saved************************")
}

# Rscript main/iDriver.R "observed" "../extdata/procInput/iDriverInputs_ICGC/cadd_scores.tsv" "../extdata/procInput/BMRs/ICGC/withHyperMutated/Pan_Cancer/pElems/GBM_orig_pElmens.tsv" "../extdata/procInput/Mu_sd_ICGC/elemType/Pan_Cancer_CADD6_elemTypeParams.tsv" "Pan_Cancer" 30 "Pan_Cancer" "../extdata/output/ICGC/withHyper/betaRhoPancan_lengthCat_quartilesElemType/" FALSE FALSE 4 "Original"
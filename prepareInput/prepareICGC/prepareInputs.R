########################## save gr ############################

rm(list = ls())
library(data.table)
library(rtracklayer)
library(dplyr)
source('main/functions_iDriver.R')


ann_VCF <- do.call(rbind, 
                   lapply(list.files('../../../../Projects/bahari_work/ICGC_ARGO/hg19_MAFs/', 
                                     full.names = T), fread))


dons <- fread('../extdata/procInput/donor_cohort_ICGCargo.tsv')
dons <- dons[,c("donor_id"       ,  "sample_id(s)", "cancer_type")]
colnames(dons) = c( "donorID", "sampleID", "cohort")

colnames(ann_VCF)


setDT(ann_VCF)
setDT(dons)

ann_VCF <- merge(
  ann_VCF,
  dons,
  by.x = c("DONOR", "SAMPLE"),
  by.y = c("donorID", "sampleID"),
  all.x = TRUE,
  sort = FALSE
)

# Keep only somatic variants
ann_VCF_somatic <- ann_VCF[popAFthr_0001 == "Somatic"]
ann_VCF <- ann_VCF_somatic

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
  D_id = ann_VCF$DONOR,
  sampleID = ann_VCF$SAMPLE,
  cohort = ann_VCF$cohort,
  var_ID = ann_VCF$V3,
  mean_AF = ann_VCF$mean_AF,
  max_AF = ann_VCF$max_AF
  
)
strand(gr) <- Rle(rep("+", nrow(ann_VCF)))

# dir.create("../extdata/procInput/mut_ICGC/", showWarnings = F, recursive = T)
# save(gr, file = "../extdata/procInput/mut_ICGC/all_samples.RData")

###################################################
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
  
  
  # gr$var_ID <- paste0('M_', 1:length(gr))
  
  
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
                    'GenomicElement', 'X.start', "var_ID", "elemenntLength",
                    'mean_AF',    'max_AF')]
  
  
  colnames(mutData2) <- c('donor_id',
                          # "sampleID", 
                          "PCAWG_ID", 'Ref','Alt', 'triCntx', 
                          'var_type', 'GenomicElement', 'position',
                          "var_ID", "elemenntLength",
                          'mean_AF',    'max_AF')
  
  info2 <- data.frame(table(gr$cohort, gr$D_id))
  info2 <- info2[info2$Freq !=0,]
  colnames(info2) <- c("project_code", "donor_id", "freq")
  
  
  info2$HyperMut_donor <- (info2$freq/3000 >30)
  colnames(info2) <- c("cohort1", "D_id", "freq", "HyperMut_donor")
  
  cadd_scores <- df[,c("var_ID", "CADD_RawScore")]
  colnames(cadd_scores) <- c('var_ID', 'score')
  
  mutData2$GenomicElement <- unlist(mutData2$GenomicElement, use.names = FALSE)
  
  
  ####################### add some NA scores for icgc ###########################
  CADDs <- cadd_scores
  na_scores=fread('../extdata/rawInput/remaining_NAs.tsv')
  na_scores <- na_scores[, .(var_ID = V3, RawScore)]
  
  setDT(CADDs)
  setDT(na_scores)
  
  
  na_scores <- na_scores[, .(var_ID, RawScore)]
  
  CADDs[na_scores, on = "var_ID",
        score := fifelse(is.na(score), i.RawScore, score)]
  
  ##################################################
  
  list('mutData' = mutData2,
       'donorInfo' = info2,
       'CADD_scores' = cadd_scores)
}

################################## Run #######################################

# Bronchus and lung                    Pancreas
# 192                         178
# Rectum                       Colon
# 285                         779
# Esophagus Kidney, except renal pelvis
# 824                         936

library(data.table)
library(rtracklayer)
library(readxl)
library(BSgenome.Hsapiens.UCSC.hg19)
library(dplyr)
library(tidyr)

######## save iDriver input data #############
path_to_GEs = "../extdata/procInput0/callable_testGE.RData"
path_to_callable = "../extdata/procInput0/callable_regenerated.bed"

mut_list <- prepareMutData_icgc(gr, path_to_GEs, path_to_callable)

dir.create('../extdata/procInput/iDriverInputs_ICGC_final/', recursive = T, showWarnings = F)
fwrite(mut_list$mutData, file = '../extdata/procInput/iDriverInputs_ICGC_final/mutData.tsv', sep = '\t')
fwrite(mut_list$donorInfo, file = '../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv', sep = '\t')
fwrite(mut_list$CADD_scores, file = '../extdata/procInput/iDriverInputs_ICGC_final/cadd_scores.tsv', sep = '\t')

####################### save response table #####################
rm(list = ls())
library(data.table)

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


# x <- fread('../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv')
# pcawg <- fread('../extdata/procInput/iDriverInputs/donorInfo_withSamples.tsv')
# 
# x$in_pcawg <- x$D_id %in% pcawg$D_id
# fwrite(x, file = '../extdata/procInput/iDriverInputs_ICGC/donorInfo.tsv', sep = '\t')
# cohorts <- unique(x$cohort1)



path_beds <- c('../../../../Projects/bahari_work/make_features/external/database/bins/proccessed/PCAWG_callable.bed6',
               '../../../../Projects/bahari_work/make_features/external/database/bins/proccessed/callable_intergenic_intervals_wo_pcawg.bed6')

path_donorInfo <- '../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv'

base_dir <- '../extdata/procInput/BMRs/ICGC_final/'

save_names = c('test_y', 'train_y')


study = 'observed'

exclude_hyper_mutated =T
only_hyperMut_pancancer <- F
# load(path_to_gr)


if (exclude_hyper_mutated ) {
  base_dir <- paste0(base_dir, 'rmHyperMutated/')
  
  cohorts=c('Kidney, except renal pelvis',
            'Esophagus', 
            'Colon', 'Rectum', 'Pancreas',
            'Bronchus and lung', 'Breast',
            'Corpus uteri' , 'less_than_100')
  
} else {
  base_dir <- paste0(base_dir, 'withHyperMutated/')
  
  cohorts=c('Kidney, except renal pelvis',
            'Esophagus', 'Colon', 'Rectum',
            'Pancreas','Bronchus and lung',
            'Breast', 'Corpus uteri', 'less_than_100')
  
  
}


select_cohort <- function(path_donorInfo, 
                          cohort, exclude_lymph_melanoma = TRUE,
                          exclude_hyper_mutated = TRUE,
                          only_hyperMut_pancancer = FALSE){
  
  donorInfo <- fread(path_donorInfo)
  pcawg_don <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
  donorInfo <- donorInfo[!donorInfo$D_id %in% pcawg_don$D_id,]
  
  if (only_hyperMut_pancancer) {
    donorInfo <- donorInfo[which(donorInfo$HyperMut_donor),]
  } else {
    if (exclude_lymph_melanoma) {
      exceptions <- c("Skin-Melanoma", "SKCM-US",
                      "Lymph-NOS", 
                      "Lymph-CLL", "CLLE-ES",
                      "Lymph-BNHL", "MALY-DE", "DLBC-US")
      donorInfo <- donorInfo[-which(donorInfo$cohort1 %in% exceptions),] # 2279 donors
    }
    
    if (exclude_hyper_mutated) {
      donorInfo <- donorInfo[which(!donorInfo$HyperMut_donor),] 
    }
    
    
    
  }
  
  if (cohort == "less_than_100") {
    donorInfo <- as.data.frame(donorInfo)
    donorInfo <- donorInfo[which(!donorInfo$cohort1 %in% c('Kidney, except renal pelvis',
                                                           'Esophagus', 'Colon',
                                                           'Rectum', 'Pancreas',
                                                           'Bronchus and lung', 'Breast',
                                                           'Corpus uteri') ),]
    
  } else if (!cohort %in% c('Pan_Cancer', 'Pancan-no-skin-melanoma-lymph')) {
    if (grepl('subsample', cohort)) {
      donorInfo <- donorInfo[which(donorInfo$subsample_id == cohort),]
    } else {
      donorInfo <- donorInfo[which(donorInfo$cohort1 == cohort),]
    }
    
  } 
  
  if ('sampleID' %in% colnames(donorInfo)) {
    donorInfo <- donorInfo[,c('sampleID', "D_id","freq" )]
    colnames(donorInfo) <- c('sampleID', 'donor_id', 'totalMutNrs')
  } else {
    donorInfo <- donorInfo[,c("D_id","freq" )]
    colnames(donorInfo) <- c('donor_id', 'totalMutNrs')
  }
  
  donorInfo
  
  
  
}

library(rtracklayer)

for (cohort in cohorts) {
  
  print(cohort)
  path_out <- paste0(base_dir, cohort, '/')
  exclude_lymph_melanoma = ifelse(cohort == 'Pancan-no-skin-melanoma-lymph', T, F)
  
  project_code = cohort
  
  
  print(project_code)
  donor_info <- select_cohort(path_donorInfo,
                              cohort, exclude_lymph_melanoma,
                              exclude_hyper_mutated)
  
  print(dim(donor_info))
  exclude_in_pcawg <- fread(path_donorInfo)
  exclude_in_pcawg <- exclude_in_pcawg[exclude_in_pcawg$in_pcawg,]
  donor_info <- donor_info[!donor_info$donor_id %in% exclude_in_pcawg$D_id,]
  
  gr_cohort <- gr[which(gr$D_id %in% donor_info$donor_id)]
  
  
  
  for(i in 1:length(path_beds)){
    save_responseTable(gr_cohort, path_beds[i], path_out, save_names[i])
  }
  print("************************files saved************************")
}


######################################## save pElems ##########################################
rm(list = ls())

library(data.table)
library(dplyr)


prepare_predRate_df <- function(path_predRate, path_test_Y){
  predRate <- fread(path_predRate)
  colnames(predRate)[which(colnames(predRate) %in% c('binID', 'ELT'))] <- 'binID'
  # colnames(predRate)[which(colnames(predRate) %in% c('length', 'ELT_SIZE'))] <- 'length'
  
  if (c('nMut') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('nMut'))] <- 'nMut0'
    
  }
  if (c('nSample') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('nSample'))] <- 'nSample0'
    
  }
  
  if (c('length') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('length'))] <- 'length0'
    
  }
  test_y <- fread(path_test_Y)
  
  df <- left_join(test_y, predRate, by = 'binID')
  predCol <- which(colnames(df) %in% c('predRate', 'pred_rates'))
  
  
  colnames(df)[predCol] <- 'predRate'
  N = df$N
  len = df$length
  
  predRate = df$predRate
  df$raw_nPred = predRate * len * N
  # df$obsRate = df$nMut/(df$length * df$N)
  # df$nPred <- pmin(df$nMut, df$raw_nPred)
  df$nPred <- df$raw_nPred
  df
}

hypermut_status= 'rmHyperMutated'  #'withHyperMutated'  
cohort = 'Pan_Cancer'

path_test_Y <- paste0('../extdata/procInput/BMRs/ICGC_final/', hypermut_status, '/Pan_Cancer/test_y.tsv')
path_predRate <- paste0('../extdata/procInput/BMRs/ICGC_final/', hypermut_status, '/Pan_Cancer/eMET/eMET_100_predTest.tsv')


save_name = paste0('../extdata/procInput/BMRs/ICGC_final/', hypermut_status, '/', cohort, '/pElems/eMET_orig_pElmens.tsv')


donor_info1 <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
donor_info2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv')

donor_info <- donor_info2[!donor_info2$D_id %in% donor_info1$D_id,]
dim(donor_info)

if(hypermut_status == 'rmHyperMutated'){
  donor_info <- donor_info[!donor_info$HyperMut_donor,]
  
}

donor_info <- donor_info[,c( "D_id", "freq")]
colnames(donor_info) <- c('donor_id', 'totalMutNrs')


mutData <- fread('../extdata/procInput/iDriverInputs_ICGC_final/mutData.tsv')
mutData <- mutData[mutData$donor_id %in% donor_info$donor_id,]
mutData <- mutData[mutData$GenomicElement %in%  c("gc19_pc.cds", "enhancers", "gc19_pc.3utr",
              "gc19_pc.5utr", "gc19_pc.promCore"),]
# Add pElement to mutData
predRates <- prepare_predRate_df(path_predRate, path_test_Y)
# mutData <- data.frame(mutData)
df <- donor_info
df <- df[!duplicated(df),]

all_cohort_mutsNr <- sum(df$totalMutNrs)
predRates$pElement <- predRates$nPred/all_cohort_mutsNr

mutData <- left_join(mutData, predRates, by = c('PCAWG_ID' = 'binID'))

pElem_df <- mutData[,c("PCAWG_ID", "nMut", "length", "N", "predRate", "nPred", "pElement")]
pElem_df <- pElem_df[!duplicated(pElem_df),]

dir_path <- dirname(save_name)
dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)

fwrite(pElem_df, file = save_name, sep = '\t')

################################ Run iDriver ###########################################
# nohup Rscript main/iDriver.R "observed" "../extdata/procInput/iDriverInputs_ICGC_final/cadd_scores.tsv" "../extdata/procInput/BMRs/ICGC_final/withHyperMutated/Pan_Cancer/pElems/eMET_orig_pElmens.tsv" "../extdata/procInput/MuSd_ICGC_final/Pan_Cancer_CADD6_elemTypeParams.tsv" "Pan_Cancer" 30 "Pan_Cancer" "../extdata/output/ICGC_final/withHyper/" FALSE FALSE 4 "Original"
# nohup Rscript main/iDriver.R "observed" "../extdata/procInput/iDriverInputs_ICGC_final/cadd_scores.tsv" "../extdata/procInput/BMRs/ICGC_final/rmHyperMutated/Pan_Cancer/pElems/eMET_orig_pElmens.tsv" "../extdata/procInput/MuSd_ICGC_final/Pan_Cancer_CADD6_elemTypeParams.tsv" "Pan_Cancer" 30 "Pan_Cancer" "../extdata/output/ICGC_final/rmHyper/" FALSE TRUE 4 "Original" "../extdata/output/ICGC_final/withHyper/observed_Pan_Cancer.tsv"
################################ Save ICGC pancancer responseTab ########################################
rm(list = ls())

library(data.table)
library(dplyr)

# Y='test_y.tsv'
Y='train_y.tsv'

basedir <- '../extdata/procInput/BMRs/ICGC_final/withHyperMutated/'

files <- list.files(basedir, full.names = T)
files <- files[!grepl('Pan_Cancer', files)]
dt <- lapply(files,
             function(s){
               res=fread(paste0(s, '/', Y))
               res
             })

by_cols <- c("binID", "length")


x <- full_join(dt[[1]], dt[[2]], by = by_cols)

for (i in 3:length(dt)) {
  x <- full_join(x, dt[[i]], by = by_cols)
  
}

nMut_cols <- grep('nMut', colnames(x)) 
nSample_cols <- grep('nSample', colnames(x)) 
N_cols <- grep('N', colnames(x)) 

x <- as.data.frame(x)
y <- x[, which(colnames(x) %in% by_cols)]


y$nMut <- rowSums(x[, nMut_cols], na.rm = TRUE)
y$nSample <- rowSums(x[, nSample_cols], na.rm = TRUE)
y$N <- rowSums(x[, N_cols], na.rm = TRUE)

"Pan_Cancer" 
dir.create(paste0(basedir, '/Pan_Cancer/'), recursive = T, showWarnings = F)

# Save the pan-cancer table
fwrite(
  y,
  # file = paste0(basedir, '/Pan_Cancer/test_y.tsv'),
  file = paste0(basedir, '/Pan_Cancer/train_y.tsv'),
  sep = "\t"
)

# nohup python -u  RUN_BMR.py configs/sim_setting_intergenic.ini > ../icgc_intg &

################################################ save Mu-Sd (ICGC) #############################################
rm(list = ls())

library(data.table)
library(dplyr)
library(nlme)

source('main/functions_iDriver.R')

retriev_element_specific_scoreParams <- function(df, excludeDrivers){
  elements <- c("gc19_pc.cds", "enhancers", "gc19_pc.3utr",
                "gc19_pc.5utr", "gc19_pc.promCore", "gc19_pc.ss",
                "lncrna.ncrna", "lncrna.promCore")
  
  if (excludeDrivers) {
    dr <- fread('data/drivers.csv') # ann_PCAWG_ID_complement_2025_cancerTypes.csv
    
    nonDrivers <- unique(dr[!(dr$in_CGC | dr$in_CGC_literature | dr$in_CGC_new | dr$in_oncoKB | dr$in_pcawg), ]$PCAWG_IDs)
    df <- data.frame(df)
    df <- df[which(df$PCAWG_ID %in% nonDrivers),]
  }
  
  
  params <- c()
  for (i in 1:length(elements)) {
    
    elem <- df[which(as.character(df$GenomicElement) == elements[i]),]
    scores <- elem$score
    elem_scores <- as.numeric(unlist(scores))
    Mu_0 <- mean(elem_scores, na.rm=T)
    sd_0 <- sd(elem_scores, na.rm=T)
    
    param <- c(Mu_0, sd_0)
    params <- rbind(params, param)
  }
  
  params <- data.frame(params)
  colnames(params) <- c('Mu', 'sd')
  params$GenomicElement <- elements
  rownames(params) <- c()
  
  params
}

donorInfo1 <- select_cohort('../extdata/procInput/iDriverInputs/donorInfo.tsv',
                            cohort = 'Pan_Cancer',
                            exclude_lymph_melanoma=F,
                            exclude_hyper_mutated=F)

donorInfo2 <- data.frame(fread('../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv'))
donorInfo2 <- donorInfo2[!donorInfo2$D_id %in% donorInfo1$donor_id,]
dim(donorInfo2)
colnames(donorInfo2) <- c("cohort1",        "donor_id"  ,         "totalMutNrs"    ,       "HyperMut_donor" )
donorInfo2 <- donorInfo2[,c("donor_id"  ,         "totalMutNrs")]


mutData = create_per_cohort_MutData(donorInfo2, 
                                     '../extdata/procInput/iDriverInputs_ICGC_final/mutData.tsv', 
                                     '../extdata/procInput/iDriverInputs_ICGC_final/cadd_scores.tsv')

elemTypeParams <- retriev_element_specific_scoreParams(mutData, excludeDrivers=T)

x <- left_join(mutData, elemTypeParams, by = 'GenomicElement')
x <- x[,c('PCAWG_ID', 'Mu', 'sd')]
x= x[!duplicated(x),]

score_method <- 'CADD6'
cohort = 'Pan_Cancer'
save_dir <- '../extdata/procInput/MuSd_ICGC_final/'
dir.create(save_dir, showWarnings = F, recursive = T)
path_save <- paste0(save_dir, cohort, '_', score_method,'_elemTypeParams.tsv')

fwrite(x, file = path_save, sep = '\t')





################################ Save Super-pancancer responseTab ########################################
rm(list = ls())

library(data.table)
library(dplyr)

# pan1 <- fread('../extdata/procInput/BMRs/observed/withHyperMutated/Pan_Cancer/test_y.tsv')
# pan2 <- fread('../extdata/procInput/BMRs/ICGC_final/withHyperMutated/Pan_Cancer/test_y.tsv')
# pan1 <- fread('../extdata/procInput/BMRs/observed/withHyperMutated/Pan_Cancer/train_y.tsv')
# pan2 <- fread('../extdata/procInput/BMRs/ICGC_final/withHyperMutated/Pan_Cancer/train_y.tsv')

# pan1 <- fread('../extdata/procInput/BMRs/observed/rmHyperMutated/Pan_Cancer/train_y.tsv')
# pan2 <- fread('../extdata/procInput/BMRs/ICGC_final/rmHyperMutated/Pan_Cancer/train_y.tsv')
pan1 <- fread('../extdata/procInput/BMRs/observed/rmHyperMutated/Pan_Cancer/test_y.tsv')
pan2 <- fread('../extdata/procInput/BMRs/ICGC_final/rmHyperMutated/Pan_Cancer/test_y.tsv')



by_cols <- c("binID", "length")
x <- full_join(pan1, pan2, by = by_cols)

nMut_cols <- grep('nMut', colnames(x)) 
nSample_cols <- grep('nSample', colnames(x)) 
N_cols <- grep('N', colnames(x)) 

x <- as.data.frame(x)
y <- x[, which(colnames(x) %in% by_cols)]


y$nMut <- rowSums(x[, nMut_cols], na.rm = TRUE)
y$nSample <- rowSums(x[, nSample_cols], na.rm = TRUE)
y$N <- rowSums(x[, N_cols], na.rm = TRUE)

dir.create('../extdata/procInput/BMRs/superPancancer_final/withHyperMutated/Pan_Cancer/', recursive = T, showWarnings = F)
# fwrite(y, file = '../extdata/procInput/BMRs/superPancancer_final/withHyperMutated/Pan_Cancer/test_y.tsv', sep = '\t')
# fwrite(y, file = '../extdata/procInput/BMRs/superPancancer_final/withHyperMutated/Pan_Cancer/train_y.tsv', sep = '\t')

dir.create('../extdata/procInput/BMRs/superPancancer_final/rmHyperMutated/Pan_Cancer/', recursive = T, showWarnings = F)
# fwrite(y, file = '../extdata/procInput/BMRs/superPancancer_final/rmHyperMutated/Pan_Cancer/train_y.tsv', sep = '\t')
fwrite(y, file = '../extdata/procInput/BMRs/superPancancer_final/rmHyperMutated/Pan_Cancer/test_y.tsv', sep = '\t')

################################################ save Mu-Sd #############################################
rm(list = ls())

library(data.table)
library(dplyr)
library(nlme)

source('main/functions_iDriver.R')

retriev_element_specific_scoreParams <- function(df, excludeDrivers){
  elements <- c("gc19_pc.cds", "enhancers", "gc19_pc.3utr",
                "gc19_pc.5utr", "gc19_pc.promCore", "gc19_pc.ss",
                "lncrna.ncrna", "lncrna.promCore")
  
  if (excludeDrivers) {
    dr <- fread('data/drivers.csv') # ann_PCAWG_ID_complement_2025_cancerTypes.csv
    
    nonDrivers <- unique(dr[!(dr$in_CGC | dr$in_CGC_literature | dr$in_CGC_new | dr$in_oncoKB | dr$in_pcawg), ]$PCAWG_IDs)
    df <- data.frame(df)
    df <- df[which(df$PCAWG_ID %in% nonDrivers),]
  }
  
  
  params <- c()
  for (i in 1:length(elements)) {
    
    elem <- df[which(as.character(df$GenomicElement) == elements[i]),]
    scores <- elem$score
    elem_scores <- as.numeric(unlist(scores))
    Mu_0 <- mean(elem_scores, na.rm=T)
    sd_0 <- sd(elem_scores, na.rm=T)
    
    param <- c(Mu_0, sd_0)
    params <- rbind(params, param)
  }
  
  params <- data.frame(params)
  colnames(params) <- c('Mu', 'sd')
  params$GenomicElement <- elements
  rownames(params) <- c()
  
  params
}

donorInfo1 <- select_cohort('../extdata/procInput/iDriverInputs/donorInfo.tsv',
                            cohort = 'Pan_Cancer',
                            exclude_lymph_melanoma=F,
                            exclude_hyper_mutated=F)

donorInfo2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv')
donorInfo2 <- donorInfo2[!donorInfo2$D_id %in% donorInfo1$D_id,]

colnames(donorInfo2) <- c("cohort1",        "donor_id"  ,         "totalMutNrs"    ,       "HyperMut_donor"  )
donorInfo2 <- donorInfo2[,c("donor_id"  ,         "totalMutNrs")]

mutData1 = create_per_cohort_MutData(donorInfo1, 
                                     '../extdata/procInput/iDriverInputs/mutData.tsv', 
                                     '../extdata/procInput/iDriverInputs/cadd_scores.tsv')

mutData2 = create_per_cohort_MutData(donorInfo2, 
                                     '../extdata/procInput/iDriverInputs_ICGC_final/mutData.tsv', 
                                     '../extdata/procInput/iDriverInputs_ICGC_final/cadd_scores.tsv')

mutData <- rbind(mutData1,mutData2, fill=TRUE)
elemTypeParams <- retriev_element_specific_scoreParams(mutData, excludeDrivers=T)

x <- left_join(mutData, elemTypeParams, by = 'GenomicElement')
x <- x[,c('PCAWG_ID', 'Mu', 'sd')]
x= x[!duplicated(x),]

score_method <- 'CADD6'
cohort = 'Pan_Cancer'
save_dir <- '../extdata/procInput/MuSd_metaCohort_final/'
dir.create(save_dir, showWarnings = F, recursive = T)
path_save <- paste0(save_dir, cohort, '_', score_method,'_elemTypeParams.tsv')

fwrite(x, file = path_save, sep = '\t')


######################################## save pElems ##########################################
rm(list = ls())

library(data.table)
library(dplyr)


prepare_predRate_df <- function(path_predRate, path_test_Y){
  predRate <- fread(path_predRate)
  colnames(predRate)[which(colnames(predRate) %in% c('binID', 'ELT'))] <- 'binID'
  # colnames(predRate)[which(colnames(predRate) %in% c('length', 'ELT_SIZE'))] <- 'length'
  
  if (c('nMut') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('nMut'))] <- 'nMut0'
    
  }
  if (c('nSample') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('nSample'))] <- 'nSample0'
    
  }
  
  if (c('length') %in% colnames(predRate)) {
    colnames(predRate)[which(colnames(predRate) %in% c('length'))] <- 'length0'
    
  }
  test_y <- fread(path_test_Y)
  
  df <- left_join(test_y, predRate, by = 'binID')
  predCol <- which(colnames(df) %in% c('predRate', 'pred_rates'))
  
  
  colnames(df)[predCol] <- 'predRate'
  N = df$N
  len = df$length
  
  predRate = df$predRate
  df$raw_nPred = predRate * len * N
  # df$obsRate = df$nMut/(df$length * df$N)
  # df$nPred <- pmin(df$nMut, df$raw_nPred)
  df$nPred <- df$raw_nPred
  df
}

hypermut_status='rmHyperMutated'  #    'withHyperMutated'
cohort = 'Pan_Cancer'

path_test_Y <- paste0('../extdata/procInput/BMRs/superPancancer_final/', hypermut_status, '/Pan_Cancer/test_y.tsv')
path_predRate <- paste0('../extdata/procInput/BMRs/superPancancer_final/', hypermut_status, '/Pan_Cancer/eMET/eMET_100_predTest.tsv')


save_name = paste0('../extdata/procInput/BMRs/superPancancer_final/', hypermut_status, '/', cohort, '/pElems/eMET_orig_pElmens.tsv')


donor_info1 <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
donor_info2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv')
donor_info2 <- donor_info2[!donor_info2$D_id %in% donor_info1$D_id,]

if(hypermut_status == 'rmHyperMutated'){
  donor_info1 <- donor_info1[!donor_info1$HyperMut_donor,]
  donor_info2 <- donor_info2[!donor_info2$HyperMut_donor,]
}

donor_info1 <- donor_info1[,c( "D_id", "freq")]
donor_info2 <- donor_info2[,c( "D_id", "freq")]
colnames(donor_info1) <- c('donor_id', 'totalMutNrs')
colnames(donor_info2) <- c('donor_id', 'totalMutNrs')

mutData1 <- fread('../extdata/procInput/iDriverInputs/mutData.tsv')
mutData1 <- left_join(donor_info1, mutData1)

mutData2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/mutData.tsv')
mutData2 <- left_join(donor_info2, mutData2)

mutData <- rbind(mutData2, mutData1,  fill=TRUE)

# Add pElement to mutData
predRates <- prepare_predRate_df(path_predRate, path_test_Y)
mutData <- data.frame(mutData)
df <- mutData[,c('donor_id', 'totalMutNrs')]
df <- df[!duplicated(df),]

all_cohort_mutsNr <- sum(df$totalMutNrs)
predRates$pElement <- predRates$nPred/all_cohort_mutsNr

mutData <- left_join(mutData, predRates, by = c('PCAWG_ID' = 'binID'))

pElem_df <- mutData[,c("PCAWG_ID", "nMut", "length", "N", "predRate", "nPred", "pElement")]
pElem_df <- pElem_df[!duplicated(pElem_df),]

dir_path <- dirname(save_name)
dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)

fwrite(pElem_df, file = save_name, sep = '\t')

############################################## Run iDriver ###############################################
rm(list = ls())

source('main/functions_iDriver.R')
hypermut_status = 'rmHyperMutated'  #   'withHyperMutated' 
cohort='Pan_Cancer'
save_name = 'iDriver_SuperPancan_final'
save_dir <- paste0('../extdata/output/SuperPancan_final/', hypermut_status, '/', cohort, '/')


path_Mu_sd <- '../extdata/procInput/MuSd_metaCohort_final/Pan_Cancer_CADD6_elemTypeParams.tsv'
path_pElem <- paste0('../extdata/procInput/BMRs/superPancancer_final/',hypermut_status ,'/Pan_Cancer/pElems/eMET_orig_pElmens.tsv')

create_superPancan_MutData <- function(hypermut_status){
  
  donor_info1 <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
  donor_info2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv')
  donor_info2 <- donor_info2[!donor_info2$D_id %in% donor_info1$D_id,]
  
  if(hypermut_status == 'rmHyperMutated'){
    donor_info1 <- donor_info1[!donor_info1$HyperMut_donor,]
    donor_info2 <- donor_info2[!donor_info2$HyperMut_donor,]
  }
  
  donor_info1 <- donor_info1[,c( "D_id", "freq")]
  donor_info2 <- donor_info2[,c( "D_id", "freq")]
  colnames(donor_info1) <- c('donor_id', 'totalMutNrs')
  colnames(donor_info2) <- c('donor_id', 'totalMutNrs')
  
  
  mutData1 <- fread('../extdata/procInput/iDriverInputs/mutData.tsv')
  mutData1 <- left_join(donor_info1, mutData1)
  
  mutData2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/mutData.tsv')
  mutData2 <- left_join(donor_info2, mutData2)
  mutData2 <- mutData2[,c("donor_id", "totalMutNrs", "PCAWG_ID", "Ref",
                          "Alt", "triCntx", "var_type", "GenomicElement",
                          "position", "var_ID",  "elemenntLength")]
  mutData <- rbind(mutData2, mutData1)
  
  
  Scores1 <- fread('../extdata/procInput/iDriverInputs/cadd_scores.tsv')
  Scores2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/cadd_scores.tsv')
  
  Scores <- rbind(Scores1, Scores2)
  
  mutData <- left_join(mutData, Scores, by = 'var_ID')
  
}


donorInfo_create <- function(hypermut_status){
  
  donor_info1 <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
  donor_info2 <- fread('../extdata/procInput/iDriverInputs_ICGC_final/donorInfo.tsv')
  donor_info2 <- donor_info2[!donor_info2$D_id %in% donor_info1$D_id,]
  
  if(hypermut_status == 'rmHyperMutated'){
    donor_info1 <- donor_info1[!donor_info1$HyperMut_donor,]
    donor_info2 <- donor_info2[!donor_info2$HyperMut_donor,]
  }
  
  donor_info1 <- donor_info1[,c( "D_id", "freq")]
  donor_info2 <- donor_info2[,c( "D_id", "freq")]
  colnames(donor_info1) <- c('donor_id', 'totalMutNrs')
  colnames(donor_info2) <- c('donor_id', 'totalMutNrs')
  
  donorInfo <- rbind(donor_info1, donor_info2)
  donorInfo
}



iDriver_superPancan <- function(hypermut_status, 
                                path_Mu_sd, path_pElem,
                                save_name, n_cores = 30,
                                cohort= 'Pan_Cancer',
                                save_dir, 
                                n = 4, iDriver_variation= 'Original',
                                cancer_specific_params = NULL ){
  
  
  
  create_IndvLvl_geneInfo_superPancan <- function(hypermut_status, 
                                                  path_Mu_sd, path_pElem){
    
    mutData = create_superPancan_MutData(hypermut_status)
    
    # add Method specific parameters to mutData
    completeMutDat <- add_methodSpecific_params(mutData, path_Mu_sd, path_pElem)
    completeMutDat <- completeMutDat[!grepl('lncrna.ncrna', completeMutDat$PCAWG_ID),]
    completeMutDat <- completeMutDat[!grepl('lncrna.promCore', completeMutDat$PCAWG_ID),]
    completeMutDat <- completeMutDat[!grepl('gc19_pc.ss', completeMutDat$PCAWG_ID),]
    
    print(paste0('# NAs for pElem that were excluded from analysis: ', sum(is.na(completeMutDat$pElement))))
    completeMutDat <- completeMutDat[which(!is.na(completeMutDat$pElement)),]
    
    completeMutDat <- completeMutDat[!duplicated(completeMutDat),]
    
    gene_groups <- completeMutDat %>% group_by(PCAWG_ID)
    gene_groups <- group_split(gene_groups)
    
    IDs <- unlist(lapply(gene_groups, function(s){
      unique(s$PCAWG_ID)
    }))
    
    names(gene_groups) <- IDs
    gene_groups
  }
  
  
  indvLvl_geneInfo <- create_IndvLvl_geneInfo_superPancan(hypermut_status,
                                                          path_Mu_sd, path_pElem)
  print(length(indvLvl_geneInfo))
  
  included_IDs <- fread(path_Mu_sd)
  included_IDs <- included_IDs[!grepl('lncrna.ncrna', included_IDs$PCAWG_ID),]
  included_IDs <- included_IDs[!grepl('lncrna.promCore', included_IDs$PCAWG_ID),]
  
  indvLvl_geneInfo <- indvLvl_geneInfo[which(names(indvLvl_geneInfo) %in% included_IDs$PCAWG_ID)]
  print(length(indvLvl_geneInfo))
  
  donorInfo <- donorInfo_create(hypermut_status)
  
  if (is.null(cancer_specific_params)) {
    
    print('Calculating p-values using cancer-specific parameters...')
    
    p_vals <- compute_iDriver_pVals(n, donorInfo, indvLvl_geneInfo, n_cores, iDriver_variation)
  } else {
    
    print('We are using precalculated params for this cohort:')
    precalcParams <- fread(cancer_specific_params)
    precalcParams <- precalcParams[,c('PCAWG_ID', 'alpha', 'beta', 'rho', "length_category", "n4var")]
    
    p_vals <- compute_iDriver_pVals_preCalacParams(n, donorInfo, indvLvl_geneInfo, n_cores, precalcParams, iDriver_variation)
    
  }
  
  
  
  
  p_vals$pvals <- as.numeric(p_vals$pvals)
  p_vals <- p_vals[order(p_vals$pvals),]
  
  path_save = paste0(save_dir, save_name, ".tsv")
  dir.create(save_dir, showWarnings = F, recursive = T)
  fwrite(p_vals, file = path_save, sep = '\t')
  
}


# iDriver_superPancan(hypermut_status, path_Mu_sd, path_pElem,
#                     save_name, n_cores = 25, cohort,
#                     save_dir, n = 4, iDriver_variation= 'Original')


iDriver_superPancan(hypermut_status, path_Mu_sd, path_pElem,
                    save_name, n_cores = 30, cohort,
                    save_dir, n = 4, iDriver_variation= 'Original',
                    cancer_specific_params = '../extdata/output/SuperPancan_final/withHyperMutated/Pan_Cancer/iDriver_SuperPancan_final.tsv')


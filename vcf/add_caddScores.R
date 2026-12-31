############################################## Y snvs ###################################################
rm(list = ls())

library(data.table)
library(dplyr)
library(seqminer)
library(doParallel)

path_mut_cadd <- '../extdata/rawInput/cadd/whole_genome_SNVs.tsv.gz'
vcf_all <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_snvs_unique.vcf.gz')
vcf <- vcf_all[vcf_all$V1 == 'Y',]
vcf <- vcf[nchar(vcf$V4) == 1,]

path_save_Scores <- '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/offlineScores_SNVs/justY/'

library(rtracklayer)
convert_to_X_PAR_snvs <- function(all_vars) {
  
  Y_vars <- all_vars[all_vars$V1 == "Y",]
  print(paste0('Total number of variants on Y chromosome: ', nrow(Y_vars)))
  print('**************************')
  
  Y_vars$V3 <- '.'
  Y_vars <- Y_vars[!duplicated(Y_vars),]
  Y_vars$ID <- paste0('varID_Y', 1:nrow(Y_vars))
  
  
  gr <- GenomicRanges::GRanges(seqnames = "chrY", 
                               IRanges::IRanges(start = Y_vars$V2,
                                                width = nchar(Y_vars$V4)),
                               ref_al = Y_vars$V4,
                               alt_al = Y_vars$V5,
                               D_id = Y_vars$V3
  )
  
  strand(gr) <- Rle(rep("+", nrow(Y_vars)))
  
  # Define the PAR regions on Y and corresponding X regions
  PAR1_Y <- IRanges(start = 10001, end = 2649520)
  PAR2_Y <- IRanges(start = 59034050, end = 59373566)
  PAR1_X_start <- 60001
  PAR2_X_start <- 154931044
  
  seqnames <- as.character(seqnames(gr))
  starts <- start(gr)
  ends <- end(gr)
  
  for (i in seq_along(seqnames)) {
    if (seqnames[i] == "chrY") {
      if (starts[i] >= 10001 & ends[i] <= 2649520) { # PAR1 on Y
        new_start <- starts[i] - 10001 + PAR1_X_start
        new_end <- ends[i] - 10001 + PAR1_X_start
        seqnames[i] <- "chrX"
        starts[i] <- new_start
        ends[i] <- new_end
      } else if (starts[i] >= 59034050 & ends[i] <= 59373566) { # PAR2 on Y
        new_start <- starts[i] - 59034050 + PAR2_X_start
        new_end <- ends[i] - 59034050 + PAR2_X_start
        seqnames[i] <- "chrX"
        starts[i] <- new_start
        ends[i] <- new_end
      }
    }
  }
  gr_new <- GRanges(seqnames = Rle(seqnames), ranges = IRanges(start = starts, end = ends), strand = strand(gr))
  
  
  Y_vars$chr <- as.character(seqnames(gr_new))
  Y_vars$start <- start(gr_new)
  Y_vars$end <- end(gr_new)
  
  final <- Y_vars[, .(chr, start, ID, V4, V5)]
  
  final
}


snvs_y <- convert_to_X_PAR_snvs(vcf)

vcf=snvs_y
colnames(vcf) = c("V1", "V2", "ID", "V4", "V5")

retrieve_mut_scores(vcf, path_mut_cadd, path_save_Scores,
                    n_cores = 8)


######################################## nonY snvs #########################################################
rm(list = ls())

library(data.table)
library(dplyr)
library(seqminer)
library(doParallel)

path_mut_cadd <- '../extdata/rawInput/cadd/whole_genome_SNVs.tsv.gz'
vcf_all <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_snvs_unique.vcf.gz')
# y <- vcf_all[vcf_all$V1 == 'Y',]
vcf <- vcf_all[vcf_all$V1 != 'Y',]

# don <- fread('../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/donor_mutation_counts_icgc.tsv')
# 
# nonHypers <- don[!don$V3,]
# vcf <- vcf_nonY[vcf_nonY$V3 %in% nonHypers$V1,]


vcf <- vcf[nchar(vcf$V4) == 1,]
# mnv <- vcf_all[nchar(vcf_all$V4) != 1,]
# fwrite(mnv, file = '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/all_mnvs_unique.tsv', sep = '\t')

path_save_Scores <- '../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/offlineScores_SNVs/nonY/'

vcf$V3 <- '.'
vcf <- vcf[!duplicated(vcf),]





retrieve_mut_scores <- function(vcf, path_mut_cadd, path_save_Scores,
                                n_cores){
  dir.create(path_save_Scores, showWarnings = F, recursive = T)

  vcf$tbix <- paste0(gsub("chr", "", vcf$V1), ":",
                     vcf$V2,
                     "-",
                     vcf$V2,
                     sep = "")
  colnames(vcf) <- c('Chrom', 'Pos', 'ID', "Ref",  "Alt", "tbix")

  t <- proc.time()
  print(t)
  #var_pos_unique <- unique(vcf$tbix)

  n <- 1:nrow(vcf)
  chunks <- split(n, ceiling(seq_along(n)/100000))
  nRow_last_chunck <- nrow(vcf) %% 100000

  registerDoParallel(n_cores)

  # tmp_dir <- paste0("../../../../../Projects/bahari_work/ICGC_ARGO/CADD_upload/offline_tmp/")
  # dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  chunk_scores <- foreach(i = 1:length(chunks), .combine = 'rbind') %dopar% {
    
    output_file <- paste0(path_save_Scores, "chunck_",i,
                          "_scores.tsv")
    
    
    if(i %% 10 == 0){
      print(paste("chunk", i, "out of", length(chunks)))
      print(output_file)
    }
    chunkIndex = chunks[[i]]

    
      
      if (!file.exists(output_file)) {

        chunk = vcf[chunkIndex, ]
        chunk$Chrom = gsub('chr', '', chunk$Chrom )
        chunk$Chrom = as.character(chunk$Chrom)
        chunk$Pos = as.integer(chunk$Pos)

        mut_scores <- tabix.read.table(path_mut_cadd, chunk$tbix)
        mut_scores <- mut_scores[!(duplicated(mut_scores)),]

        mut_scores$Chrom = as.character(mut_scores$Chrom)
        mut_scores$Pos = as.integer(mut_scores$Pos)

        x <- left_join(mut_scores, chunk, by =c("Chrom", "Pos", "Ref",  "Alt"))
        vcf_caddScores <- x[!(is.na(x$ID)),]
        vcf_caddScores=vcf_caddScores[,c(1:7)]

        # if (sum(dim(vcf_caddScores) == c(100000, 7)) != 2 |
        #     sum(dim(vcf_caddScores) == c(nRow_last_chunck, 7)) != 2) {
        #
        #   stop(paste0("----- dimension error for the ", i, "th chunk!!! -----"))
        # }
        #
        # if (sum(is.na(vcf_caddScores)) != 0) {
        #   stop(paste0("----- NA's introduced for the ", i, "th chunk!!! -----"))
        # }

        fwrite(vcf_caddScores, file = output_file,
               sep = "\t")

        print(proc.time() - t)
        print(sprintf("--------chunk %s finished--------", i))
      } else {
        print(sprintf("--------chunk %s exists--------", i))
      }
    
  }

  print("********************************************************")
  print("Total time:")
  print(proc.time() - t)
}


retrieve_mut_scores(vcf, path_mut_cadd, path_save_Scores,
                    n_cores = 8)








##############################################################################################################
get_final_offLine_scores <- function(path_offLine_scores, vcf){
  
  fnames <- list.files(path_offLine_scores, full.names = T)
  offLine_scores <- lapply(fnames, fread)
  offLine_scores <- do.call(rbind, offLine_scores)
  offLine_scores <- offLine_scores[!duplicated(offLine_scores),]
  
  x <- left_join(offLine_scores, vcf, by =c("Chrom", "Pos", "Ref",  "Alt"))
  pcawg_caddScores <- x[which(x$ID.x == x$ID.y),]
  pcawg_caddScores
  
}


aggregate_Scores <- function(path_SNV_offLine,
                             path_indel_offLine, path_onLineSet_final){
  
  SNVs <- lapply(list.files(path_SNV_offLine, full.names = T), fread)
  SNVs <- do.call(rbind, SNVs)
  SNVs$ID <- paste0(SNVs$ID, "_snv")
  
  if(path_indel_offLine != ""){
    
    InDels <- lapply(list.files(path_indel_offLine, full.names = T), fread)
    InDels <- do.call(rbind, InDels)
    
  } else InDels <- data.frame(cbind("Chrom"=c(), "Pos" = c(),
                                    "Ref"=c(), "Alt"=c(),
                                    "RawScore"=c(), "PHRED"=c(), 
                                    "ID" = c()))
  
  
  onLineSet <- fread(path_onLineSet_final)
  all_cadd_scores <- rbind(SNVs, InDels, onLineSet)
  
  all_cadd_scores
}


add_scores_2MAF <- function(path_SNV_offLine, path_indel_offLine, 
                            path_onLineSet, input_maf_path){
  
  all_scores <- aggregate_Scores(path_SNV_offLine, path_indel_offLine, path_onLineSet)
  all_scores <- all_scores[,-c("ID")]
  all_scores <- all_scores[!duplicated(all_scores),]
  
  all_MAF <- fread(input_maf_path)
  
  MAF_annotated=left_join(all_MAF, all_scores, by = c("Chrom", "Pos", "Ref", "Alt"))
  MAF_annotated
  
}
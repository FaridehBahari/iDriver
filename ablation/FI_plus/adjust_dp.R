################################## save per-elem mean scores ################################################
rm(list = ls())

library(data.table)
library(dplyr)




# df <- fread('../extdata/procInput/iDriverInputs/PhredLikeScores_all.tsv')
# df <- fread('../extdata/procInput/iDriverInputs/cadd_scores.tsv')
df <- fread('../extdata/procInput/iDriverInputs/cadd_PHREDscores.tsv')

mutData <- fread('../extdata/procInput/iDriverInputs/mutData.tsv')
donorInfo <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
donorInfo <- donorInfo[!donorInfo$HyperMut_donor,]

exceptions <- c("Skin-Melanoma", "SKCM-US",
                "Lymph-NOS", 
                "Lymph-CLL", "CLLE-ES",
                "Lymph-BNHL", "MALY-DE", "DLBC-US")
pancan_donInfo <- donorInfo[!donorInfo$cohort1 %in% exceptions,]
mutData <- mutData[mutData$donor_id %in% pancan_donInfo$D_id,]

cadds <- left_join(mutData, df, by = 'var_ID')

cadds <- cadds[cadds$GenomicElement %in% c("gc19_pc.cds", "gc19_pc.3utr", "gc19_pc.promCore", "gc19_pc.5utr",
   "enhancers" )]

mean_cadds <- cadds[, .(
  # mean_phred_cadds = mean(score_PhredLike, na.rm = TRUE)
  mean_phred_cadds = mean(score, na.rm = TRUE)
  ), by = PCAWG_ID]

fwrite(mean_cadds, file = '../extdata/procInput/meanCADD_pancanStar.tsv', sep = '\t')
##################################################################################


path_methods <- c('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  '../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference_adjusted.tsv',
                  '../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/Dig/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/GBM/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv',
                  '../extdata/output/observed/ablation/BMReffect/baseLine_localRates/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')

methods <- c('DriverPower (DriverPower-BMR)', 'DriverPower (Intergenic-BMR)',
             'eMET-BMR', 'Dig-BMR', 'DriverPower-BMR', 'Intergenic-BMR', 'Baseline-BMR')

x=lapply(path_methods, fread)
names(x) <- methods

setnames(x[["DriverPower (DriverPower-BMR)"]],
         old = c("binID", "p_value", "CADD_p"),
         new = c("PCAWGID", "raw_p", "pvals"))

##################################################################################
# y <- fread('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/inference/GBM_inference.tsv')
# 
# 
# y2 <- fread('../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/eMET/inference/eMET_inference.tsv')
# y2$qval <- p.adjust(y2$p_value, method = 'fdr')
# 
# id_dp <- fread('../extdata/output/observed/ablation/BMReffect/DP/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')
# id_eMET <- fread('../extdata/output/observed/pooled/betaRhoPancan_lengthCat_quartilesElemType/observed_Pancan-no-skin-melanoma-lymph.tsv')
# 
# 
# idx <- id_dp$PCAWG_ID
# 
# y <- y[y$binID %in% idx,]
# y$qval <- p.adjust(y$p_value, method = 'fdr')
# 
# # Merge with y (assuming rows are in the same order)
# y <- fread('../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/GBM_predTest.tsv')
# res <- fread('../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/test_y.tsv')
# 
# y <- left_join(y, res)
# y$nPred <- y$predRate * y$length * y$N
# 
# fwrite(y, file = '../extdata/procInput/BMRs/observed/DP/rmHyperMutated/Pancan-no-skin-melanoma-lymph/GBM/GBM_nPreds.tsv', sep = '\t')
# 
# y$raw_q <- p.adjust(y$pvals, method = 'fdr')
# res <- fread('../extdata/procInput/BMRs/observed/rmHyperMutated/Pancan-no-skin-melanoma-lymph/test_y.tsv')
# res <- res[,c('binID', 'N', 'length')]
# y <- left_join(y, res, by = c('PCAWG_ID' = 'binID', 'N'))
# 
# y <- left_join(y, fs_mean)
# 
# # Initialize average weights
# avg_weight <- numeric(nrow(y))
# 
# # Elements with raw_q <= 0.25
# near <- which(!is.na(y$raw_q) & y$raw_q <= 0.25)
# 
# 
# cutoff <- 0.01
# 
# 
# 
# 
# # Convert to Phred scale
# threshold <- -10 * log10(cutoff)
# 
# # Calculate weight for near-significant elements
# 
# y$weight <- y$mean_score / threshold
# 
# # Set weight to 1 for the remaining elements
# other <- which(!is.na(y$raw_q) & y$raw_q > 0.25)
# y$weight[other] <- 1
# 
# # Replace missing weights with 1
# y$weight[is.na(y$weight)] <- 1
# 
# # Calculate adjusted mutation burden
# y$n_score <- y$weight * y$sum_nMut
# 
# # Calculate adjusted p-values
# y$p_adj <- y$pvals
# 
# if (length(near) > 0) {
#   
#   count <- y$n_score[near]
#   offset <- y$length[near] * y$N[near] + 1
#   
#   y$p_adj[near] <- 'again burden test'
# }
# 
# # Calculate adjusted q-values
# y$q_adj <- p.adjust(y$p_adj, method = 'fdr')

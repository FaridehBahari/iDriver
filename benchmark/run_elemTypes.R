############################################# with hypers #################################################
rm(list = ls())
library(pROC)
library(PRROC)
library(data.table)
library(dplyr)
source('benchmark/revise/functions_benchmark_elemTypes.R')


based_on <- 'in_CGC_new'
path_ann_PCAWG_ID <- ('../extdata/procInput0//ann_PCAWG_ID_complement_2025_cancerTypes.csv')
path_save <- '../extdata/output/Benchmark/pooled_catQuartiles_withHyperMuts/'


sig_definition_method <- 'fdr'
sig_definition_threshold <- .1
baseMethod <- 'iDriver'
elements <- c('NC', 'CDS')


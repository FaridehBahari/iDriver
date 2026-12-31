rm(list = ls())

require(VariantAnnotation)
library(data.table)


library(rtracklayer)
library(GenomicRanges)

chain <- import.chain(
  "../../Oncodrive3D/external/rawInput/hg19ToHg38.over.chain"
  # "../../../../Projects/bahari_work/LiftoverChains/hg19ToHg38.over.chain.gz"
)

variant <- GRanges(
  seqnames = "chrX",
  ranges = IRanges(
    start = 118605163,
    end = 118605163
  )
)

genome(variant) <- "hg19"
lifted <- liftOver(variant, chain)
# chrX 119471200

# Define the target position
region <- GRanges(
  seqnames = "chrX",
  ranges = IRanges(119471200, 119471200)
)

vcf_file <- '../../../../Projects/bahari_work/ICGC_ARGO/Raw_VCFs/SNV-Indels3/MUTO-INTL.DO253001.SA615334.wgs.20240325.gatk-mutect2.somatic.snv.vcf.gz'

# Read the VCF file
vcf <- readVcf(vcf_file, genome = "hg19")



# Read only variants at this position
param <- ScanVcfParam(which = region)

vcf_subset <- readVcf(
  vcf_file,
  genome = "hg19",
  param = param
)

# Inspect variants
vcf_subset


# Extract genotype-level fields
dp <- geno(vcf_subset)$DP
ad <- geno(vcf_subset)$AD
af <- geno(vcf_subset)$AF

# dim: 432363 2 
# rowRanges(vcf):
#   GRanges with 5 metadata columns: paramRangeID, REF, ALT, QUAL, FILTER
# info(vcf):
#   DataFrame with 28 columns: AC, AF, AN, AS_FilterStatus, AS_SB_TABLE, AS_UNIQ_ALT_READ_COUNT, CONTQ, DP, ECNT, GERMQ, MBQ, MFRL, MMQ, MPOS, NALOD, ...
# info(header(vcf)):
#   Number Type    Description                                                                                                   
# AC                     A      Integer Allele count in genotypes, for each ALT allele, in the same order as listed                                   
# AF                     A      Float   Allele Frequency, for each ALT allele, in the same order as listed                                            
# AN                     1      Integer Total number of alleles in called genotypes                                                                   
# AS_FilterStatus        A      String  Filter status for each allele, as assessed by ApplyRecalibration. Note that the VCF filter field will refle...
# AS_SB_TABLE            1      String  Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separ...
# AS_UNIQ_ALT_READ_COUNT A      Integer Number of reads with unique start and mate end positions for each alt at a variant site                       
# CONTQ                  1      Float   Phred-scaled qualities that alt allele are not due to contamination                                           
# DP                     1      Integer Approximate read depth; some reads may have been filtered                                                     
# ECNT                   1      Integer Number of events in this haplotype                                                                            
# GERMQ                  1      Integer Phred-scaled quality that alt alleles are not germline variants                                               
# MBQ                    R      Integer median base quality                                                                                           
# MFRL                   R      Integer median fragment length                                                                                        
# MMQ                    R      Integer median mapping quality                                                                                        
# MPOS                   A      Integer median distance from end of read                                                                              
# NALOD                  A      Float   Negative log 10 odds of artifact in normal with same allele fraction as tumor                                 
# NCount                 1      Integer Count of N bases in the pileup                                                                                
# NLOD                   A      Float   Normal log 10 likelihood ratio of diploid het or hom alt genotypes                                            
# OCM                    1      Integer Number of alt reads whose original alignment doesn't match the current contig.                                
#    PON                    0      Flag    site found in panel of normals                                                                                
#    POPAF                  A      Float   negative log 10 population allele frequencies of alt alleles                                                  
#    ROQ                    1      Float   Phred-scaled qualities that alt allele are not due to read orientation artifact                               
#    RPA                    R      Integer Number of times tandem repeat unit is repeated, for each allele (including reference)                         
#    RU                     1      String  Tandem repeat unit (bases)                                                                                    
#    SEQQ                   1      Integer Phred-scaled quality that alt alleles are not sequencing errors                                               
#    STR                    0      Flag    Variant is a short tandem repeat                                                                              
#    STRANDQ                1      Integer Phred-scaled quality of strand bias artifact                                                                  
#    STRQ                   1      Integer Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors                              
#    TLOD                   A      Float   Log 10 likelihood ratio score of variant existing versus not existing 


# geno(vcf):
#   List of length 12: GT, AD, AF, DP, F1R2, F2R1, GQ, PGT, PID, PL, PS, SB
# geno(header(vcf)):
#   Number Type    Description                                                                                                                     
# GT   1      String  Genotype                                                                                                                        
# AD   R      Integer Allelic depths for the ref and alt alleles in the order listed                                                                  
# AF   A      Float   Allele fractions of alternate alleles in the tumor                                                                              
# DP   1      Integer Approximate read depth (reads with MQ=255 or with bad mates are filtered)                                                       
# F1R2 R      Integer Count of reads in F1R2 pair orientation supporting each allele                                                                  
# F2R1 R      Integer Count of reads in F2R1 pair orientation supporting each allele                                                                  
# GQ   1      Integer Genotype Quality                                                                                                                
# PGT  1      String  Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will alwa...
# PID  1      String  Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within ...
# PL   G      Integer Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification                                          
# PS   1      Integer Phasing set (typically the position of the first variant in the set)                                                            
# SB   4      Integer Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.                                   

don <- fread('../extdata/procInput/iDriverInputs/donorInfo.tsv')
don <- don[don$D_id %in% c("DO221541", "DO221544", "DO221545", "DO32831" , "DO32837" , "DO32875",  "DO32878" , "DO32893", "DO32900" , "DO32916" , "DO32960",
                           "DO32972" , "DO32984" , "DO33000" , "DO33008" , "DO33032" , "DO33042" , "DO33077" , "DO33160" , "DO33248"  ,"DO33288" , "DO33368",
                           "DO33376" , "DO33392" , "DO33408" , "DO33480" , "DO33984" , "DO34264" , "DO34448" , "DO34793",  "DO34809" , "DO34817",  "DO35082",
                           "DO35083" , "DO35085",  "DO35098",  "DO35116" , "DO35136" , "DO35144",  "DO35152" , "DO35184" , "DO35198" , "DO35228" , "DO35236",
                           "DO35258" , "DO35330" , "DO35350" , "DO35360" , "DO35376" , "DO35406" , "DO35424" , "DO35442" , "DO35454" , "DO35496" , "DO49418",
                           "DO49419" , "DO49420" , "DO49424" , "DO49442" , "DO49448" , "DO49451" , "DO49454" , "DO49457" , "DO49460" , "DO49463" , "DO49478",
                           "DO51465" , "DO51466" , "DO51469" , "DO51470" , "DO51472" , "DO51474"  ,"DO51475" , "DO51476" , "DO51478" , "DO51484" , "DO51489",
                           "DO51491" , "DO51492" , "DO51496" , "DO51497" , "DO51498" , "DO51504" , "DO51505" , "DO51506" , "DO51510" , "DO51511" , "DO51512",
                           "DO51513" , "DO51514" , "DO51515" , "DO51518" , "DO51522"  ,"DO51524",  "DO51525" , "DO51527",  "DO51532" , "DO51537" , "DO51538",
                           "DO51542" , "DO51543" , "DO51548"),]


vcf_file <- '../../../../Projects/bahari_work/ICGC_ARGO/Processed_hg19_VCFs/indels/OCCAMS-GB.DO50355.SA528833.wgs.20201114.gatk-mutect2.somatic.indel.vcf.gz'

vcf_file2 <- '../../../../Projects/bahari_work/ICGC_ARGO/Processed_hg19_VCFs/SNVs/OCCAMS-GB.DO50355.SA528833.wgs.20201114.gatk-mutect2.somatic.snv.vcf.gz'


# Read the VCF file
vcf <- readVcf(vcf_file, genome = "hg19")
vcf2 <- readVcf(vcf_file2, genome = "hg19")

# # Extract INFO fields
# info_df <- info(vcf)
# 
# # Check available INFO fields
# x <- data.frame(cbind(names(info_df), 
#                       vcf@metadata[["header"]]@header@listData[["INFO"]]@listData[["Description"]]))



# geno(vcf)$AD # AD typically stores reference and alternate read counts

foo <- as.data.frame(rowRanges(vcf))
foo2 <- as.data.frame(rowRanges(vcf2))


pass <- foo[grepl('PASS', foo$FILTER), ]
pass2 <- foo2[grepl('PASS', foo2$FILTER), ]

sum(nrow(pass), nrow(pass2))

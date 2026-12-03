# Codes used in  

Ayaka Kitamura, Yukihiro Yabuta, Ken Mizuta, Ikuhiro Okamoto, Hiroshi Ohta, Yoshitaka Katou, Taro Tsujimura, Takuya Yamamoto, Mitinori Saitou & Shihori Yokobayashi  
Distinct epigenetic signatures in pluripotent stem cells shape DNA methylome reprogramming of the human germ line in vitro. *EMBO J* (2026).　　

doi:10.1038/s44318-026-00979-7.  
https://doi.org/10.1038/s44318-026-00979-7

## 1. 10xscRNAseq  
 01_QC.txt  
 02_Annotation.R  
 03_Analysis.txt  

## 2. EMseq  
 04_Analysis.txt  
 
   0. Trimming, mapping and removal of duplicates;  
   1. mCG ratio per region from CpG data;  
   2. UHC and heatmap;  
   3. Overlap with TEs (Figure 4C, Figure EV5D);  
   4. Distribution of mCG levels by histone modification state (Figure 4F, 4G)  

## 3. ChIPseq  
 05_Analysis.txt  
   1. Trimming, mapping and removal of duplicates;  
   2. Read counts per ROI and normalization by total reads (and region length);  
   3. Peak calling  

## 4. Haplotype phasing  
   1. Hetelozygous SNP calling and assigning haplotype phasing from ONT-Ultra-long reads 
   2. Allele-specific read assignment for ONT- and EM-seq reads.
  
## 5. Haplotype phasing 2  
 06_Analysis.txt  
  Allele-specific read assignment in 10x scRNA-seq;  
   1. Create a reference with SNP positions N-masked;  
   2. Split reads by haplotype  
###
07_Analysis.txt  
  Allele-specific read assignment in ChIP-seq;  
   1. Align to the N-masked reference, split reads by haplotype;  
   2. Allele-specific read counts per ROI and normalization  

## 6. X chromosome analysis  
 08_Analysis.txt  
  X chromosome analysis of mCG data;  
   1. Allele-specific mCG level per region from CpG data;  
   2. Allele-specific distribution of mCG levels (Figure 5A);  
   3. Chromosome-wide distribution of allele-specific mCG levels (Figure 5B-F);  
   4. Chromosome-wide visualization of mCG levels at CpGIs (non-allele-specific) (Figure 7B)  
   *10xscRNAseq (Figure 6A, 6B, 6C, EV6B)  

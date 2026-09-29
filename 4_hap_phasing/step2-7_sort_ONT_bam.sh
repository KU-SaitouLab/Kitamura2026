# Step 11. Sort BAM files.
# Requirement : samtools 
bam=mapping_ref_sort.bam
samtools sort   ${bam%_sort.bam}_H1.bam -o ${bam%_sort.bam}_H1_sort.bam --write-index ;
samtools sort   ${bam%_sort.bam}_H2.bam -o ${bam%_sort.bam}_H2_sort.bam --write-index ;

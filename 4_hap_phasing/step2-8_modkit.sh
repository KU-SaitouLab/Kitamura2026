# Step 12. ONT bam to 5mC level.
# Requirement : modkit v0.2.4
myref=genome_ref.fa
bam=mapping_ref_sort.bam
cpu=24

modkit pileup --cpg --ref ${myref} -t ${cpu} --only-tabs ${bam%_sort.bam}_H1_sort.bam ${bam%_sort.bam}_H1_modkit.bed
modkit pileup --cpg --ref ${myref} -t ${cpu} --only-tabs ${bam%_sort.bam}_H2_sort.bam ${bam%_sort.bam}_H2_modkit.bed

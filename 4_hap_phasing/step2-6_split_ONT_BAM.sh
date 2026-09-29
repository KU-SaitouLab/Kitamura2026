# Step 10. Split ONT-BAM into two alleles.
# Requirement : whstshap v1.14
haplist=ref_phased_haplist.tsv
bam=mapping_ref_sort.bam
whatshap split  \
  --output-h1 ${bam%_sort.bam}_H1.bam  \
  --output-h2 ${bam%_sort.bam}_H2.bam  \
  ${bam} ${haplist}

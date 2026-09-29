# Step 9. Haplotype phasing ONT reads
# Requirement : whstshap v2.0
bam=mapping_ref_sort.bam
out=mapping_haplotag.bam
vcf=ref_phased.vcf
myref=genome_ref.fa
haplist=ref_phased_haplist.tsv
cpu=24
whatshap haplotag \
  -o ${out} \
  --reference ${myref} \
  --output-threads=${cpu} \
  --output-haplotag-list=${haplist} \
  --ignore-read-groups \
  ${vcf}.gz ${bam}

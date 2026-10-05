# Step 7. Collect phased SNP data. Chromosome number needs to be adjusted.
# Requirement : bgzip, tabix
vcf=ref_phased.vcf
cd tmp/phase_output/phase_vcf
gzip -dc phased_chr{{1..22},X}.vcf.gz  > ${vcf}
bgzip ${vcf}
tabix -p vcf ${vcf}.gz

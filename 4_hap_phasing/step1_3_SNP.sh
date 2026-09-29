# Step 3. Identifying SNPs with 1/1 or 1/2 mark. Bgzip compression.
# Requirement : bcftools, bgzip, tabix
in=merge_output.vcf.gz
vcf=nonref.vcf
bcftools view -i '(GT="AA" || GT="Aa") && TYPE="snp"' ${in} > ${vcf}
bgzip ${vcf}
tabix -p vcf ${vcf}.gz

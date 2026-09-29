# Step 4. Reconstrucion of genome fasta with nonref.vcf.
# Requirement : bcftools v1.15.1, samtools
myref=genome.fa
out=genome_ref.fa
vcf=nonref.vcf.gz
bcftools consensus -f ${myref} ${vcf}  > ${out}

samtools dict ${out} > ${out%.fa}.dict
samtools faidx ${out}

# Step 4a. Minimap2 index
# Requirement : minimap2
minimap2 -x map-ont -d ${out%.fa}_map_ont.mmi               ${out}

# Allele-specific read assignment in ChIPseq

## 1. Align to the N-masked reference, split reads by haplotype

REF_GN=ref_hapmask_bt2
SNP=clair3whatshap3_phased_snpsplit_align.txt

# Trim Galore v0.6.6 (https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/)
trim_galore -q 20 --gzip -o $OUTDIR --paired $FASTQ_F $FASTQ_R

# Trimmed reads (Trim Galore naming: <input name>_val_1/2.fq.gz)
# Adjust the suffix (.fastq.gz / .fq.gz) to match the input files
TRIM_F="$OUTDIR"/$(basename "$FASTQ_F" .fastq.gz)_val_1.fq.gz
TRIM_R="$OUTDIR"/$(basename "$FASTQ_R" .fastq.gz)_val_2.fq.gz

# bowtie2 v2.3.4.1 (https://doi.org/10.1038/nmeth.1923)
bowtie2 -t -p 8 --very-sensitive -X 1000 -x $REF_GN -1 $TRIM_F -2 $TRIM_R -S "$OUTDIR"/"$SAMPLE".sam

# samtools v1.9 (https://doi.org/10.1093/gigascience/giab008)
samtools view -h "$OUTDIR"/"$SAMPLE".sam \
| awk 'BEGIN{OFS="\t"}{if($1~/^@/)print $0;else if($2~/^99|^147|^83|^163/)print $0}' \
| awk 'BEGIN{OFS="\t"}{if($1~/^@/)print $0;else if($3~/^chr([0-9]+|X|Y)$/)print $0}' > "$OUTDIR"/tmp_"$SAMPLE".sam 

# Picard v2.18.21 (http://broadinstitute.github.io/picard/)
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 SortSam INPUT="$OUTDIR"/tmp_"$SAMPLE".sam OUTPUT="$OUTDIR"/"$SAMPLE"_sorted.bam SO=coordinate VALIDATION_STRINGENCY=LENIENT CREATE_INDEX=true 

# samtools v1.9 (https://doi.org/10.1093/gigascience/giab008)
# SNPsplit_v0.3.2 (https://github.com/FelixKrueger/SNPsplit)
SNPsplit --snp_file $SNP  --paired "$OUTDIR"/"$SAMPLE"_sorted.bam

# Picard v2.18.21 (http://broadinstitute.github.io/picard/)
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 SortSam INPUT="$OUTDIR"/"$SAMPLE"_sorted.genome1.bam  OUTPUT="$OUTDIR"/"$SAMPLE"_sorted.genome1_sort.bam SO=coordinate VALIDATION_STRINGENCY=LENIENT CREATE_INDEX=true
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 SortSam INPUT="$OUTDIR"/"$SAMPLE"_sorted.genome2.bam  OUTPUT="$OUTDIR"/"$SAMPLE"_sorted.genome2_sort.bam SO=coordinate VALIDATION_STRINGENCY=LENIENT CREATE_INDEX=true

picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 MarkDuplicates REMOVE_DUPLICATES=true MAX_RECORDS_IN_RAM=350000 I="$OUTDIR"/"$SAMPLE"_sorted.genome1_sort.bam O="$OUTDIR"/"$SAMPLE"_sorted.genome1_sort_rmdup.bam M="$OUTDIR"/log/"$SAMPLE"_genome1_rmdup_stats.txt
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 MarkDuplicates REMOVE_DUPLICATES=true MAX_RECORDS_IN_RAM=350000 I="$OUTDIR"/"$SAMPLE"_sorted.genome2_sort.bam O="$OUTDIR"/"$SAMPLE"_sorted.genome2_sort_rmdup.bam M="$OUTDIR"/log/"$SAMPLE"_genome2_rmdup_stats.txt
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 MarkDuplicates REMOVE_DUPLICATES=true MAX_RECORDS_IN_RAM=350000 I="$OUTDIR"/"$SAMPLE"_sorted.bam              O="$OUTDIR"/"$SAMPLE"_sorted_rmdup.bam              M="$OUTDIR"/log/"$SAMPLE"_rmdup_stats.txt

# samtools v1.9 (https://doi.org/10.1093/gigascience/giab008)
samtools index "$OUTDIR"/"$SAMPLE"_sorted.genome1_sort_rmdup.bam
samtools index "$OUTDIR"/"$SAMPLE"_sorted.genome2_sort_rmdup.bam
samtools index "$OUTDIR"/"$SAMPLE"_sorted_rmdup.bam

# Picard v2.18.21 (http://broadinstitute.github.io/picard/)                              
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 SortSam I="$OUTDIR"/"$SAMPLE"_sorted.genome1_sort_rmdup.bam    O="$OUTDIR"/tmp_"$SAMPLE"_genome1.bam       SORT_ORDER=queryname
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 SortSam I="$OUTDIR"/"$SAMPLE"_sorted.genome2_sort_rmdup.bam    O="$OUTDIR"/tmp_"$SAMPLE"_genome2.bam       SORT_ORDER=queryname
picard -Xms8G -Xmx16G -XX:ParallelGCThreads=8 SortSam I="$OUTDIR"/"$SAMPLE"_sorted_rmdup.bam                 O="$OUTDIR"/tmp_"$SAMPLE"_sorted_rmdup.bam  SORT_ORDER=queryname

# bedtools v2.27.1 (https://doi.org/10.1093/bioinformatics/btq033)
bedtools bamtobed -bedpe -i "$OUTDIR"/tmp_"$SAMPLE"_genome1.bam      > "$OUTDIR"/tmp_"$SAMPLE"_sorted_genome1_rmdup.bedpe
bedtools bamtobed -bedpe -i "$OUTDIR"/tmp_"$SAMPLE"_genome2.bam      > "$OUTDIR"/tmp_"$SAMPLE"_sorted_genome2_rmdup.bedpe
bedtools bamtobed -bedpe -i "$OUTDIR"/tmp_"$SAMPLE"_sorted_rmdup.bam > "$OUTDIR"/tmp_"$SAMPLE"_sorted_rmdup.bedpe

awk 'BEGIN{OFS="\t"}{print $1,$2,$6,$9}' "$OUTDIR"/tmp_"$SAMPLE"_sorted_genome1_rmdup.bedpe | sort -k1,1 -k2,2n  > "$OUTDIR"/"$SAMPLE"_sorted_genome1_rmdup.bed  
awk 'BEGIN{OFS="\t"}{print $1,$2,$6,$9}' "$OUTDIR"/tmp_"$SAMPLE"_sorted_genome2_rmdup.bedpe | sort -k1,1 -k2,2n  > "$OUTDIR"/"$SAMPLE"_sorted_genome2_rmdup.bed  
awk 'BEGIN{OFS="\t"}{print $1,$2,$6,$9}' "$OUTDIR"/tmp_"$SAMPLE"_sorted_rmdup.bedpe         | sort -k1,1 -k2,2n  > "$OUTDIR"/"$SAMPLE"_sorted_rmdup.bed  


## 2. Allele-specific read counts per ROI and normalization

# bedtools v2.27.1 (https://doi.org/10.1093/bioinformatics/btq033)
bedtools intersect -a ROI.bed   -b  "$OUTDIR"/"$SAMPLE"_sorted_genome1_rmdup.bed -c -F 0.50 -nonamecheck > "$SAMPLE"_genome1_rmdup_ROI.bed 
bedtools intersect -a ROI.bed   -b  "$OUTDIR"/"$SAMPLE"_sorted_genome2_rmdup.bed -c -F 0.50 -nonamecheck > "$SAMPLE"_genome2_rmdup_ROI.bed 

# Total number of allele-assigned fragments after duplicate removal (used for normalization)
genome1=$(awk 'BEGIN{OFS="\t"};$1~/^chr[0-9]+$/||$1~/^chrX$/{print $0}' "$OUTDIR"/"$SAMPLE"_sorted_genome1_rmdup.bed | wc -l)
genome2=$(awk 'BEGIN{OFS="\t"};$1~/^chr[0-9]+$/||$1~/^chrX$/{print $0}' "$OUTDIR"/"$SAMPLE"_sorted_genome2_rmdup.bed | wc -l)

# Normalization
#	total = genome1 + genome2 (allele-assigned fragments)
#   FPM  = count / total * 1e6
#   FPKM = count / total * 1e6 / (ROI length / 1e3)




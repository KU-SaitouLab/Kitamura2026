# Step 1. Basecalling and mapping ONT data with megalodon
# Requirement : dorado v0.3.4
ref=genome.mmi
pod5=pod5_path
model=dna_r9.4.1_e8_sup@v3.3
bam=out.bam
dorado basecaller ${model} ${pod5}  \
  --reference ${ref}
  --modified-bases 5mCG_5hmCG \
  > ${bam}

# Sort
# Requirement : samtools
samtools sort ${bam} > ${bam%.bam}_sort.bam

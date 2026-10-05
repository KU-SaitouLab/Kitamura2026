# Step 5. Re-mapping ONT data with new fasta with dorado
# Requirement : dorado v0.3.4
myref=genome_ref.mmi
pod5=pod5_path
model=dna_r9.4.1_e8_sup@v3.3
bam=mapping_ref.bam
guppy_config=dna_r9.4.1_450bps_sup_prom.cfg
dorado basecaller ${model} ${pod5}  \
  --reference ${ref}
  --modified-bases 5mCG_5hmCG \
  > ${bam}

# Sort
# Requirement : samtools
samtools sort ${bam} > ${bam%.bam}_sort.bam

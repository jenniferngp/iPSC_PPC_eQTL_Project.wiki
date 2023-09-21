This tutorial shows how to run eQTL analysis. 

# Process RNA-seq data

1. Align reads

``` bash
STAR \
--runThreadN 16 \
--genomeDir ${reference} \
--genomeLoad NoSharedMemory \
--readFilesCommand zcat \
--readFilesIn ${in_files[@]} \
--outSAMattributes All \
--outSAMunmapped Within \
--outSAMattrRGline ID:1 PL:ILLUMINA PU:CARDIPS LB:${name} SM:${name} \
--outFilterMultimapNmax 20 \
--outFilterMismatchNmax 999 \
--alignIntronMin 20 \
--alignIntronMax 1000000 \
--alignMatesGapMax 1000000 \
--outSAMtype BAM Unsorted \
--outFileNamePrefix ${dir}/ \
--quantMode TranscriptomeSAM
```
2. Mark duplicates

```
samtools markdup -@ 16 -s -T ${temp_prefix} ${bam} ${sorted_bam}
```

2. Run RSEM
```
rsem-calculate-expression --bam --num-threads 16 --no-bam-output --seed 3272015 --estimate-rspd --forward-prob 0 --paired-end ${bam} ${reference} ${prefix}"
```

# Prepare expression data
We first filter for genes that were expressed with TPM > 1 in 10% of the samples. 

``` R
min_tpm = 1
min_samples = 0.20

expressed[as.matrix(tpm) <  min_tpm] = 0
expressed[as.matrix(tpm) >= min_tpm] = 1

tpm_f = tpm[rowSums(expressed) >= (min_samples * ncol(tpm)),]
```

# Prepare genotype data
To streamline eQTL mapping, we will extract all variants that will be tested for each gene. 


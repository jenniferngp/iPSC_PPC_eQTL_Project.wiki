In this tutorial, I will only show the major steps although intermediate steps can be found here: [rna_pipeline.pbs](https://github.com/jenniferngp/iPSC_PPC_eQTL_Project/blob/main/rna_pipeline.pbs)

# 1. Align reads 

STAR (Spliced Transcripts Alignment to a Reference) is an ultrafast and one of the most popular aligners for bulk RNA-seq and supports quantification for splice-junction. 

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

# 2. Sort bam by name

This step is needed for the next step
```
samtools sort -m 2G -n -o ${dir}/Aligned.out.namesorted.bam -@ 16 ${dir}/Aligned.out.bam
```

# 3. Fill mate coordinates
```
samtools fixmate -@ 16 -m ${dir}/Aligned.out.namesorted.bam ${dir}/Aligned.out.namesorted.fixmate.bam
```

# 4. Sort bam by position
```
samtools sort -m 2G -o ${dir}/Aligned.out.sorted.bam -@ 16 ${dir}/Aligned.out.namesorted.fixmate.bam
```

# 5. Index bam
```
samtools index -@ 16 ${dir}/Aligned.out.sorted.bam
```

# 6. Mark duplicates
```
samtools markdup -@ 16 -s -T ${dir}/temp ${dir}/Aligned.out.sorted.bam ${dir}/Aligned.out.sorted.mdup.bam
```

# 7. Run flagstats

This command will output total number of reads in bam, duplicates, and percent mapped reads.
```
samtools flagstat -@ 16 ${dir}/Aligned.out.sorted.mdup.bam > ${dir}/Aligned.out.sorted.mdup.bam.flagstat
```

# 8. Reformat header

This step may be optional for your dataset. 
```
samtools view -H ${dir}/Aligned.out.sorted.mdup.bam | sed 's,^@RG.*,@RG\tID:None\tSM:None\tLB:None\tPL:Illumina,g' | samtools reheader - ${dir}/Aligned.out.sorted.mdup.bam > ${dir}/Aligned.out.sorted.mdup.reheader.bam
```

# 9. Run Picard
```
java -jar /software/picard-2.20.1/picard.jar \
CollectRnaSeqMetrics \
I=${dir}/Aligned.out.sorted.mdup.reheader.bam \
O=${dir}/picard.RNA_Metrics \
VALIDATION_STRINGENCY=SILENT \
REF_FLAT=${dir}/refFlat.txt.gz \
STRAND=NONE
```

# 10. Run RSEM

RSEM is a user-friendly transcript quantification tool that outputs read counts, TPM, and FPKM.

```
rsem-calculate-expression --bam --num-threads 16 --no-bam-output --seed 3272015 --estimate-rspd --forward-prob 0 --paired-end ${bam} ${reference} ${prefix}"
```
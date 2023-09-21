This tutorial shows how to run eQTL analysis. This pipeline was developed by Dr. Matteo D'Antonio, PhD. 



# Prepare expression data
We first filter for genes that were expressed with TPM > 1 in 10% of the samples. 

``` R
min_tpm = 1
min_samples = 0.20

expressed[as.matrix(tpm) <  min_tpm] = 0
expressed[as.matrix(tpm) >= min_tpm] = 1

tpm_f = tpm[rowSums(expressed) >= (min_samples * ncol(tpm)),]
```

Then, we normalize first across genes and then across samples. 

``` R
my.invnorm = function(x)
{
    res = rank(x)
    res = qnorm(res/(length(res)+0.5))
    return(res)
}

transform_standard_normal = function(df)
{
    df                           = as.matrix(df)
    data_valid_expressed_full_qn = normalize.quantiles(df, copy=FALSE)
    input_mat                    = as.data.frame(t(apply(t(data_valid_expressed_full_qn), 2, my.invnorm)))
    
    return(input_mat)
}

tpm_f_std_norm = transform_standard_normal(tpm_f)
```

To make eQTL mapping more streamlined, we divide each gene into their own file, where the first column contains sample IDs, second column is the un-normalized TPM expression, and third column is the normalized TPM expression. 

``` R
dir.create(outfolder, showWarnings = FALSE)

gene_ids   = expdata$gene_ids
sample_ids = expdata$sample_ids
rawexp     = expdata$tpm_f
normexp    = expdata$tpm_f_std_norm
    
invisible(lapply(gene_ids, function(gene)
{
   outdata = data.frame(sample_id = sample_ids, 
                        raw = as.numeric(rawexp[gene,sample_ids]), 
                        norm = as.numeric(normexp[gene,sample_ids]))
   fwrite(outdata, paste(outfolder, paste(gene, "txt", sep = "."), sep = "/"), sep = "\t", row.names = FALSE, col.names = TRUE)
}))
``` 

We will also run PEER factors. 

``` R
calculate_peer_factors = function(outfolder, expdata, peer_factor_n = 10, n_genes = 0)
{
    tpm_f_std_norm    = expdata$tpm_f_std_norm
    tpm_f             = expdata$tpm_f
    
    if (n_genes > 0)
    {
        totest         = data.frame(gene_id = rownames(tpm_f), sd = unlist(apply(tpm_f, 1, sd)))
        totest         = totest[order(totest$sd, decreasing = TRUE), "gene_id"]
        tpm_f_std_norm = tpm_f_std_norm[totest[1:n_genes],]
    }
   
    model = PEER()
    PEER_setPhenoMean (model, t(as.matrix(tpm_f_std_norm)))
    PEER_setNk        (model, peer_factor_n               )
    PEER_update       (model                              )

    factors   = PEER_getX        (model)
    weights   = PEER_getW        (model)
    precision = PEER_getAlpha    (model)
    residuals = PEER_getResiduals(model)
    precision = data.frame(peer = paste("peer", 1:peer_factor_n, sep = "") , precision = precision, stringsAsFactors = FALSE)
    residuals = t(residuals)

    rownames(factors  ) = colnames(tpm_f_std_norm)
    rownames(weights  ) = rownames(tpm_f_std_norm)
    rownames(residuals) = rownames(tpm_f_std_norm)
    colnames(residuals) = colnames(tpm_f_std_norm)
    colnames(factors  ) = paste("peer", 1:peer_factor_n, sep = "")
    colnames(weights  ) = paste("peer", 1:peer_factor_n, sep = "")

    factors          = as.data.frame(factors  )
    weights          = as.data.frame(weights  )
    residuals        = as.data.frame(residuals)
    factors$assay_id = rownames     (factors  )
    
    fwrite(tpm_f_std_norm, file = paste(outfolder, "peer", "genes", "txt", sep = "."), sep = "\t", row.names = TRUE, col.names = TRUE)
    fwrite(factors       , file = paste(outfolder, "peer", "factors"  , "txt", sep = "."), sep = "\t", row.names = TRUE , col.names = TRUE)
    fwrite(weights       , file = paste(outfolder, "peer", "weights"  , "txt", sep = "."), sep = "\t", row.names = TRUE , col.names = TRUE)
    fwrite(precision     , file = paste(outfolder, "peer", "precision", "txt", sep = "."), sep = "\t", row.names = TRUE , col.names = TRUE)
    fwrite(residuals     , file = paste(outfolder, "peer", "residuals", "txt", sep = "."), sep = "\t", row.names = TRUE , col.names = TRUE)
    
    return(factors)
}

peer_factor_n = # developer recommends setting this to 25% of the samples
n_genes = 1000
peerdata = calculate_peer_factors(outfolder, expdata, peer_factor_n, n_genes)

```


# Prepare genotype data

First, extract all variants with MAF > 0.05 within 500 Kb of the gene body and that passed filters during variant calling and VCF generation. 
```
bcftools view -f PASS -r ${region} -q ${maf}:minor -s ${samples} --force-samples ${vcf} -O v -o ${tmpfile}
sed "s/^chr//" ${tmpfile} | bcftools view -Oz -o ${tmpvcf}
bcftools index --tbi -f ${tmpvcf}

```

Normalize the VCF to separate multi-allelic variants and filter for variants that were genotyped in 99% of the individuals and in Hardy-Weinberg equilibrium
```
bcftools norm -m- ${tmp_vcf} | bcftools filter -i 'F_PASS(GT!="mis") > 0.99 -Oz -o ${tmpvcf2}
vcftools --gzvcf ${tmpvcf2} --hwe 0.000001 --max-missing 0.99 --recode --out ${tmpvcf3}
bgzip -c ${tmpvcf3}.recode.vcf > ${tmpvcf4}
bcftools index --tbi -f ${tmpvcf4}
```

Convert genotypes in table format where each row is a variant and each column is a subject
```
bcftools query -H -s ${samples} ${tmpvcf4} -f "%CHROM\t%POS\t%REF\t%ALT{0}\t%ID\t%AF[\t%GT]\n" -o ${tmp_gttable}

```

Convert genotype to numerical in R

``` R
gttable  = read_gttable(tmp_gttable, wgs_list)
gt_info  = gttable[, c("chrom", "pos", "ref", "alt", "rsid", "id", "af")]
gtmatrix = as.matrix(gttable[, samples])
gtmatrix = suppressMessages(mapvalues(gtmatrix, from=c("0|0", "0|1", "1|0", "1|1", ".|.", "0/0", "0/1", "1/0", "1/1", "./."), to=c(0, 0.5, 0.5, 1, NA, 0, 0.5, 0.5, 1, NA)))
```

Write genotypes to a file

``` R
class(gtmatrix) = "numeric"
gtmatrix        = gtmatrix[unlist(apply(gtmatrix, 1, FUN = function(x){sd(x, na.rm = TRUE)})) > 0,]
gttable         = as.data.frame(gtmatrix)
gt_info$rsid    = unlist(lapply(gt_info$rsid, function(x)
{
    out = "."
    if(grepl(";", x) == TRUE){out = unlist(strsplit(x, ";"))[[2]]}
    return(out)
}))

write.table(gt_info , paste(outfolder, paste("gt_info", gene_id, "txt", sep = "."), sep = "/"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
write.table(gtmatrix, paste(outfolder, paste("gt_data", gene_id, "txt", sep = "."), sep = "/"), quote = FALSE, sep = "\t", row.names = TRUE , col.names = NA  )
```

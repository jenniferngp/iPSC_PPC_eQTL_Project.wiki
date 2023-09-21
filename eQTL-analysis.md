This tutorial shows how to run eQTL analysis. 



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


# Prepare genotype data
To streamline eQTL mapping, we will extract all variants that will be tested for each gene. 


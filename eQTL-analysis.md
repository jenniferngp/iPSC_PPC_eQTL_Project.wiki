This tutorial shows how to run eQTL analysis. 

# Prepare expression data
We aggregated TPM counts for all autosomal genes in each sample.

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


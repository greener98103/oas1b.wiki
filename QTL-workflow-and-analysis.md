Information about the QTL workflow can be found here:
https://github.com/biodev/SIG/blob/master/SIG_QTL_Mapping_Workflow.ipynb

The R script used to perform the QTL analysis can be found below. This analysis can be recreated using the workflow documented in the Jupyter notebook on Github (link above). This analysis was done with DOQTL version 1.6. The current version is 1.8, and has a slightly different permutation procedure (autosomes and X done separately), but the code should work for both versions. In the R script provided, the significance thresholds are hard coded from the original analysis so the figures will exactly match those found in the manuscript (there is some randomness to the permutation test, so the threshold would be slightly different if repeated).

https://github.com/greener98103/oas1b/blob/master/SIG_QTL_Mapping_Workflow_D12_Weight_Gale.r



The Day 12 weight loss phenotype data used in the QTL analysis can be found here:
https://github.com/greener98103/oas1b/blob/master/d12_weight_pheno_table_GaleOnly_90lines_Oas1b.txt

The QTL peak identified can be found here:
https://github.com/greener98103/oas1b/blob/master/d12_weight_Gale_chrom5_qtl.pdf

An increased interval QTL peak can be found here:

https://github.com/greener98103/oas1b/blob/master/d12_weight_Gale_chrom5_increased_interval.pdf 

The results for the QTL scan for D12 weight change percentage (relative to D0), for all autosomal markers are in the link below. This includes all values from the DOQTL package returns, most relevant are columns: marker, chromosome, position.B38_Mb, lod, p ,and neg.log10.p

https://raw.githubusercontent.com/greener98103/oas1b/master/results.csv

An adjusted p-value for each marker was not included because permutation test was used to determine statistical significance of the LOD scores. The LOD score threshold for significance at p=0.05 is 6.75, and for p=0.1 is 6.31. 

The significant peak on chromosome 5 has a LOD of 7.96 and the Bayes Credible Interval is: Chr5: 119.9Mb-122.9Mb


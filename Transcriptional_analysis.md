  ---
title: "Transcriptional analysis or CC RIX infected with WNV at Day 2, 4, 7 ,12 post infection"
author: "Richard Green"
date: "December 10, 2016"
---

at Day 2, 4, 7 ,12 post infection

This is an R Markdown document. Markdown is a simple formatting syntax for authoring HTML, PDF, and MS Word documents. For more details on using R Markdown see <http://rmarkdown.rstudio.com>.

When you click the **Knit** button a document will be generated that includes both content as well as the output of any embedded R code chunks within the document. You can embed an R code chunk like this:


```{r session info, echo=TRUE}
# display all load R and bioconductor packages along with their versions
library(limma)

sessionInfo()
```

```{r}
library(limma)

# load normalized expression matrix
norm_matrix <- read.csv(file="C:\\gale_lab\\oas1b_manuscript\\norm_matrix_geo.csv", row.names=1, header=T)

# load target file
targets <- read.csv(file="C:\\gale_lab\\oas1b_manuscript\\target.csv", header=T)

```

```{r}

f <- factor(targets$Treatment, levels = unique(targets$Treatment))
design <- model.matrix(~0 + f)
colnames(design) <- levels(f)


cont.matrix <- makeContrasts(x3032x16188_W_Sp_2 - x3032x16188_M_Sp_2, 
x3032x16188_W_Sp_4 - x3032x16188_M_Sp_2, 
x3032x16188_W_Sp_7 - x3032x16188_M_Sp_2, 
x3032x16188_W_Sp_12 - x3032x16188_M_Sp_2, 
x16513x16188_W_Sp_2- x16513x16188_M_Sp_12,
x16513x16188_W_Sp_4- x16513x16188_M_Sp_12,
x16513x16188_W_Sp_7- x16513x16188_M_Sp_12,
x16513x16188_W_Sp_12- x16513x16188_M_Sp_12,
x5489x16557_W_Sp_2 - x5489x16557_M_Sp_2, 
x5489x16557_W_Sp_4 - x5489x16557_M_Sp_2,
x5489x16557_W_Sp_7 - x5489x16557_M_Sp_2, 
x5489x16557_W_Sp_12 - x5489x16557_M_Sp_2, 
x16750x13421_W_Sp_4 - x16750x13421_M_Sp_12,
x16750x13421_W_Sp_7 - x16750x13421_M_Sp_12,
x16750x13421_W_Sp_12 - x16750x13421_M_Sp_12,
x8034x8048_W_Sp_2 - x8034x8048_M_Sp_2, 
x8034x8048_W_Sp_4 - x8034x8048_M_Sp_2, 
x8034x8048_W_Sp_7 - x8034x8048_M_Sp_2, 
x8034x8048_W_Sp_12 - x8034x8048_M_Sp_2, 
x13067x5306_W_Sp_2 - x13067x5306_M_Sp_12,
x13067x5306_W_Sp_4 - x13067x5306_M_Sp_12,
x13067x5306_W_Sp_7 - x13067x5306_M_Sp_12,
x13067x5306_W_Sp_12 - x13067x5306_M_Sp_12,
x8048x8026_W_Sp_2 - x8048x8026_M_Sp_2, 
x8048x8026_W_Sp_4 - x8048x8026_M_Sp_2, 
x8048x8026_W_Sp_7 - x8048x8026_M_Sp_2, 
x8048x8026_W_Sp_12 - x8048x8026_M_Sp_2,
x16680x8016_W_Sp_2 - x16680x8016_M_Sp_12, 
x16680x8016_W_Sp_4 - x16680x8016_M_Sp_12, 
x16680x8016_W_Sp_7 - x16680x8016_M_Sp_12, 
x16680x8016_W_Sp_12 - x16680x8016_M_Sp_12,levels=design)
```


```{r}

#Apply a linear model

fit <- lmFit(norm_matrix, design)

# apply our comparisons via a contrast matrix

fit2 <- contrasts.fit(fit,cont.matrix)

# Apply empirical bayes statistics for differential expression
fit2 <- eBayes(fit2)

# use a threshold of |1.5| fold change and an adjusted p-value of <=.05

results <- decideTests(fit2, lfc=(.58), method="separate", adjust.method="BH", p.value=0.05);

# write DE results to a file 

#write.csv(row.names(exp_norm_annotation_sub), file="C:\\Temp\\oas1b_GENEIDs2.csv")

head(fit2)

names(fit2)

write.fit(fit2, file="C:\\gale_lab\\oas1b_manuscript\\DE_oas1b.txt", digits=3, method="separate", adjust="BH")

DE_results <- read.table(file="C:\\gale_lab\\oas1b_manuscript\\DE_oas1b.txt", header=T, sep="\t")

#Add gene names to DE list

row.names(DE_results) <- row.names(norm_matrix)

write.csv(DE_results, file="C:\\gale_lab\\oas1b_manuscript\\DE_oas1b.csv")
```

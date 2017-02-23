---
### Title: "correlation_heatmap"
### author: "Richard Green"
### date: "February 11, 2017"
### output: html_document
---
This is a data report outlining the a pearson correlation analysis of viral qpcr and clinical score data in the CC lines.
Executed code and figure can be found here:

http://128.208.120.5/oas1b/correlation_heatmap.html

Raw data used can be found here:

https://github.com/greener98103/oas1b/blob/master/qPCR_and_outcomes.csv


This analysis is based off code documented here:

https://www.r-bloggers.com/r-defining-your-own-color-schemes-for-heatmaps/

```{r}

library(gplots)
library(ggplot2)
library(reshape2)

sessionInfo()


oas1b_corr_plot <- read.csv(file="C:\\gale_lab\\oas1b_manuscript\\revisions\\qPCR_and_outcomes.csv", header=T)

#transponse values 
m <- melt(cor(oas1b_corr_plot[,c(5:12)], use="pairwise.complete.obs"))

# create a correlation plot image using ggplot2
p <- ggplot(data=m, aes(x=Var1, y=Var2, fill=value)) + geom_tile() + theme(text = element_text(size=20),
axis.text.x = element_text(angle=90, hjust=1))

```

We update the color panel to show those conditions with the highest correlation.
```{r, echo=TRUE}


#set up a coloring scheme using colorRampPalette
red=rgb(1,0,0); green=rgb(0,1,0); blue=rgb(0,0,1); white=rgb(1,1,1)
RtoWrange<-colorRampPalette(c(red, white ) )
WtoGrange<-colorRampPalette(c(white, green) ) 

p <- p + scale_fill_gradient2(low=RtoWrange(100), mid=WtoGrange(100), high="gray")

p + theme(text = element_text(size=20),
axis.text.x = element_text(angle=90, hjust=1))
```

In the correlation heatmap above, there is a relationship between viral load and clinical score at days 4 and 7 post infection. There is also a correlation between clinical score and viral load in the brain at day 12 post infection.

But this is against all Oas1b haplotypes, lets see if we observe a correlation in the Null/Null lines (N/N) and Heterozygous lines. 

```{r, echo=TRUE}

library(dplyr)

#filter heterozygous data

oas1b_corr_plot_NF_FN <- filter(oas1b_corr_plot, Oas1b_status %in% c("Null+Functional","Functional+Null"))

m_NF_FN <- melt(cor(oas1b_corr_plot_NF_FN[,c(5:12)],use="pairwise.complete.obs"))

# filter null data

oas1b_corr_plot_NN <- filter(oas1b_corr_plot, Oas1b_status %in% c("Null+Null"))

#plot null null data

m_NN <- melt(cor(oas1b_corr_plot_NN[,c(5:12)],use="pairwise.complete.obs"))

p_NN <- ggplot(data=m_NN, aes(x=Var1, y=Var2, fill=value)) + geom_tile() + theme(text = element_text(size=20),
axis.text.x = element_text(angle=90, hjust=1))

#reset the coloring scheme using colorRampPalette
red=rgb(1,0,0); green=rgb(0,1,0); blue=rgb(0,0,1); white=rgb(1,1,1)
RtoWrange<-colorRampPalette(c(red, white ) )
WtoGrange<-colorRampPalette(c(white, green) ) 

p_NN <- p_NN + scale_fill_gradient2(low=RtoWrange(100), mid=WtoGrange(100), high="gray")

p_NN + theme(text = element_text(size=20),
axis.text.x = element_text(angle=90, hjust=1))

```

We note a higher correlation with the clinical score and disease phenotypes in N/N RIXs.

Now lets looks at heterzygous RIXs and their relationships to phenotypes
```{r, echo=TRUE}

p_NF_FN <- ggplot(data=m_NF_FN, aes(x=Var1, y=Var2, fill=value)) + geom_tile() + theme(text = element_text(size=20),
axis.text.x = element_text(angle=90, hjust=1))

#reset the coloring scheme using colorRampPalette
red=rgb(1,0,0); green=rgb(0,1,0); blue=rgb(0,0,1); white=rgb(1,1,1)
RtoWrange<-colorRampPalette(c(red, white ) )
WtoGrange<-colorRampPalette(c(white, green) ) 

p_NF_FN <- p_NF_FN + scale_fill_gradient2(low=RtoWrange(100), mid=WtoGrange(100), high="gray")

p_NF_FN + theme(text = element_text(size=20),
axis.text.x = element_text(angle=90, hjust=1))
```


We note a lower correlation (but still observable) with the clinical score and disease phenotypes in F/N and N/F RIXs.
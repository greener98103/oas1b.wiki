---
###  Title: "Statistical Analysis for viral load data"
### author: "Richard Green"
###  date: "February 11, 2017"
###  output: html_document
---

The data report below outlines the statistical tests of significance with viral load data from the heterozygous CC lines (F/N + N/F) and the null lines (N/N). Executed code can be found here:
http://128.208.120.5/oas1b/ttests.html

```{r}

# load dplyr for data transformations

library(dplyr)

# display my entire session info
sessionInfo()

# load qpcr data
qpcr_data <- read.csv(file="C:\\gale_lab\\oas1b_manuscript\\revisions\\qpcr_data_4_ttests.csv", header=T)

#Evaluate which fields we are interested in

names(qpcr_data)

# We will first filter by spleen tissue

qpcr_spleen <- filter(qpcr_data, Tissue=="Spleen")

# Next filter by Oas1b status

qpcr_spleen_FF <- filter(qpcr_spleen, Oas1b_status %in% c("Functional+Functional"))

qpcr_spleen_NF_FN_NN <- filter(qpcr_spleen, Oas1b_status %in% c("Null+Functional","Functional+Null", "Null+Null"))

# Pool heterozgous data

qpcr_spleen_NF_FN <- filter(qpcr_spleen, Oas1b_status %in% c("Null+Functional","Functional+Null"))

# Pool null spleen data

qpcr_spleen_NN <- filter(qpcr_spleen, Oas1b_status %in% c("Null+Null"))

qpcr_spleen_NF_FN_NN <- filter(qpcr_spleen, Oas1b_status %in% c("Null+Functional","Functional+Null", "Null+Null"))

# perform student t-test on viral spleen data

t.test(qpcr_spleen_FF$fc.mean,qpcr_spleen_NN$fc.mean)

#They do appear significant but this in fairly under powered lets look at the heterozygous cc lines


# perform student t-test on viral spleen data

t.test(qpcr_spleen_NF_FN$fc.mean,qpcr_spleen_NN$fc.mean)

# They do not appear signifcant in the spleen

# next filter by day 4 post infection

qpcr_spleen_NF_FN_D4 <- filter(qpcr_spleen_NF_FN, Timepoint==4)

qpcr_spleen_NN_D4 <- filter(qpcr_spleen_NN, Timepoint==4)

# perform student t-test on viral spleen data at day 4 post infection

t.test(qpcr_spleen_NF_FN_D4$fc.mean,qpcr_spleen_NN_D4$fc.mean)

#They are not distinctly significant day 4 post infection either

### Lets compare the two heterozygous CC lines in the spleen with all timepoints (2,4,7,12) inorder to give us greater statistical power

qpcr_spleen_NF <- filter(qpcr_spleen, Oas1b_status %in% c("Null+Functional"))

qpcr_spleen_FN <- filter(qpcr_spleen, Oas1b_status %in% c("Functional+Null"))

t.test(qpcr_spleen_NF$fc.mean,qpcr_spleen_FN$fc.mean)

###


# next filter by day 7 post infection

qpcr_spleen_NF_FN_D7 <- filter(qpcr_spleen_NF_FN, Timepoint==7)

qpcr_spleen_NN_D7 <- filter(qpcr_spleen_NN, Timepoint==7)


# perform student t-test on viral spleen data at day 7 post infection


t.test(qpcr_spleen_NF_FN_D7$fc.mean,qpcr_spleen_NN_D7$fc.mean)

#They are not distinctly significant day 7 post infection either


#Lets look at the viral brain qPCR


qpcr_brain <- filter(qpcr_data, Tissue=="Brain")


# Next filter by Oas1b status

qpcr_brain_FF <- filter(qpcr_brain, Oas1b_status %in% c("Functional+Functional"))


qpcr_brain_NF_FN <- filter(qpcr_brain, Oas1b_status %in% c("Null+Functional","Functional+Null"))

# Null

qpcr_brain_NN <- filter(qpcr_brain, Oas1b_status %in% c("Null+Null"))

# Hetero

qpcr_brain_NF_FN_NN <- filter(qpcr_brain, Oas1b_status %in% c("Null+Functional","Functional+Null", "Null+Null"))

# perform student t-test on viral brain data 

t.test(qpcr_brain_FF$fc.mean,qpcr_brain_NN$fc.mean)

#They do appear significant but this in fairly under powered lets lookat the heterozygous cc lines



# perform student t-test on viral brain data 

t.test(qpcr_brain_NF_FN$fc.mean,qpcr_brain_NN$fc.mean)

# this p value of 0.03689 meetings our criteria (p-value <=.05) and therefore shows significance


# Next lets filter by timepoint. Day 7 and 12 post infection

qpcr_brain_NF_FN_D7 <- filter(qpcr_brain_NF_FN, Timepoint==7)


qpcr_brain_NF_FN_D12 <- filter(qpcr_brain_NF_FN, Timepoint==12)

# Null

qpcr_brain_NN_D7 <- filter(qpcr_brain_NN, Timepoint==7)


qpcr_brain_NN_D12 <- filter(qpcr_brain_NN, Timepoint==12)

#perform student t-test on viral brain data at day 7 post infection


t.test(qpcr_brain_NF_FN_D7$fc.mean,qpcr_brain_NN_D7$fc.mean)


#perform student t-test on viral brain data at day 12 post infection


t.test(qpcr_brain_NF_FN_D12$fc.mean,qpcr_brain_NN_D12$fc.mean)

# this p value of 0.05 meetings our criteria (p-value <=.05) and therefore shows significance

```


```{r, echo=FALSE}

```

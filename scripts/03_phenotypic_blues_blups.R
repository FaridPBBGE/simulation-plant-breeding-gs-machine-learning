## Install required libraries
install.packages(c("lme4", "emmeans", "ggplot2", "ggpubr", "rrBLUP", "AGHmatrix"))

#==============================
# BLUE calculation

#==============================

## Load required libraries
library(lme4)
library(emmeans)

## Load Phenotype data
pheno<- read.delim("phenotypic_field_data.tsv", sep = "\t", header = TRUE)

## Ensure all variables are factors
pheno$Genotype<- as.factor(pheno$Genotype)
pheno$Environment<- as.factor(pheno$Environment)
pheno$Replication<- as.factor(pheno$Replication)

## Fit linear Mixed Model for MET
blue_model<- lmer(
  Yield ~ Genotype +
    (1 | Environment) +
    (1 | Environment:Replication) +
    (1 | Genotype:Environment),
  data = pheno
)

## Extract Blue value to a table/dataformat using emmeans package
blue_table<- as.data.frame(emmeans(blue_model, ~ Genotype))

## Clean up the output table
blue_clean<- blue_table[, c("Genotype", "emmean")]
colnames(blue_clean)<- c("Line", "BLUE_Yield")

## Save the BLUE yield data into TSV format
write.table(
  blue_clean,
  file = "BLUE_yield.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

#======================
# BLUP calculation
#======================

## Fit linear Mixed Model for MET (only main difference between BLUE and BLUP is to consider Genotype effect as random in BLUP model, where BLUE consider it as fixed effect, which will be used in selection, GWAS)

blup_model<- lmer(
  Yield ~ (1 | Genotype) +
    (1 | Environment) +
    (1 | Environment:Replication) +
    (1 | Genotype:Environment),
  data = pheno
)

## manual calculation to get BLUP value for yield
grand_mean<- fixef(blup_model)["(Intercept)"]

random_effect<- ranef(blup_model)$Genotype

blup_clean<- data.frame(
  Line = rownames(random_effect),
  BLUP_yield = grand_mean + random_effect$`(Intercept)`
)

## Alternatively, using coef() function from lme4 package
blup_clean_alt<- data.frame(
  Line = rownames(coef(blup_model)$Genotype),
  Blup_yield_alt = coef(blup_model)$Genotype$`(Intercept)`
)

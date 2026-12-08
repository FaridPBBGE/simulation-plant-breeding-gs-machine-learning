#=====================================================================
# CROP-A VIRTUAL BREEDING SIMULATION: DATA GENERATION
# =====================================================================
set.seed(123) # For reproducibility

## 1. Parameters Setup
n_genotypes<- 500
n_markers<-5000
n_pops<- 3
n_locations<- 6
n_years<- 3
n_reps<- 2
missing_rate<- 0.05

## 2. Genetic architecture
n_minor_qtl<- 10
n_major_qtl<- 5
n_total_qtl<- n_minor_qtl + n_major_qtl

## 3. Generating genotypic data with population structure
# Divide genotypes into 3 subpopulations
pop_allocation<- c(rep(1,200), rep(2, 150), rep(3, 150))

# Base minor allele frequency (MAF)
base_maf<- runif(n_markers, min = 0.05, max = 0.5) #runif=random uniform. It generates random numbers from a uniform statistical distribution—meaning every single number between given minimum and maximum limits has an equal chance of being chosen.

# Creating sub-population structure by drifted allele freq. for each pop
sub_pop_maf<- matrix(data = 0, nrow = n_pops, ncol = n_markers)
for(k in 1:n_pops){
  drift<- rnorm(n_markers, mean =0, sd=0.08)
  sub_pop_maf[k, ]<- pmax(0.01, pmin(0.99, base_maf + drift))
}

# Generate homozygous markeer matrix (0 or 2)
hom_marker<- matrix(data = 0, nrow = n_genotypes, ncol = n_markers)
rownames(hom_marker)<- paste0("G_", sprintf("%03d",1:n_genotypes))
colnames(hom_marker)<- paste0("SNP_", sprintf("%04d", 1:n_markers))

#sprintf() is stands for String Print Format. Its main job in our script is to take raw numbers (like 1, 2, 3...) and force them into a clean, uniform text format with leading zeros (like 001, 002, 003...)
# Here is the exact breakdown of what "%03d" tells R to do:
# % : This acts as a starter flag. It tells R,"A formatting rule is coming next."
# 0 : This is the padding character. It tells R, "If the number is too short to fill the required space, pad the front of it with zeros."
# 3 : This is the total width. It tells R, "The final output string must be exactly 3 characters wide."
# d : This stands for digit (specifically, a decimal integer). It tells R, "Expect a whole number here."
for(geno in 1:n_genotypes) {
  sp<- pop_allocation[geno]
  # Since it's a selfed diploid, we simulate homozygous loci directly (0 or 2 copies)
  alleles<- rbinom(n_markers, 1, sub_pop_maf[sp,]) * 2
  hom_marker[geno, ]<- alleles
}

## 4. Add QTL effect and compute True Breeding value
qtl_indice<- sample(1:n_markers, n_total_qtl)

# assign QTL effects: 10 minor and 5 major effects
minor_effect<- rnorm(n_minor_qtl, mean = 0, sd=0.2)
major_effect<- rnorm(n_major_qtl, mean = 0,sd=1.0)
qtl_effect<-c(minor_effect, major_effect)

# Calculate True Breeding Value (TBV) using true QTL positions
X_qtl<- hom_marker[, qtl_indice]
tbv_raw<- X_qtl %*% qtl_effect

# Scale raw TBV value to have a true genetic variance (Vg) of 1.0 for ease of heritablity set up i.e. in short it is called standardization of raw TBV value
Vg<- 1.0
TBV<- (tbv_raw - mean(tbv_raw))/sd(tbv_raw) * sqrt(Vg)
names(TBV)<- rownames(hom_marker)

## 5. Intorduce missing data to the markers
Marker_missing<- hom_marker
total_cells<- n_genotypes * n_markers
missing_indice<- sample(1:total_cells, round(total_cells * missing_rate))
Marker_missing[missing_indice]<- NA

## 6. Generate Multi-Environment Trial (MET) phenotypic data
# Define Env.
env<- expand.grid(Location = paste0("LOc_", 1:n_locations), Year = paste0("Yr_", 2024:(2024 + n_years-1)))
env$Env<- paste0(env$Location, "_", env$Year)
n_env<- nrow(env)

# Define Environmental main effects ( yield/ trait baseline shifts per env)
env_effects<- rnorm(n_env, mean = 0, sd = 1.5) 
names(env_effects)<- env$Env

# Define GxE variance (Vge) (~25% of Vg)
Vge<- 0.25

# Generate GxE effect matrix
GxE_matrix<- matrix(rnorm(n_genotypes * n_env, mean = 0, sd = sqrt(Vge)),nrow = n_genotypes, ncol = n_env)
rownames(GxE_matrix)<- rownames(hom_marker)
colnames(GxE_matrix) <- env$Env

# Calculate residual variance (Ve) based on plot-basis heritability H^2 = 0.4
## H^2 = V_G / (V_G + V_GE + V_e) -> 0.4 = 1 / (1 + 0.25 + V_e) -> V_e = 1.25
Ve <- 1.25

## 7. Build the final phenotype dataframe
mean_yield<- 5.5  # Base yield mean of CROP-A (e.g. tons/ha)

# create an empty list for handling large dataframe for handling R memory-issue and fasting caluclation
pheno_list<- list()

# for tracking tally number during running loop that will be handling 3 loops for three factors/variables
counter<- 1

# for loop for environment
for(e in 1:n_env) {
  env_name<- env$Env[e]
  loc_name<- env$Location[e]
  yr_name<- env$Year[e]
  e_eff<- env_effects[env_name]
  
# for loop for genotypes
  for(g in 1: n_genotypes) {
    geno_name<- rownames(hom_marker)[g]
    geno_eff<- TBV[geno_name]
    gxe_eff<- GxE_matrix[geno, env_name]
  
# for loop for replication
    for (r in 1:n_reps) {
    
    # add plot-level random-error
    error<- rnorm(1, mean = 0, sd = sqrt(Ve))
    
    # compbine into phenotypic value
    yield<- mean_yield + geno_eff + e_eff + gxe_eff + error
    
    pheno_list[[counter]] <- data.frame(
      Genotype = geno_name,
      SubPop = paste0("Pop_", pop_allocation[g]),
      Location = loc_name,
      Year = yr_name,
      Environment = env_name,
      Replication = paste0("Rep_", r),
      Yield = yield,
      stringsAsFactors = FALSE
    )
    counter<- counter + 1
    }
    
  }
}

phenotype_data<- do.call(rbind, pheno_list )

# save genotype, breeding value,and qtl effect data separately for downstream analysis
# geneotype data
genotype_data<- Marker_missing

# breeding value
true_breeding_value<- TBV

# QTL effect
metadata_qtl<- data.frame(Marker_Index= qtl_indice, True_Effect= qtl_effect)

## Save all the simulated data for analysis
# save phenotypic data as tsv format
write.table(phenotype_data,
            file = "phenotypic_field_data.tsv",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

# save genotypic data
write.table(genotype_data,
            file = "genotype_data.tsv",
            sep = "\t",
            row.names = TRUE,
            col.names = NA,
            quote = FALSE)

# save true breeding value
# convert vector data to dataframe before saving to tsv format
tbv_df<- data.frame(Genotype_ID = names(true_breeding_value),
                    True_Breeding_Value = true_breeding_value)
write.table(tbv_df,
            file = "true_breeding_value.tsv",
            sep = "\t",
            row.names = TRUE,
            col.names = NA,
            quote = FALSE)

# save QTL metadata
write.table(metadata_qtl,
            file = "qtl_metadata.tsv",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

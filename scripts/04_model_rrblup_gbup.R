## install rrBLUP package
install.packages("rrBLUP")

## load required package
library(rrBLUP)

# ====================================================================
# PIPELINE STAGE 1: MODEL EVALUATION & FOLD SCREENING (Cross-Validation)
# Use when: Assessing prediction accuracy (r), evaluating fold sizes (2 to 10),
# and comparing rrBLUP performance against other models.
# ====================================================================
## load required package
library(rrBLUP)

## Create a function (will be helpful for plotting all the data)
run_rrblup_cv<- function(pheno, marker_matrix, folds = 2:10, n_repeat = 10, seed = 786) {
  set.seed(seed)
  Z<- scale(as.matrix(marker_matrix), center = TRUE, scale = FALSE)
  n<- length(pheno)
  
  fold_summary<- data.frame()
  all_repeats_df<- data.frame()
  
  for (k in folds) {
    repeat_corrs<- numeric(n_repeat) ## Pre-allocates Memory (R Efficiency)
    
    for (r in 1:n_repeat) {
      fold_ids<- sample(rep(1:k, length.out = n))
      pred_gebv<- numeric(n)   ##P re-allocates Memory (R Efficiency)
      
      for (f in 1:k) {
        val_idx<- which(fold_ids == f)
        train_idx<- setdiff(1:n, val_idx)
        
        fit_model<- mixed.solve(y = pheno[train_idx], Z = Z[train_idx, ], method="REML")
        pred_gebv[val_idx]<- Z[train_idx, ] %*% fit_model$u
        
      }
      repeat_corrs[r]<- cor(pheno, pred_gebv, use = "complete.obs") 
      
    }
    
    # Save repeat-level accuracy data for boxplots plotting
    all_repeats_df <- rbind(all_repeats_df, data.frame(
      Fold = factor(k),
      Repeat = 1:n_repeat,
      Accuracy = repeat_corrs
    ))  
    
    # Save mean and SD summary per fold
    fold_summary<- rbind(fold_summary, data.frame(
      Fold = k,
      Mean_accuracy = mean(repeat_corrs),
      SD_accuracy = sd(repeat_corrs)
    ))
  }
  
  # Identify the best performing fold size
  best_fold<- fold_summary$Fold[which.max(fold_summary$Mean_accuracy)]
  
  return(list(
    summary = fold_summary,
    repeats_data = all_repeats_df, 
    best_fold = best_fold
  ))
}


## Apply the newly created function to the data

# load phenotype data
pheno_blue<- read.delim("BLUE_yield.tsv", header = TRUE, sep = "\t")

# load genotype data
genotype_marker<- read.delim("imputed_genotype_data.txt", header = TRUE, sep = "\t", row.names = 1)

# Find common IDs present in both datasets
common_ID<- intersect(pheno_blue$Line, rownames(genotype_marker))

# Align ID of both datasets in the same order (for this, always need to be used match() right after intersect())
pheno_blue_aligned<- pheno_blue[match(common_ID, pheno_blue$Line), ]
genotype_marker_aligned<- genotype_marker[match(common_ID, rownames(genotype_marker)), ]

# Verify if the alignment of ID in both datasets are exact
identical(as.character(pheno_blue_aligned$Line), rownames(genotype_marker_aligned))

# Apply the function to the loaded datasets
cv_result_rrblup<- run_rrblup_cv(
  pheno = pheno_blue_aligned$BLUE_Yield,
  marker_matrix = genotype_marker_aligned,
  folds = 2:10, 
  n_repeat = 10, 
  seed = 786
)

# Show best fold split
print(paste("Optimal Fold Size:", cv_result_rrblup$best_fold))

# Show mean accuracy across fold sizes (2:10)
print(cv_result_rrblup$summary)

## Save the result of repeat-level accuracy
write.table(
  cv_result_rrblup$repeats_data,
  file = "rrBLUP_Fold_optimization_results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

#=================================================================

# Visaulization of Fold optimization results

#=================================================================

## Load required libraries
library(ggplot2)

## Option-A: Line Plot with Error Bars
plot_line<- ggplot(cv_result_rrblup$summary, aes(x = factor(Fold), y = Mean_accuracy, group = 1)) + #group =1  tells R to treat all data points across discrete factor levels as a single continuous line.
  geom_line(color = "steelblue", linewidth = 1) +
  
  # Error bars showing +/- 1 Standard Deviation across repeats
  geom_errorbar(aes(ymin = Mean_accuracy - SD_accuracy,
                    ymax = Mean_accuracy + SD_accuracy), width = 0.2, color = "grey30", linewidth= 0.7) +
  
  # Points highlighting the optimal fold in red
  geom_point(aes(color = (Fold == cv_result_rrblup$best_fold)), size = 3.5) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"), 
                     labels = c("Folds", "Optimal Fold"), name = "Status") +
					 
  # Clean labels and plain white publication theme
  labs(
    title = "Genomic Prediction Accuracy Across Fold Splits",
    x = "Fold Split (k)",
    y = expression("Mean Accuracy ("*r*") ± SD")
  ) + 
  
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")


## Option-B:Boxplot with Raw Distribution Points (Shows Variance per Fold)

plot_box<- ggplot(cv_result_rrblup$repeats_data, aes(x = Fold, y = Accuracy, fill = Fold)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  annotate("rect",
           xmin = as.numeric(factor(cv_result_rrblup$best_fold)) - 0.4,
           xmax = as.numeric(factor(cv_result_rrblup$best_fold)) + 0.4,
           ymin = -Inf,
           ymax = Inf,
           alpha = 0.15, 
           fill = "red") +
  labs(
    title = "Prediction Accuracy Distribution Across Folds and Repeats",
    x = "Fold Split (k)",
    y = expression("Prediction Accuracy ("*r*")")
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5,
                                  face = "bold",
                                  ))
print(plot_box)




# ==============================================================================
# PIPELINE STAGE 2: PRODUCTION MODEL & FINAL GEBV EXTRACTION (Full Dataset)
# Use when: Model evaluation is complete and need final GEBVs / marker 
# effects (u) using 100% of data to select top breeding lines or predict unphenotyped plants.
# ====================================================================

## Align phenotype and genotype data to make sure name are correct and in correct order
# load phenotype data
pheno_blue<- read.delim("BLUE_yield.tsv", header = TRUE, sep = "\t")

# load genotype data
genotype_marker<- read.delim("imputed_genotype_data.txt", header = TRUE, sep = "\t", row.names = 1)

# Find common IDs present in both datasets
common_ID<- intersect(pheno_blue$Line, rownames(genotype_marker))

# Align ID of both datasets in the same order (for this, always need to be used match() right after intersect())
pheno_blue_aligned<- pheno_blue[match(common_ID, pheno_blue$Line), ]
genotype_marker_aligned<- genotype_marker[match(common_ID, rownames(genotype_marker)), ]

# Verify if the alignment of ID in both datasets are exact
identical(as.character(pheno_blue_aligned$Line), rownames(genotype_marker_aligned))

## Calculate rrBLUP (Ridge Regression BLUP) (SNP-BLUP) using rrBLUP package

#====================================================
# Note: Both mixed.solve() and kin.blup() are core functions in the rrBLUP package used to solve linear mixed models for genomic prediction, but they approach the estimation from two different angles: Marker-based (SNP-BLUP) versus Relationship-based (GBLUP)

#mixed.solve() is for SNP-BLUP (Ridge Regression) and kin.blup() for GBLUP (Kinship BLUP) (it can be done with GAPIT as well)

# mixed.solve() cannot handle NA in data; kin.blup() can handle NA in data automatically
#=====================================================

## Format input data: Before starting rrBLUP calculation, marker needs to be centered (-1, 0, 1); kin.blup() will handle it automatically.  It can be done two ways: 
Z<- as.matrix(genotype_marker_aligned) - 1 # manual
# Or
Z<- scale(as.matrix(genotype_marker_aligned), center = TRUE, scale = FALSE)
y<- pheno_blue_aligned$BLUE_Yield

## Run Ridge Regression
rr_fit<- mixed.solve(y= y, Z = Z, method="REML")

## Extract estimated SNP marker effects
marker_effect<- rr_fit$u

## Calculate GEBVs by multiplying genotype matrix by marker effects
gebv_rrblup_values<- Z %*% marker_effect + as.numeric(rr_fit$beta)

## save gebv output in a dataframe
gebv_rrblup_df<- data.frame(
  Line = rownames(gebv_rrblup_values),
  GEBV = gebv_rrblup_values[, 1]
)

head(gebv_rrblup_df)

## save the result in txt file
write.table(
  gebv_rrblup_df,
  file = "GP_rrBLUP.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

          
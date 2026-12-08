## Install BGLR package
install.packages("BGLR")

## Loading required libraries
library(BGLR)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# MOdel Name: BayesA

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


#========================================================================
# PIPELINE STAGE 1: Bayesian Cross-Validation Pipeline (BayesA)
#========================================================================

## Create a function (will be helpful for plotting all the data)
run_bayesian_cv <- function(pheno, marker_matrix, model_type = "BayesA",
                           folds = 2:10, n_repeat = 5, 
                           nIter = 3000, burnIn = 1000, seed = 786) {
  set.seed(seed)
  Z <- scale(as.matrix(marker_matrix), center = TRUE, scale = FALSE)
  n <- length(pheno)
  
  fold_summary <- data.frame()
  all_repeats_df <- data.frame()
  
  for (k in folds) {
    repeat_corrs <- numeric(n_repeat)
    
    for (r in 1:n_repeat) {
      fold_ids <- sample(rep(1:k, length.out = n))
      pred_gebv <- numeric(n)
      
      for (f in 1:k) {
        val_idx <- which(fold_ids == f)
        
        # Mask validation phenotypes with NA for BGLR
        y_cv <- pheno
        y_cv[val_idx] <- NA
        
        # Define ETA structure for BGLR
        ETA <- list(list(X = Z, model = model_type))
        
        # Fit Bayesian model quietly (verbose = FALSE suppresses console log)
        fit_bayes <- BGLR(
          y = y_cv, 
          ETA = ETA, 
          response_type = "gaussian", 
          nIter = nIter, 
          burnIn = burnIn, 
          verbose = FALSE
        )
        
        # Extract predicted GEBV values for validation fold
        pred_gebv[val_idx] <- fit_bayes$yHat[val_idx]
      }
      
      # Calculate correlation accuracy for repeat r
      repeat_corrs[r] <- cor(pheno, pred_gebv, use = "complete.obs")
    }
    
    # Store repeat-level accuracy data
    all_repeats_df <- rbind(all_repeats_df, data.frame(
      Fold = factor(k),
      Repeat = 1:n_repeat,
      Accuracy = repeat_corrs
    ))
    
    # Store fold summary statistics
    fold_summary <- rbind(fold_summary, data.frame(
      Fold = k,
      Mean_Accuracy = mean(repeat_corrs),
      SD_Accuracy = sd(repeat_corrs)
    ))
  }
  
  # Identify best fold split
  best_fold <- fold_summary$Fold[which.max(fold_summary$Mean_Accuracy)]
  
  return(list(
    summary = fold_summary,
    repeats_data = all_repeats_df,
    best_fold = best_fold,
    model = model_type
  ))
  
}

## note: just change the model name for model_type, such as, "BayesA", "BayesB", and "BL"



## Apply the newly created function to the data

#load phenotype data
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
cv_bayesA_results <- run_bayesian_cv(
  pheno = pheno_blue_aligned$BLUE_Yield,
  marker_matrix = genotype_marker_aligned,
  model_type = "BayesA",
  folds = 2:10,
  n_repeat = 5,      # Adjust repeats based on computing time
  nIter = 3000,
  burnIn = 1000,
  seed = 786
)

# Show best fold split
print(paste("Optimal Fold Size:", cv_bayesA_results$best_fold))

# Show mean accuracy across fold sizes (2:10)
print(cv_bayesA_results$summary)

## Save the result of repeat-level accuracy
write.table(
  cv_bayesA_results$repeats_data,
  file = "BayesA_Fold_optimization_results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


#=======================================================================
# Visualization of Fold optimization results
#=======================================================================

## Load required libraries
library(ggplot2)

## Option-A: Line Plot with Error Bars


## Option-B:Boxplot with Raw Distribution Points (Shows Variance per Fold)

ggplot(cv_bayesA_results$repeats_data, aes(x = Fold, y = Accuracy, fill = Fold)) +
  # Highlight optimal fold split with transparent red background rectangle
  annotate(
    "rect",
    xmin = as.numeric(factor(cv_bayesA_results$best_fold)) - 0.4,
    xmax = as.numeric(factor(cv_bayesA_results$best_fold)) + 0.4,
    ymin = -Inf,
    ymax = Inf,
    alpha = 0.15,
    fill = "red"
  ) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.7, size = 1.5) +
  labs(
    title = paste("Genomic Prediction Accuracy Across Folds (", cv_bayesA_results$model, ")", sep = ""),
    x = "Fold Split (k)",
    y = expression("Prediction Accuracy ("*r*")")
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none" # Hide fold fill legend as x-axis labels show fold splits
  )
  
 
 # ==============================================================================
# PIPELINE STAGE 2: PRODUCTION MODEL & FINAL GEBV EXTRACTION (100% Dataset)
# Use when: Model evaluation is complete and need final GEBVs / marker 
# effects (u) using 100% of data to select top breeding lines or predict unphenotyped plants.
# ====================================================================
 
Z_full <- scale(as.matrix(genotype_marker_aligned), center = TRUE, scale = FALSE)
y_full <- pheno_blue_aligned$BLUE_Yield

ETA_full <- list(list(X = Z_full, model = "BayesA"))

fit_bayesA_final <- BGLR(
  y = y_full,
  ETA = ETA_full,
  response_type = "Gaussian",
  nIter = 10000,      # Higher iterations for final parameter convergence
  burnIn = 2000,
  verbose = TRUE
)

# Extract estimated marker effects (b) and posterior mean GEBVs (yHat)
marker_effects_bayesA <- fit_bayesA_final$ETA[[1]]$b
gebv_bayesA_values    <- fit_bayesA_final$yHat

# Save GEBV results to a structured data frame
gebv_bayesA_df <- data.frame(
  Line = rownames(genotype_marker_aligned),
  GEBV = gebv_bayesA_values
)

head(gebv_bayesA_df)



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# MOdel Name: BayesB

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


#========================================================================
# PIPELINE STAGE 1: Bayesian Cross-Validation Pipeline (BayesA)
#========================================================================

## Create a function (will be helpful for plotting all the data)
run_bayesian_cv <- function(pheno, marker_matrix, model_type = "BayesB",
                           folds = 2:10, n_repeat = 5, 
                           nIter = 3000, burnIn = 1000, seed = 786) {
  set.seed(seed)
  Z <- scale(as.matrix(marker_matrix), center = TRUE, scale = FALSE)
  n <- length(pheno)
  
  fold_summary <- data.frame()
  all_repeats_df <- data.frame()
  
  for (k in folds) {
    repeat_corrs <- numeric(n_repeat)
    
    for (r in 1:n_repeat) {
      fold_ids <- sample(rep(1:k, length.out = n))
      pred_gebv <- numeric(n)
      
      for (f in 1:k) {
        val_idx <- which(fold_ids == f)
        
        # Mask validation phenotypes with NA for BGLR
        y_cv <- pheno
        y_cv[val_idx] <- NA
        
        # Define ETA structure for BGLR
        ETA <- list(list(X = Z, model = model_type))
        
        # Fit Bayesian model quietly (verbose = FALSE suppresses console log)
        fit_bayes <- BGLR(
          y = y_cv, 
          ETA = ETA, 
          response_type = "gaussian", 
          nIter = nIter, 
          burnIn = burnIn, 
          verbose = FALSE
        )
        
        # Extract predicted GEBV values for validation fold
        pred_gebv[val_idx] <- fit_bayes$yHat[val_idx]
      }
      
      # Calculate correlation accuracy for repeat r
      repeat_corrs[r] <- cor(pheno, pred_gebv, use = "complete.obs")
    }
    
    # Store repeat-level accuracy data
    all_repeats_df <- rbind(all_repeats_df, data.frame(
      Fold = factor(k),
      Repeat = 1:n_repeat,
      Accuracy = repeat_corrs
    ))
    
    # Store fold summary statistics
    fold_summary <- rbind(fold_summary, data.frame(
      Fold = k,
      Mean_Accuracy = mean(repeat_corrs),
      SD_Accuracy = sd(repeat_corrs)
    ))
  }
  
  # Identify best fold split
  best_fold <- fold_summary$Fold[which.max(fold_summary$Mean_Accuracy)]
  
  return(list(
    summary = fold_summary,
    repeats_data = all_repeats_df,
    best_fold = best_fold,
    model = model_type
  ))
  
}

## note: just change the model name for model_type, such as, "BayesA", "BayesB", and "BL"



## Apply the newly created function to the data

#load phenotype data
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
cv_bayesB_results <- run_bayesian_cv(
  pheno = pheno_blue_aligned$BLUE_Yield,
  marker_matrix = genotype_marker_aligned,
  model_type = "BayesA",
  folds = 2:10,
  n_repeat = 5,      # Adjust repeats based on computing time
  nIter = 3000,
  burnIn = 1000,
  seed = 786
)

# Show best fold split
print(paste("Optimal Fold Size:", cv_bayesB_results$best_fold))

# Show mean accuracy across fold sizes (2:10)
print(cv_bayesB_results$summary)

## Save the result of repeat-level accuracy
write.table(
  cv_bayesB_results$repeats_data,
  file = "BayesB_Fold_optimization_results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


#=======================================================================
# Visualization of Fold optimization results
#=======================================================================

## Load required libraries
library(ggplot2)

## Option-A: Line Plot with Error Bars


## Option-B:Boxplot with Raw Distribution Points (Shows Variance per Fold)

ggplot(cv_bayesB_results$repeats_data, aes(x = Fold, y = Accuracy, fill = Fold)) +
  # Highlight optimal fold split with transparent red background rectangle
  annotate(
    "rect",
    xmin = as.numeric(factor(cv_bayesB_results$best_fold)) - 0.4,
    xmax = as.numeric(factor(cv_bayesB_results$best_fold)) + 0.4,
    ymin = -Inf,
    ymax = Inf,
    alpha = 0.15,
    fill = "red"
  ) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.7, size = 1.5) +
  labs(
    title = paste("Genomic Prediction Accuracy Across Folds (", cv_bayesB_results$model, ")", sep = ""),
    x = "Fold Split (k)",
    y = expression("Prediction Accuracy ("*r*")")
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none" # Hide fold fill legend as x-axis labels show fold splits
  )
  
 
 # ==============================================================================
# PIPELINE STAGE 2: PRODUCTION MODEL & FINAL GEBV EXTRACTION (100% Dataset)
# Use when: Model evaluation is complete and need final GEBVs / marker 
# effects (u) using 100% of data to select top breeding lines or predict unphenotyped plants.
# ====================================================================
 
Z_full <- scale(as.matrix(genotype_marker_aligned), center = TRUE, scale = FALSE)
y_full <- pheno_blue_aligned$BLUE_Yield

ETA_full <- list(list(X = Z_full, model = "BayesB"))

fit_bayesB_final <- BGLR(
  y = y_full,
  ETA = ETA_full,
  response_type = "gaussian",
  nIter = 10000,      # Higher iterations for final parameter convergence
  burnIn = 2000,
  verbose = TRUE
)

# Extract estimated marker effects (b) and posterior mean GEBVs (yHat)
marker_effects_bayesB <- fit_bayesB_final$ETA[[1]]$b
gebv_bayesB_values    <- fit_bayesB_final$yHat

# Save GEBV results to a structured data frame
gebv_bayesB_df <- data.frame(
  Line = rownames(genotype_marker_aligned),
  GEBV = gebv_bayesB_values
)

head(gebv_bayesB_df)



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# MOdel Name: BL

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


#========================================================================
# PIPELINE STAGE 1: Bayesian Cross-Validation Pipeline (BL)
#========================================================================

## Create a function (will be helpful for plotting all the data)
run_bayesian_cv <- function(pheno, marker_matrix, model_type = "BayesA",
                           folds = 2:10, n_repeat = 5, 
                           nIter = 3000, burnIn = 1000, seed = 786) {
  set.seed(seed)
  Z <- scale(as.matrix(marker_matrix), center = TRUE, scale = FALSE)
  n <- length(pheno)
  
  fold_summary <- data.frame()
  all_repeats_df <- data.frame()
  
  for (k in folds) {
    repeat_corrs <- numeric(n_repeat)
    
    for (r in 1:n_repeat) {
      fold_ids <- sample(rep(1:k, length.out = n))
      pred_gebv <- numeric(n)
      
      for (f in 1:k) {
        val_idx <- which(fold_ids == f)
        
        # Mask validation phenotypes with NA for BGLR
        y_cv <- pheno
        y_cv[val_idx] <- NA
        
        # Define ETA structure for BGLR
        ETA <- list(list(X = Z, model = model_type))
        
        # Fit Bayesian model quietly (verbose = FALSE suppresses console log)
        fit_bayes <- BGLR(
          y = y_cv, 
          ETA = ETA, 
          response_type = "gaussian", 
          nIter = nIter, 
          burnIn = burnIn, 
          verbose = FALSE
        )
        
        # Extract predicted GEBV values for validation fold
        pred_gebv[val_idx] <- fit_bayes$yHat[val_idx]
      }
      
      # Calculate correlation accuracy for repeat r
      repeat_corrs[r] <- cor(pheno, pred_gebv, use = "complete.obs")
    }
    
    # Store repeat-level accuracy data
    all_repeats_df <- rbind(all_repeats_df, data.frame(
      Fold = factor(k),
      Repeat = 1:n_repeat,
      Accuracy = repeat_corrs
    ))
    
    # Store fold summary statistics
    fold_summary <- rbind(fold_summary, data.frame(
      Fold = k,
      Mean_Accuracy = mean(repeat_corrs),
      SD_Accuracy = sd(repeat_corrs)
    ))
  }
  
  # Identify best fold split
  best_fold <- fold_summary$Fold[which.max(fold_summary$Mean_Accuracy)]
  
  return(list(
    summary = fold_summary,
    repeats_data = all_repeats_df,
    best_fold = best_fold,
    model = model_type
  ))
  
}

## note: just change the model name for model_type, such as, "BayesA", "BayesB", and "BL"



## Apply the newly created function to the data

#load phenotype data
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
cv_BL_results <- run_bayesian_cv(
  pheno = pheno_blue_aligned$BLUE_Yield,
  marker_matrix = genotype_marker_aligned,
  model_type = "BL",
  folds = 2:10,
  n_repeat = 5,      # Adjust repeats based on computing time
  nIter = 3000,
  burnIn = 1000,
  seed = 786
)

# Show best fold split
print(paste("Optimal Fold Size:", cv_BL_results$best_fold))

# Show mean accuracy across fold sizes (2:10)
print(cv_BL_results$summary)

## Save the result of repeat-level accuracy
write.table(
  cv_BL_results$repeats_data,
  file = "BL_Fold_optimization_results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


#=======================================================================
# Visualization of Fold optimization results
#=======================================================================

## Load required libraries
library(ggplot2)

## Option-A: Line Plot with Error Bars


## Option-B:Boxplot with Raw Distribution Points (Shows Variance per Fold)

ggplot(cv_BL_results$repeats_data, aes(x = Fold, y = Accuracy, fill = Fold)) +
  # Highlight optimal fold split with transparent red background rectangle
  annotate(
    "rect",
    xmin = as.numeric(factor(cv_BL_results$best_fold)) - 0.4,
    xmax = as.numeric(factor(cv_BL_results$best_fold)) + 0.4,
    ymin = -Inf,
    ymax = Inf,
    alpha = 0.15,
    fill = "red"
  ) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.7, size = 1.5) +
  labs(
    title = paste("Genomic Prediction Accuracy Across Folds (", cv_BL_results$model, ")", sep = ""),
    x = "Fold Split (k)",
    y = expression("Prediction Accuracy ("*r*")")
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none" # Hide fold fill legend as x-axis labels show fold splits
  )
  
 
 # ==============================================================================
# PIPELINE STAGE 2: PRODUCTION MODEL & FINAL GEBV EXTRACTION (100% Dataset)
# Use when: Model evaluation is complete and need final GEBVs / marker 
# effects (u) using 100% of data to select top breeding lines or predict unphenotyped plants.
# ====================================================================
 
Z_full <- scale(as.matrix(genotype_marker_aligned), center = TRUE, scale = FALSE)
y_full <- pheno_blue_aligned$BLUE_Yield

ETA_full <- list(list(X = Z_full, model = "BayesA"))

fit_bayesA_final <- BGLR(
  y = y_full,
  ETA = ETA_full,
  response_type = "gaussian",
  nIter = 10000,      # Higher iterations for final parameter convergence
  burnIn = 2000,
  verbose = TRUE
)

# Extract estimated marker effects (b) and posterior mean GEBVs (yHat)
marker_effects_bayesA <- fit_BL_final$ETA[[1]]$b
gebv_BL_values    <- fit_BL_final$yHat

# Save GEBV results to a structured data frame
gebv_BL_df <- data.frame(
  Line = rownames(genotype_marker_aligned),
  GEBV = gebv_BL_values
)

head(gebv_BL_df)

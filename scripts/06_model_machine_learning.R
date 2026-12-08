# =====================================================================
# 06. GENOMIC PREDICTION: MACHINE LEARNING (RANDOM FOREST & SVM)
# =====================================================================
# Pipeline:
#   1. Repeated k-fold cross-validation (k = 2..10) for RF & SVM (RBF)
#   2. Fold optimization plots (Boxplots + Mean ± SD Error-Bar Curves)
#   3. Final production model training on full population
#   4. GEBV extraction, SNP importance ranking, & TBV accuracy check
# =====================================================================

library(ranger)   # Fast Random Forest implementation
library(e1071)    # Support Vector Machines (SVM)
library(dplyr)    # Data manipulation
library(ggplot2)  # Publication-grade visualizations

# Ensure output directories exist
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/predictions", recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. Load & Verify Aligned Phenotype (BLUEs) and Genotype Data
# ---------------------------------------------------------------------
# Assumes `pheno_blue_aligned` and `genotype_marker_aligned` are in memory
# from scripts 02 & 03, or load them directly from processed files:
# pheno_blue_aligned      <- read.csv("data/processed/pheno_blue_aligned.csv")
# genotype_marker_aligned <- as.matrix(read.csv("data/processed/genotype_marker_aligned.csv", row.names = 1))

stopifnot(identical(as.character(pheno_blue_aligned$Genotype), rownames(genotype_marker_aligned)))

# ---------------------------------------------------------------------
# 2. Repeated k-Fold Cross-Validation Function for ML Models
# ---------------------------------------------------------------------
run_ml_cv <- function(pheno, marker_matrix, model_type = c("RF", "SVM"),
                      folds = 2:10, n_repeat = 5,
                      num_trees = 500, svm_cost = 1, svm_epsilon = 0.1,
                      seed = 786) {
  
  model_type <- match.arg(model_type)
  set.seed(seed)
  
  # Center & scale markers (essential for SVM RBF kernel distance stability)
  X <- scale(as.matrix(marker_matrix), center = TRUE, scale = TRUE)
  # Replace any zero-variance SNP columns (if any survived QC) with 0
  X[is.na(X)] <- 0
  
  n <- length(pheno)
  p <- ncol(X)
  
  fold_summary   <- data.frame()
  all_repeats_df <- data.frame()
  
  message(sprintf("Running %s cross-validation across folds %d to %d (%d repeats)...",
                  model_type, min(folds), max(folds), n_repeat))
  
  for (k in folds) {
    repeat_corrs <- numeric(n_repeat)
    
    for (r in 1:n_repeat) {
      fold_ids  <- sample(rep(1:k, length.out = n))
      pred_gebv <- numeric(n)
      
      for (f in 1:k) {
        val_idx   <- which(fold_ids == f)
        train_idx <- which(fold_ids != f)
        
        X_train <- X[train_idx, , drop = FALSE]
        y_train <- pheno[train_idx]
        X_val   <- X[val_idx, , drop = FALSE]
        
        if (model_type == "RF") {
          # Random Forest Regression (mtry = p/3 is standard for regression)
          fit_rf <- ranger(
            x = X_train,
            y = y_train,
            num.trees = num_trees,
            mtry = max(1, floor(p / 3)),
            min.node.size = 5,
            seed = seed + r + f,
            verbose = FALSE
          )
          pred_gebv[val_idx] <- predict(fit_rf, data = X_val)$predictions
          
        } else if (model_type == "SVM") {
          # Support Vector Regression with Radial Basis Function (RBF) kernel
          fit_svm <- svm(
            x = X_train,
            y = y_train,
            type = "eps-regression",
            kernel = "radial",
            cost = svm_cost,
            epsilon = svm_epsilon,
            scale = FALSE # Already scaled above
          )
          pred_gebv[val_idx] <- as.numeric(predict(fit_svm, newdata = X_val))
        }
      }
      
      # Pearson correlation (r) between observed BLUEs and predicted GEBVs
      repeat_corrs[r] <- cor(pheno, pred_gebv, use = "complete.obs")
    }
    
    all_repeats_df <- rbind(all_repeats_df, data.frame(
      Fold     = factor(k),
      Repeat   = 1:n_repeat,
      Accuracy = repeat_corrs,
      Model    = model_type
    ))
    
    fold_summary <- rbind(fold_summary, data.frame(
      Fold          = k,
      Mean_Accuracy = mean(repeat_corrs),
      SD_Accuracy   = sd(repeat_corrs),
      Model         = model_type
    ))
  }
  
  best_fold <- fold_summary$Fold[which.max(fold_summary$Mean_Accuracy)]
  
  return(list(
    summary      = fold_summary,
    repeats_data = all_repeats_df,
    best_fold    = best_fold,
    model        = model_type
  ))
}

# ---------------------------------------------------------------------
# 3. Execute Cross-Validation for Random Forest & SVM
# ---------------------------------------------------------------------
cv_rf_results <- run_ml_cv(
  pheno         = pheno_blue_aligned$BLUE_Yield,
  marker_matrix = genotype_marker_aligned,
  model_type    = "RF",
  folds         = 2:10,
  n_repeat      = 5,
  num_trees     = 500,
  seed          = 786
)

cv_svm_results <- run_ml_cv(
  pheno         = pheno_blue_aligned$BLUE_Yield,
  marker_matrix = genotype_marker_aligned,
  model_type    = "SVM",
  folds         = 2:10,
  n_repeat      = 5,
  svm_cost      = 1,
  svm_epsilon   = 0.1,
  seed          = 786
)

print(cv_rf_results$summary)
print(cv_svm_results$summary)

# ---------------------------------------------------------------------
# 4. Visualizations: Fold Optimization (Line + Error Bar & Boxplots)
# ---------------------------------------------------------------------
ml_combined_summary <- rbind(cv_rf_results$summary, cv_svm_results$summary)
ml_combined_repeats <- rbind(cv_rf_results$repeats_data, cv_svm_results$repeats_data)

# Plot A: Comparative Line Plot with Mean ± SD Error Bars
p_ml_line <- ggplot(ml_combined_summary, aes(x = factor(Fold), y = Mean_Accuracy, color = Model, group = Model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = Mean_Accuracy - SD_Accuracy,
        ymax = Mean_Accuracy + SD_Accuracy),
    width = 0.2,
    alpha = 0.75
  ) +
  scale_color_manual(values = c("RF" = "#1b9e77", "SVM" = "#d95f02")) +
  labs(
    title = "Machine Learning Fold Optimization: Random Forest vs. SVM",
    x = "Fold Split (k)",
    y = expression("Mean Prediction Accuracy ("*r*")"),
    color = "ML Algorithm"
  ) +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(p_ml_line)
ggsave("results/figures/ml_fold_optimization_lineplot.png", p_ml_line, width = 8, height = 5, dpi = 300)

# Plot B: Faceted Boxplot with Jittered Repeats
p_ml_box <- ggplot(ml_combined_repeats, aes(x = Fold, y = Accuracy, fill = Model)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.75, color = "black") +
  facet_wrap(~ Model, ncol = 2) +
  scale_fill_manual(values = c("RF" = "#1b9e77", "SVM" = "#d95f02")) +
  labs(
    title = "Repeat Accuracy Distribution Across Folds (RF vs. SVM)",
    x = "Fold Split (k)",
    y = expression("Prediction Accuracy ("*r*")")
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

print(p_ml_box)
ggsave("results/figures/ml_fold_optimization_boxplot.png", p_ml_box, width = 10, height = 5, dpi = 300)

# ---------------------------------------------------------------------
# 5. Production Model Fits on Full Dataset & GEBV Extraction
# ---------------------------------------------------------------------
set.seed(786)
X_full <- scale(as.matrix(genotype_marker_aligned), center = TRUE, scale = TRUE)
X_full[is.na(X_full)] <- 0
y_full <- pheno_blue_aligned$BLUE_Yield

# Final Random Forest Model (with impurity variable importance)
fit_rf_final <- ranger(
  x = X_full,
  y = y_full,
  num.trees = 1000,
  mtry = max(1, floor(ncol(X_full) / 3)),
  importance = "impurity",
  seed = 786
)

# Final SVM Model (RBF Kernel)
fit_svm_final <- svm(
  x = X_full,
  y = y_full,
  type = "eps-regression",
  kernel = "radial",
  cost = 1,
  epsilon = 0.1,
  scale = FALSE
)

# Compile Final ML GEBVs
ml_gebv_results <- data.frame(
  Genotype  = pheno_blue_aligned$Genotype,
  BLUE_Yield = y_full,
  GEBV_RF   = fit_rf_final$predictions,
  GEBV_SVM  = as.numeric(predict(fit_svm_final, newdata = X_full))
)

# Extract Top 20 Most Important SNPs from Random Forest
rf_var_imp <- data.frame(
  SNP        = names(fit_rf_final$variable.importance),
  Importance = as.numeric(fit_rf_final$variable.importance)
) %>%
  arrange(desc(Importance))

# Save outputs
write.csv(ml_gebv_results, "results/predictions/ml_gebv_predictions.csv", row.names = FALSE)
write.csv(rf_var_imp, "results/predictions/rf_snp_importance.csv", row.names = FALSE)
write.csv(ml_combined_summary, "results/predictions/ml_cv_summary.csv", row.names = FALSE)

# ---------------------------------------------------------------------
# 6. Optional: Verify Top RF SNPs Against Simulated True QTLs
# ---------------------------------------------------------------------
if (file.exists("qtl_metadata.tsv")) {
  qtl_meta <- read.delim("qtl_metadata.tsv")
  true_qtl_names <- paste0("SNP_", sprintf("%04d", qtl_meta$Marker_Index))
  top20_snps <- rf_var_imp$SNP[1:20]
  recovered <- intersect(top20_snps, true_qtl_names)
  
  message(sprintf("Top 20 RF markers recovered %d / %d simulated causal QTLs: %s",
                  length(recovered), length(true_qtl_names),
                  paste(recovered, collapse = ", ")))
}
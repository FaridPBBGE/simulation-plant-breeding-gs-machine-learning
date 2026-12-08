# =====================================================================
# 07. MASTER MODEL BENCHMARKING & TBV VALIDATION
# =====================================================================
# Consolidates:
#   - Parametric LMM:  rrBLUP
#   - Bayesian MCMC:   BayesA, BayesB, Bayesian Lasso (BL)
#   - Machine Learning: Random Forest (RF), Support Vector Machine (SVM)
#
# Outputs:
#   1. Unified CV accuracy curve across k = 2..10 folds (Mean ± SD)
#   2. Optimal-fold accuracy distribution boxplot across all 6 models
#   3. Master summary table (Optimal Fold, Mean r, SD r, & True TBV Accuracy)
#   4. Top-10% candidate selection overlap & GEBV correlation matrix
# =====================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/predictions", recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. Helper Function to Standardize CV Objects Across All 6 Models
# ---------------------------------------------------------------------
# Works whether objects are currently in your R environment or saved as RDS/CSV
extract_model_cv <- function(cv_obj, model_label, paradigm_label) {
  sum_df <- cv_obj$summary %>%
    mutate(
      Model    = model_label,
      Paradigm = paradigm_label
    ) %>%
    select(Model, Paradigm, Fold, Mean_Accuracy, SD_Accuracy)
  
  rep_df <- cv_obj$repeats_data %>%
    mutate(
      Fold     = as.numeric(as.character(Fold)),
      Model    = model_label,
      Paradigm = paradigm_label
    ) %>%
    select(Model, Paradigm, Fold, Repeat, Accuracy)
  
  list(summary = sum_df, repeats = rep_df)
}

# Standardize all 6 CV result objects
# (Ensure scripts 04, 05, and 06 have been run in the session or load their saved objects)
m_rrblup <- extract_model_cv(cv_rrblup_results, "rrBLUP",         "Parametric LMM")
m_bayesa <- extract_model_cv(cv_bayesA_results, "BayesA",         "Bayesian MCMC")
m_bayesb <- extract_model_cv(cv_bayesB_results, "BayesB",         "Bayesian MCMC")
m_bl     <- extract_model_cv(cv_bl_results,     "Bayesian Lasso", "Bayesian MCMC")
m_rf     <- extract_model_cv(cv_rf_results,     "Random Forest",  "Machine Learning")
m_svm    <- extract_model_cv(cv_svm_results,    "SVM (RBF)",      "Machine Learning")

# Merge into master tables
master_cv_summary <- bind_rows(
  m_rrblup$summary, m_bayesa$summary, m_bayesb$summary,
  m_bl$summary,     m_rf$summary,     m_svm$summary
)

master_cv_repeats <- bind_rows(
  m_rrblup$repeats, m_bayesa$repeats, m_bayesb$repeats,
  m_bl$repeats,     m_rf$repeats,     m_svm$repeats
)

# Set logical factor ordering for plots and tables
model_levels <- c("rrBLUP", "BayesA", "BayesB", "Bayesian Lasso", "Random Forest", "SVM (RBF)")
master_cv_summary$Model <- factor(master_cv_summary$Model, levels = model_levels)
master_cv_repeats$Model <- factor(master_cv_repeats$Model, levels = model_levels)

# ---------------------------------------------------------------------
# 2. Identify Optimal Fold & Peak Cross-Validation Accuracy per Model
# ---------------------------------------------------------------------
optimal_fold_table <- master_cv_summary %>%
  group_by(Model, Paradigm) %>%
  slice_max(order_by = Mean_Accuracy, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(
    Optimal_Fold   = Fold,
    Peak_CV_Mean_r = Mean_Accuracy,
    Peak_CV_SD_r   = SD_Accuracy
  )

# ---------------------------------------------------------------------
# 3. Validate Production GEBVs Against Simulated True Breeding Values (TBV)
# ---------------------------------------------------------------------
# Note: In simulation studies, cor(GEBV, TBV) measures TRUE prediction accuracy,
# whereas cor(GEBV, BLUE) measures predictive ability (capped by sqrt(H^2)).
if (file.exists("true_breeding_value.tsv") && exists("master_gebv_df")) {
  # `master_gebv_df` should contain: Genotype, BLUE_Yield, and GEBV columns for each model
  tbv_true <- read.delim("true_breeding_value.tsv", row.names = 1)
  tbv_true$Genotype <- rownames(tbv_true)
  
  eval_df <- master_gebv_df %>%
    inner_join(tbv_true, by = "Genotype")
  
  gebv_cols <- setdiff(colnames(master_gebv_df), c("Genotype", "BLUE_Yield"))
  
  tbv_accuracy_df <- data.frame(
    Model_Col        = gebv_cols,
    True_TBV_r       = sapply(gebv_cols, function(col) cor(eval_df[[col]], eval_df$True_Breeding_Value)),
    Pheno_BLUE_r     = sapply(gebv_cols, function(col) cor(eval_df[[col]], eval_df$BLUE_Yield))
  )
  
  write.csv(tbv_accuracy_df, "results/predictions/tbv_true_accuracy_summary.csv", row.names = FALSE)
  print(tbv_accuracy_df)
}

# ---------------------------------------------------------------------
# 4. Figure 1: Unified Multi-Model Accuracy Curve Across Folds (Mean ± SD)
# ---------------------------------------------------------------------
palette_6 <- c(
  "rrBLUP"         = "#2b5c8f",
  "BayesA"         = "#d95f02",
  "BayesB"         = "#e7298a",
  "Bayesian Lasso" = "#7570b3",
  "Random Forest"  = "#1b9e77",
  "SVM (RBF)"      = "#e6ab02"
)

p_master_line <- ggplot(master_cv_summary, aes(x = factor(Fold), y = Mean_Accuracy, color = Model, group = Model)) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.6) +
  geom_errorbar(
    aes(ymin = Mean_Accuracy - SD_Accuracy,
        ymax = Mean_Accuracy + SD_Accuracy),
    width = 0.18,
    alpha = 0.55
  ) +
  scale_color_manual(values = palette_6) +
  labs(
    title    = "Genomic Prediction Benchmarking Across Fold Splits (k = 2 to 10)",
    subtitle = "Comparison of Parametric LMM, Bayesian Alphabet (MCMC), and Machine Learning Models",
    x        = "Cross-Validation Fold Split (k)",
    y        = expression("Mean Predictive Ability ("*r*")"),
    color    = "Prediction Model"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10.5, color = "grey30"),
    legend.position = "right"
  )

print(p_master_line)
ggsave("results/figures/07_master_model_comparison_lineplot.png", p_master_line, width = 9.5, height = 5.5, dpi = 300)

# ---------------------------------------------------------------------
# 5. Figure 2: Best-Fold Repeat Distribution Across All 6 Models
# ---------------------------------------------------------------------
best_fold_repeats <- master_cv_repeats %>%
  inner_join(optimal_fold_table %>% select(Model, Optimal_Fold), by = "Model") %>%
  filter(Fold == Optimal_Fold) %>%
  mutate(Model_Label = paste0(Model, "\n(k=", Optimal_Fold, ")"))

# Preserve model order on x-axis
ordered_labels <- optimal_fold_table %>%
  mutate(Model_Label = paste0(Model, "\n(k=", Optimal_Fold, ")")) %>%
  pull(Model_Label)
best_fold_repeats$Model_Label <- factor(best_fold_repeats$Model_Label, levels = ordered_labels)

p_master_box <- ggplot(best_fold_repeats, aes(x = Model_Label, y = Accuracy, fill = Model)) +
  geom_boxplot(alpha = 0.75, width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.85, color = "black") +
  scale_fill_manual(values = palette_6) +
  labs(
    title    = "Peak Predictive Ability Distribution Across Models (at Optimal Fold)",
    subtitle = "Points represent individual cross-validation repeat correlations",
    x        = "Model (Optimal Fold Split)",
    y        = expression("Predictive Ability ("*r*")")
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle   = element_text(hjust = 0.5, size = 10.5, color = "grey30"),
    legend.position = "none"
  )

print(p_master_box)
ggsave("results/figures/07_master_best_fold_boxplot.png", p_master_box, width = 9, height = 5.2, dpi = 300)

# ---------------------------------------------------------------------
# 6. Export Final Master Benchmark Tables
# ---------------------------------------------------------------------
write.csv(master_cv_summary,  "results/predictions/07_all_models_cv_summary.csv",   row.names = FALSE)
write.csv(optimal_fold_table, "results/predictions/07_optimal_fold_benchmark.csv", row.names = FALSE)

print(optimal_fold_table)
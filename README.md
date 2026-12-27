# End-to-End Plant Breeding Simulation, Genomic Selection & Machine Learning Pipeline

[![R Version](https://img.shields.io/badge/R-%3E%3D%204.2.0-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)
[![Domain](https://img.shields.io/badge/Domain-Quantitative%20Genetics%20%26%20Plant%20Breeding-brightgreen.svg)]()

A modular, reproducible analytical pipeline in **R** designed for modern plant breeding and crop improvement programs. This repository covers the full genomic prediction lifecycle—from synthetic multi-environment breeding population simulation and marker quality control to mixed-model phenotypic adjustment (BLUEs/BLUPs), multi-paradigm genomic prediction (`rrBLUP`, Bayesian alphabets, and Machine Learning), and Genomic Estimated Breeding Value (GEBV) estimation.

---

## Key Capabilities & Workflow Overview

1. **Breeding Population Simulation:** Generation of realistic multi-environment phenotypic trials (METs) and high-density SNP marker matrices featuring subpopulation drift, mixed QTL architectures, $G \times E$ interaction, and controlled plot-level heritability ($H^2 = 0.40$).
2. **Genotypic Quality Control & Imputation:** Filtering markers by Minor Allele Frequency (MAF), call rate, and heterozygosity, followed by missing genotype imputation (`5%` simulated missingness) and sample ID alignment.
3. **Phenotypic Mixed-Model Analysis:** Multi-environment trial spatial/block adjustment across `18` location-year environments to extract Best Linear Unbiased Estimates (BLUEs) and Best Linear Unbiased Predictions (BLUPs).
4. **Cross-Validation & Fold Optimization:** Repeated $k$-fold cross-validation ($k = 2 \dots 10$) using Pearson's correlation ($r$) between observed phenotypes and predicted GEBVs to evaluate predictive ability and training set sensitivity.
5. **Multi-Model Genomic Prediction:**
   * **Linear Mixed Models:** Ridge Regression BLUP (`rrBLUP` / GBLUP) via REML.
   * **Bayesian Alphabet (MCMC):** `BayesA`, `BayesB`, `Bayesian Lasso (BL)`, and `Bayesian Ridge Regression (BRR)` via `BGLR` to capture varying genetic architectures (infinitesimal vs. oligogenic traits).
   * **Machine Learning:** Non-linear ensemble and kernel methods (`Random Forest` and `Support Vector Machines`) to capture epistasis and non-additive marker interactions.
6. **Production GEBV Estimation:** Full-population model fitting to rank selection candidates and predict breeding values for unphenotyped lines.

---

## Simulated Dataset Specifications (`01_simulate_breeding_data.R`)

To benchmark genomic prediction models under realistic plant breeding conditions (`seed = 123`), a synthetic multi-environment dataset (`CROP-A`) was generated with the following exact parameters:

| Parameter | Specification | Biological & Experimental Details |
| :--- | :--- | :--- |
| **Population Type** | **Homozygous Selfed Diploid Lines** (`0` / `2` allele coding) | Models fully inbred lines (e.g., RILs / Doubled Haploids) with zero residual heterozygosity. |
| **Sample Size ($N$)** | **500 Genotypes** (`G_001` – `G_500`) | Divided into **3 structured subpopulations** (`Pop_1`: 200, `Pop_2`: 150, `Pop_3`: 150) with drifted allele frequencies ($\text{SD} = 0.08$). |
| **Marker Density ($p$)** | **5,000 SNPs** (`SNP_0001` – `SNP_5000`) | Base Minor Allele Frequency $\text{MAF} \in [0.05, 0.50]$, with **5% random missingness** (`NA`) injected for QC/imputation benchmarking. |
| **Genetic Architecture** | **15 Causal QTLs** (5 Major + 10 Minor) | 5 major QTLs ($\text{SD} = 1.0$) + 10 minor QTLs ($\text{SD} = 0.2$), standardized to genetic variance $V_G = 1.0$. |
| **Multi-Environment Setup** | **6 Locations × 3 Years (18 Environments)** | `Loc_1`–`Loc_6` across `Yr_2024`–`Yr_2026` with environmental main-effect shifts ($\text{SD} = 1.5$). |
| **Experimental Design** | **2 Replications per Environment** | Generates **18,000 total plot observations** (`500 genotypes × 18 environments × 2 reps`). |
| **Target Trait & Variance** | **Grain Yield** ($\mu = 5.5\text{ t/ha}$) | Variance components set to $V_G = 1.0$, $V_{G \times E} = 0.25$, and residual $V_e = 1.25$ (**plot-level $H^2 = 0.40$**). |
| **Generated Outputs** | **4 Standardized TSV Files** | `phenotypic_field_data.tsv`, `genotype_data.tsv`, `true_breeding_value.tsv`, and `qtl_metadata.tsv`. |

---

## Repository Structure

```text
simulation-plant-breeding-gs-machine-learning/
├── data/
│   ├── raw/                       # Simulated raw TSV files (phenotypes, genotypes, TBVs, QTL metadata)
│   └── processed/                 # QC-filtered, imputed marker matrices and aligned BLUE/BLUP tables
├── scripts/
│   ├── 01_simulate_breeding_data.R    # Simulates 500 structured lines, 5,000 SNPs, 15 QTLs & 18-env trials
│   ├── 02_genotype_qc_imputation.R    # MAF filtering, 5% missingness imputation, and genotype ID alignment
│   ├── 03_phenotypic_blues_blups.R    # Linear mixed models (lme4) for multi-environment BLUEs & BLUPs
│   ├── 04_model_rrblup_gbup.R         # REML-based rrBLUP CV fold optimization & final GEBV prediction
│   ├── 05_model_bayesian_A_B_BL.R   # MCMC cross-validation & production fits (BayesA, BayesB, BL)
│   ├── 06_model_machine_learning.R    # Random Forest & SVM hyperparameter tuning and prediction
    └── 07_model_comparison_benchmark.R # # Unifies all 6 models' CV curves, peak folds, and TBV accuracy
├── functions/
│   ├── cv_utils.R                 # Custom repeated k-fold CV wrappers for rrBLUP, BGLR, and ML
│   └── plotting_themes.R          # Publication-ready ggplot2 functions (fold optimization & model comparison)
├── results/
│   ├── figures/                   # High-resolution fold optimization boxplots, error-bar curves, and trace plots
│   └── predictions/               # Ranked GEBV tables (.csv) and model accuracy benchmark summaries
├── README.md                      # Project documentation and usage guide
└── LICENSE                        # MIT License
```

---

## Methodology & Statistical Framework

### 1. Phenotypic Adjustment (`03_phenotypic_blues_blups.R`)
Raw multi-environment observations (`18,000` plots across `6 Locations × 3 Years`) are adjusted for experimental design factors using linear mixed models:

$$y_{ijk} = \mu + G_i + E_j + (GE)_{ij} + R_{k(j)} + \varepsilon_{ijk}$$

* **BLUEs** treat genotype ($G_i$) as a **fixed effect** to prevent double-shrinkage prior to genomic prediction.
* **BLUPs** treat genotype ($G_i$) as a **random effect** to estimate variance components and verify broad-sense heritability ($H^2$).

### 2. Genomic Prediction Models (`04` – `06`)
| Model Class | Algorithm | Prior / Learning Assumption | Best Suited Genetic Architecture |
| :--- | :--- | :--- | :--- |
| **Parametric LMM** | `rrBLUP` / GBLUP | Equal variance ($\sigma_u^2$) across all SNPs; uniform shrinkage | Highly polygenic / infinitesimal traits |
| **Bayesian MCMC** | `BayesA` | Marker-specific variances ($\sigma_{u_j}^2$) via scaled inverse-$\chi^2$ prior | Mix of major QTLs and minor background polygenes *(matches simulated 5 major + 10 minor QTLs)* |
| **Bayesian MCMC** | `BayesB` | Spike-and-slab prior; fraction $\pi$ of SNPs have zero effect | Oligogenic traits controlled by a few major genes |
| **Bayesian MCMC** | `Bayesian Lasso` | Double-exponential (Laplace) prior; strong shrinkage on noise SNPs | Sparse marker panels with moderate QTL counts |
| **Machine Learning** | `Random Forest` | Bootstrap aggregation of decision trees | Non-additive / epistatic gene-by-gene interactions |
| **Machine Learning** | `SVM (RBF Kernel)` | Kernel-induced high-dimensional hyperplane regression | Complex non-linear genotype-to-phenotype mappings |

---

## Getting Started

### Prerequisites
Ensure you have **R ($\ge 4.2.0$)** installed along with the following core packages:

```R
install.packages(c(
  "rrBLUP",      # Ridge Regression BLUP and kinship matrices
  "BGLR",        # Bayesian Generalized Linear Regression (MCMC)
  "lme4",        # Mixed-effects models for BLUEs/BLUPs
  "ranger",      # Fast Random Forest implementation
  "e1071",       # Support Vector Machines (SVM)
  "dplyr",       # Data manipulation and ID alignment
  "ggplot2"      # Publication-grade visualizations
))
```

### Execution Workflow
Run the pipeline sequentially from the root directory:

```bash
Rscript scripts/01_simulate_breeding_data.R
Rscript scripts/02_genotype_qc_imputation.R
Rscript scripts/03_phenotypic_blues_blups.R
Rscript scripts/04_model_rrblup_gbup.R
Rscript scripts/05_model_bayesian_A_B_BL.R
Rscript scripts/06_model_machine_learning.R
```

---

## Example Visual Outputs

The full set of diagnostic and fold-optimization plots is saved in `results/figures/`. The headline cross-model benchmark is shown below, with links to the individual model plots.

![Master model comparison across fold splits](results/figures/07_master_model_comparison_lineplot.png) (coming soon)


### Individual Model & Benchmark Figures (`results/figures/`)
- **Master Benchmark:** [Best-Fold Boxplot](results/figures/07_master_best_fold_boxplot.png) (coming soon)
- **rrBLUP:** [Line Plot](results/figures/rrblup_fold_optimization_lineplot.png) | [Boxplot](results/figures/rrblup_fold_optimization_boxplot.png)
- **Bayesian Models:**
  - **BayesA:** [Line Plot](results/figures/BayesA_fold_optimization_lineplot.png) | [Boxplot](results/figures/BayesA_fold_optimization_boxplot.png)
  - **BayesB:** [Line Plot](results/figures/BayesB_fold_optimization_lineplot.png) | [Boxplot](results/figures/BayesB_fold_optimization_boxplot.png)
  - **Bayesian Lasso (BL):** [Line Plot](results/figures/BayesBL_fold_optimization_lineplot.png) | [Boxplot](results/figures/BayesBL_fold_optimization_boxplot.png)
- **Machine Learning:**
  - **Random Forest (RF):** [Line Plot](results/figures/rf_fold_optimization_lineplot.png) | [Boxplot](results/figures/rf_fold_optimization_boxplot.png) (coming soon)
  - **SVM (RBF):** [Line Plot](results/figures/svm_rbf_fold_optimization_lineplot.png) | [Boxplot](results/figures/svm_rbf_fold_optimization_boxplot.png) (coming soon)

---

## Author & Contact

* **GitHub:** [github.com/FaridPBBGE](https://github.com/FaridPBBGE)
* **LinkedIn:** [linkedin.com/in/asm-faridul-islam](www.linkedin.com/in/asm-faridul-islam)
* **Research Focus:** Plant Breeding & Quantitative Genetics (GWAS, QTL, Genomic Prediction) | Genomics | Bioinformatics | Machine Learning | Population Genetics | Molecular Biology | Crop Improvement | Crop Nutrition & Abiotic Stress.

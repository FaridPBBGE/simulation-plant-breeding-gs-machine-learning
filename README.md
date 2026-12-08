# End-to-End Genomic Selection & Breeding Analytics Pipeline

[![R Version](https://img.shields.io/badge/R-%3E%3D%204.2.0-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)
[![Domain](https://img.shields.io/badge/Domain-Quantitative%20Genetics%20%26%20Plant%20Breeding-brightgreen.svg)]()

A modular, reproducible analytical pipeline in **R** designed for modern plant and animal breeding programs. This repository covers the full genomic prediction lifecycle—from synthetic breeding population simulation and marker quality control to mixed-model phenotypic adjustment (BLUEs/BLUPs), multi-paradigm genomic prediction (`rrBLUP`, Bayesian alphabets, and Machine Learning), and Genomic Estimated Breeding Value (GEBV) estimation.

---

## Key Capabilities & Workflow Overview

1. **Breeding Population Simulation:** Generation of realistic multi-environment phenotypic trials and high-density SNP marker matrices with controlled heritability ($h^2$) and population structure.
2. **Genotypic Quality Control & Imputation:** Filtering markers by Minor Allele Frequency (MAF), call rate, and heterozygosity, followed by missing genotype imputation and sample alignment.
3. **Phenotypic Mixed-Model Analysis:** Multi-environment trial (MET) spatial/block adjustment to extract Best Linear Unbiased Estimates (BLUEs) and Best Linear Unbiased Predictions (BLUPs) alongside broad-sense heritability ($H^2$).
4. **Cross-Validation & Fold Optimization:** Repeated $k$-fold cross-validation ($k = 2 \dots 10$) using Pearson's correlation ($r$) between observed phenotypes and predicted GEBVs to evaluate predictive ability and training population sensitivity.
5. **Multi-Model Genomic Prediction:**
   * **Linear Mixed Models:** Ridge Regression BLUP (`rrBLUP` / GBLUP) via REML.
   * **Bayesian Alphabet (MCMC):** `BayesA`, `BayesB`, `Bayesian Lasso (BL)`, and `Bayesian Ridge Regression (BRR)` via `BGLR` to capture varying genetic architectures (infinitesimal vs. oligogenic traits).
   * **Machine Learning:** Non-linear ensemble and kernel methods (`Random Forest` and `Support Vector Machines`) to capture epistasis and non-additive marker interactions.
6. **Production GEBV Estimation:** Full-population model fitting to rank selection candidates and predict breeding values for unphenotyped lines.

---

## Repository Structure

```text
genomic-selection-pipeline/
├── data/
│   ├── raw/                       # Simulated raw genotype (.vcf / .csv) and multi-env phenotype files
│   └── processed/                 # QC-filtered, imputed marker matrices and aligned BLUE/BLUP tables
├── scripts/
│   ├── 01_simulate_breeding_data.R    # Simulates SNP genotypes, QTL effects, and multi-env phenotypes
│   ├── 02_genotype_qc_imputation.R    # MAF filtering, missingness QC, imputation, and ID alignment
│   ├── 03_phenotypic_blues_blups.R    # Linear mixed models (lme4/ASReml) for BLUEs, BLUPs, and H²
│   ├── 04_model_rrblup_gbup.R         # REML-based rrBLUP CV fold optimization & final GEBV prediction
│   ├── 05_model_bayesian_alphabet.R   # MCMC cross-validation & production fits (BayesA, BayesB, BL)
│   └── 06_model_machine_learning.R    # Random Forest & SVM hyperparameter tuning and prediction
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
Raw multi-environment observations are adjusted for experimental design factors (replications, blocks, environments) using linear mixed models:

$$y_{ijk} = \mu + G_i + E_j + (GE)_{ij} + B_{k(j)} + \varepsilon_{ijk}$$

* **BLUEs** treat genotype ($G_i$) as a **fixed effect** to prevent double-shrinkage prior to genomic prediction.
* **BLUPs** treat genotype ($G_i$) as a **random effect** to estimate variance components and broad-sense heritability ($H^2$).

### 2. Genomic Prediction Models (`04` – `06`)
| Model Class | Algorithm | Prior / Learning Assumption | Best Suited Genetic Architecture |
| :--- | :--- | :--- | :--- |
| **Parametric LMM** | `rrBLUP` / GBLUP | Equal variance ($\sigma_u^2$) across all SNPs; uniform shrinkage | Highly polygenic / infinitesimal traits (e.g., yield) |
| **Bayesian MCMC** | `BayesA` | Marker-specific variances ($\sigma_{u_j}^2$) via scaled inverse-$\chi^2$ prior | Mix of major QTLs and minor background polygenes |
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
Rscript scripts/05_model_bayesian_alphabet.R
Rscript scripts/06_model_machine_learning.R
```

---

## Example Visual Outputs

* **Fold Optimization Diagnostics:** Boxplots with jittered repeat distributions and mean $\pm$ SD error-bar curves across $k = 2 \dots 10$ folds to evaluate training set size sensitivity.
* **MCMC Convergence Diagnostics:** Trace plots of residual variance (`varE`) and intercept (`mu`) to verify burn-in stabilization.
* **Cross-Model Benchmarking:** Side-by-side accuracy ($r$) comparisons across linear, Bayesian, and non-linear ML frameworks.

---

## Author & Contact

* **GitHub:** [github.com/your-username](https://github.com/your-username)
* **LinkedIn:** [linkedin.com/in/your-profile](https://linkedin.com/in/your-profile)
* **Research Focus:** Quantitative Genetics, Genomic Selection, Statistical Genomics, and Computational Plant Breeding.

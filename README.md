# Bayesian Multilevel and Distributional Modeling of Short-Term Rental Pricing Dynamics in Milan

An end-to-end **Bayesian Data Analysis** project (Course `CS-E5710`) studying nightly short-term rental pricing across Milan's 88 official neighborhoods (*Nuclei di Identità Locale*, NILs) using Inside Airbnb data.

The project implements a complete iterative Bayesian workflow using **`brms`** and **`cmdstanr`** (Stan): prior predictive checks, HMC/NUTS convergence diagnostics, posterior predictive checks, power-scaling and alternative-prior sensitivity analyses, PSIS-LOO cross-validation, and out-of-sample holdout evaluation.

## Research Questions

1. **Listing & Host Associations (RQ1):** Conditional on location, how strongly are structural capacity (guests, bedrooms, bathrooms), room type, elevator access, and host characteristics associated with advertised nightly prices?
2. **Spatial Hierarchy & Partial Pooling (RQ2):** How much neighborhood-level price variation across Milan's NILs persists beyond radial distance from Piazza del Duomo, does guest-capacity elasticity vary by neighborhood, and how does hierarchical partial pooling regularize sparse districts?
3. **Distributional Adequacy & Calibration (RQ3):** Does expanding a hierarchical Gaussian regression to a heavy-tailed Student-$t$ model with covariate-dependent residual scale improve out-of-sample predictive density and interval calibration?

## Modeling Progression

| Model | Family | Structure | Purpose |
| :--- | :--- | :--- | :--- |
| **M1** | Gaussian | Complete pooling (linear predictors only) | Baseline reference model |
| **M2** | Gaussian | Hierarchical varying intercepts & varying guest-capacity slopes across NILs | Captures spatial heterogeneity & partial pooling |
| **M3** | Student-$t$ (distributional) | Hierarchical varying intercepts & slopes + covariate-dependent residual scale ($\log \sigma$) | Addresses heavy upper tails and heteroskedasticity across segments |

## Visual Highlights

### Spatial Price Geography & Distributions Across Milan
![Spatial Geography of Nightly Prices Across Milan](figures/fig1_milan_eda.png)

### Substantive Neighborhood Effects & Partial Pooling (Model M3)
![Substantive Milan Neighborhood Effects](figures/fig8_substantive_milan.png)

## Repository Structure

```text
.
├── report.pdf                          # Compiled final technical report
├── report.qmd                          # Quarto source for the report
├── references.bib                      # Bibliography
├── slides/
│   └── BDA_Milan_Presentation.pptx     # Final presentation deck
├── data/
│   └── listings.csv.gz                 # Inside Airbnb Milan snapshot (September 2026)
├── R/
│   ├── run_bayesian_workflow.R         # Full data preprocessing, MCMC fitting, diagnostics & LOO
│   ├── generate_figures.R              # Generates Figures 1–8 (PDF & PNG)
│   └── make_fig0.R                     # Generates Figure 0 (NIL sample-size imbalance)
└── figures/                            # Publication-ready figures (PDF & PNG)
```

> **Note:** Saved Stan/brms model objects (`fits/*.rds`) are excluded via `.gitignore` because they exceed GitHub's 100 MB file limit. Running the pipeline scripts below regenerates them locally.

## Reproducing the Analysis

### Prerequisites
- **R** (>= 4.3) with **CmdStan** installed via [`cmdstanr`](https://mc-stan.org/cmdstanr/)
- **R packages:** `readr`, `dplyr`, `tidyr`, `stringr`, `brms`, `cmdstanr`, `loo`, `posterior`, `priorsense`, `ggplot2`, `patchwork`, `bayesplot`, `scales`, `knitr`, `kableExtra`
- **Quarto** (for rendering `report.qmd`)

### Run from the Repository Root

```bash
# 1. Preprocess data, fit models M1–M3 (+ prior & sensitivity refits), run diagnostics and LOO
Rscript R/run_bayesian_workflow.R

# 2. Generate all figures into figures/
Rscript R/make_fig0.R
Rscript R/generate_figures.R

# 3. Render the Quarto report (PDF or HTML)
quarto render report.qmd --to pdf
```

## Data Source

Data are sourced from [Inside Airbnb](https://insideairbnb.com/) (Milan detailed listings snapshot).

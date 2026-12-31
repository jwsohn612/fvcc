# fvcc: Functional Clustering for Binary Longitudinal Data

R package for **"Functional Clustering Methods for Binary Longitudinal Data with Temporal Heterogeneity"**
Jinwon Sohn, Seonghyun Jeong, Young Min Cho, Taeyoung Park. *Computational Statistics & Data Analysis*, 185, 107766, 2023.

[Paper](https://doi.org/10.1016/j.csda.2023.107766) · [arXiv](https://arxiv.org/abs/2210.10273)

## What problem does this solve?

You have **binary outcomes measured repeatedly over time** (e.g., employed / not employed across age) and want to **find groups of subjects whose covariate effects change over time in different ways**.

- A **generalized varying-coefficient model** for binary longitudinal data that **clusters the time-varying coefficient functions**
- Separates **population-level fixed effects**, **cluster-level varying effects**, and **subject-level random effects**
- **The number of clusters does not need to be fixed in advance**
- Applied to the German Socio-Economic Panel, revealing three clusters with distinct age-varying relationships between socioeconomic predictors and working status

## Installation

```r
# install.packages("devtools")
devtools::install_github("jwsohn612/fvcc")
```

**System requirements** (the package compiles code from source)

- **Windows:** [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
- **macOS:** [clang and gfortran](https://cran.r-project.org/bin/macosx/tools/)

## Reproducing the paper

All scripts are in the `scripts/` folder.

### Simulation study

| Figure | Steps |
|---|---|
| Figure 2 | Run `simulation_study.R` |
| Figures 3 & 4 | 1. Run `make_replicates.R` under different settings (e.g., ν = 0.1, 1, 10, or different numbers of subjects across the three groups)<br>2. Run `calculate_evaluation_metrics.R` |
| Figure 5 | 1. Run `make_replicates.R`<br>2. Run `make_overlapping_varying_coefs.R` |

### Real data analysis

| Figure | Steps |
|---|---|
| Figures 6, 7 & 8 | Run `run_multiple_chains_real.R` |

## Citation

```bibtex
@article{sohn2023functional,
  title   = {Functional Clustering Methods for Binary Longitudinal Data with Temporal Heterogeneity},
  author  = {Sohn, Jinwon and Jeong, Seonghyun and Cho, Young Min and Park, Taeyoung},
  journal = {Computational Statistics \& Data Analysis},
  volume  = {185},
  pages   = {107766},
  year    = {2023},
  doi     = {10.1016/j.csda.2023.107766}
}
```

## Contact

Jinwon Sohn · [jinwonsohn.com](https://jinwonsohn.com) · Questions and issues are welcome via GitHub Issues.

# Observational Causal Modeling — R Implementations

Reproducible R workflows for observational causal inference, adapted from
*Causal Inference in R* (Barrett, D’Agostino McGowan, & Gerke, `r-causal.org`).

## Scope
- DAG specification and adjustment set selection (`ggdag`)
- Propensity score estimation, diagnostics, and weighting (`propensity`, `halfmoon`)
- Outcome modeling, G-computation, and doubly robust estimation
- Sensitivity analysis for unmeasured confounding (`tipr`)

## Structure
- `R/01_dag_and_balance.R` — DAG checks and covariate balance diagnostics
- `R/02_ipw_and_sensitivity.R` — IPW estimation and E-value / sensitivity checks

## Quick Start
Install dependencies (including `r-causal` packages used in *Causal Inference in R*):
```r
install.packages(c("dplyr", "ggplot2", "rsample", "ggdag", "tipr"))

## Run the scripts from root directory: 
```
Rscript r_scripts/01_dag_and_balance.R
Rscript r_scripts/02_ipw_and_sensitivity.R
```

# Observational Causal Modeling — R Implementations

Reproducible R workflows for observational causal inference, adapted from
*Causal Inference in R* (Barrett, D’Agostino McGowan, & Gerke, `r-causal.org`)
and foundational causal textbooks.

## Scope
- DAG specification and adjustment set selection (`ggdag`)
- Propensity score estimation, diagnostics, and weighting (`propensity`, `halfmoon`)
- Outcome modeling, G-computation, and doubly robust estimation
- Sensitivity analysis for unmeasured confounding (`tipr`)

## Structure
- `R/01_dag_and_balance.R` — DAG checks and covariate balance diagnostics
- `R/02_ipw_and_sensitivity.R` — IPW estimation and E-value / sensitivity checks
- `notebooks/` — Rendered reports or exploratory walkthroughs

## Disclaimer
Exercises and reference implementations for methodological benchmarking;
not intended for clinical or regulatory decision-making.

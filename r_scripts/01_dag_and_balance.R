# ==============================================================================
# 01_dag_and_balance.R
# Causal Design Phase: DAG Specification, Trap Checks & Artifact Export
# Adapted for r-causal workflows (Chapters 4-6 style)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggdag)
  library(dagitty)
  library(ggplot2)
})

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Primary Confounding DAG (X -> Y with confounder Z)
# ------------------------------------------------------------------------------
dag_conf <- dagify(
  Y ~ X + Z,
  X ~ Z,
  exposure = "X",
  outcome = "Y",
  labels = c(
    X = "Exposure (X)",
    Y = "Outcome (Y)",
    Z = "Confounder (Z)"
  )
)

cat("=== Primary DAG: Adjustment Sets & Paths ===\n")
print(adjustmentSets(dag_conf, type = "minimal"))
print(paths(dag_conf))

cat("\nLatent variables in primary DAG:\n")
print(latentVariables(dag_conf))

# Testable conditional independence implications (d-separation)
dag_obj <- as.dagitty(dag_conf)
cat("\nImplied conditional independencies (testable against data):\n")
print(impliedConditionalIndependencies(dag_obj))

# Explicit d-separation check (example: X and Y are NOT d-separated marginally,
# and check whether conditioning on Z blocks the backdoor path)
cat("\nIs X d-separated from Y given Z? ",
    dagitty::dseparated(dag_obj, X = "X", Y = "Y", Z = "Z"), "\n\n")

# ------------------------------------------------------------------------------
# 2. Trap Checks: Collider Bias & Mediator Conditioning
# ------------------------------------------------------------------------------
# 2a. Collider trap: C is caused by both X and Y.
# Conditioning on C opens a spurious (collider) path between X and Y.
dag_collider <- dagify(
  Y ~ X,
  C ~ X + Y,
  exposure = "X",
  outcome = "Y"
)

cat("=== Trap Check A: Collider (C) ===\n")
print(adjustmentSets(dag_collider, type = "minimal"))
cat("d-separated(X, Y | C)? ",
    dagitty::dseparated(as.dagitty(dag_collider), X = "X", Y = "Y", Z = "C"), "\n\n")

# 2b. Mediator trap: M lies on the causal path X -> M -> Y.
# Adjusting for M blocks part of the total causal effect you want to estimate.
dag_mediator <- dagify(
  M ~ X,
  Y ~ M + Z,
  X ~ Z,
  exposure = "X",
  outcome = "Y"
)

cat("=== Trap Check B: Mediator (M) ===\n")
print(adjustmentSets(dag_mediator, effect = "total", type = "minimal"))
print(adjustmentSets(dag_mediator, effect = "direct", type = "minimal"))
cat("\n")

# ------------------------------------------------------------------------------
# 3. Export DAG Artifact for Repo Inspection
# ------------------------------------------------------------------------------
p_dag <- ggdag_status(dag_conf, use_labels = "label", text = FALSE) +
  theme_dag() +
  labs(
    title = "Observational Causal DAG (Design Phase)",
    subtitle = "Minimal adjustment set for total effect of X on Y: {Z}"
  )

ggsave(
  filename = file.path("outputs", "dag.png"),
  plot = p_dag,
  width = 8,
  height = 5,
  dpi = 300
)

cat("Saved DAG artifact to outputs/dag.png\n")

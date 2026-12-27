library(ggdag)
library(ggplot2)

# Example DAG: exposure (X), outcome (Y), confounder (Z)
dag <- dagify(
  Y ~ X + Z,
  X ~ Z,
  exposure = "X",
  outcome = "Y"
)

adjustmentSets(dag)
ggdag_status(dag) + theme_dag()

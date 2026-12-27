library(dplyr)
library(rsample)
library(tipr)

set.seed(42)
n <- 2000
z <- rnorm(n)
x <- rbinom(n, 1, plogis(-0.4 + 0.8 * z))
y <- rbinom(n, 1, plogis(-1.5 + 0.7 * x + 0.9 * z))
df <- tibble(x = x, y = y, z = z)

ps_model <- glm(x ~ z, data = df, family = binomial())
df <- df |>
  mutate(
    ps = predict(ps_model, type = "response"),
    ipw = if_else(x == 1, 1 / ps, 1 / (1 - ps))
  )

ate_diff <- with(df, weighted.mean(y[x == 1], ipw[x == 1]) - weighted.mean(y[x == 0], ipw[x == 0]))
print(ate_diff)

# Sensitivity check for unmeasured confounding (RR scale)
tipr::tip_rr(rr = 1.8)

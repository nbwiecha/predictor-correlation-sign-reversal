# Two-predictor simulations: Table 1, the percentages in Table 2, and the results
# plotted in Figure 1. Non-null effects are +/- b (b = 0.5). Scenario objects are
# named with b in place of its value (e.g., s.b.nb = (b, -b)).

n <- 100
B <- 10^4
set.seed(1234)
b <- 0.5  # size of the non-null effects

simulate_scenario <- function(beta1, beta2, rho) {
  beta.univar <- matrix(NA, nrow = B, ncol = 2)
  beta.multivar <- matrix(NA, nrow = B, ncol = 2)
  confint.b1.multivar <- matrix(NA, nrow = B, ncol = 2)
  for (b in 1:B) {
    x1 <- rnorm(n)
    x2 <- rho * x1 + sqrt(1 - rho^2) * rnorm(n)
    y <- x1 * beta1 + x2 * beta2 + rnorm(n, sd = .5)

    # one-predictor models
    beta.univar[b, 1] <- coefficients(lm(y ~ x1))[-1]
    beta.univar[b, 2] <- coefficients(lm(y ~ x2))[-1]

    # multivariable model (1)
    lm.multi <- lm(y ~ x1 + x2)
    beta.multivar[b, ] <- coefficients(lm.multi)[-1]
    confint.b1.multivar[b, ] <- confint(lm.multi)[2, ]
  }
  list(beta1 = beta1, beta2 = beta2, rho = rho,
       beta.univar = beta.univar, beta.multivar = beta.multivar,
       confint.b1 = confint.b1.multivar)
}

# One row of Table 1
create_row <- function(s) {
  out <- c(s$beta1, s$beta2, s$rho,
           apply(s$beta.multivar, MARGIN = 2, FUN = var),
           cor(s$beta.multivar)[1, 2],
           mean(data.table::between(s$beta1, s$confint.b1[, 1], s$confint.b1[, 2])),
           mean(sign(s$beta.univar[, 1]) != sign(s$beta.multivar[, 1])),
           if (s$beta1 == 0) mean(0 < s$confint.b1[, 1] | 0 > s$confint.b1[, 2]) else NA)
  names(out) <- c("beta1", "beta2", "rho", "var.b1", "var.b2", "cor.b12",
                  "cvg.b1", "sign.change", "t1.rate")
  out
}

# Scenarios. Their order fixes the random numbers each one gets, so keep it to
# reproduce Table 1 exactly.
s.0.0.r8 <- simulate_scenario(0, 0, .8)
s.0.0.r0 <- simulate_scenario(0, 0, 0)
s.b.nb.r8 <- simulate_scenario(b, -b, .8)
s.b.nb.r0 <- simulate_scenario(b, -b, 0)
s.b.b.r8 <- simulate_scenario(b, b, .8)
s.b.b.r0 <- simulate_scenario(b, b, 0)
s.01.0.r8 <- simulate_scenario(.1, 0, .8)
s.01.0.r0 <- simulate_scenario(.1, 0, 0)

# Negative correlation between predictors
s.0.0.rn8 <- simulate_scenario(0, 0, -.8)
s.b.nb.rn8 <- simulate_scenario(b, -b, -.8)
s.b.b.rn8 <- simulate_scenario(b, b, -.8)
s.01.0.rn8 <- simulate_scenario(.1, 0, -.8)

# One non-null and one null effect
s.b.0.r8 <- simulate_scenario(b, 0, .8)
s.b.0.r0 <- simulate_scenario(b, 0, 0)
s.b.0.rn8 <- simulate_scenario(b, 0, -.8)

# Two negative effects
s.nb.nb.r8 <- simulate_scenario(-b, -b, .8)
s.nb.nb.r0 <- simulate_scenario(-b, -b, 0)
s.nb.nb.rn8 <- simulate_scenario(-b, -b, -.8)

table1 <- rbind(create_row(s.0.0.r0), create_row(s.0.0.r8), create_row(s.0.0.rn8),
                create_row(s.01.0.r0), create_row(s.01.0.r8), create_row(s.01.0.rn8),
                create_row(s.b.0.r0), create_row(s.b.0.r8), create_row(s.b.0.rn8),
                create_row(s.b.b.r0), create_row(s.b.b.r8), create_row(s.b.b.rn8),
                create_row(s.nb.nb.r0), create_row(s.nb.nb.r8), create_row(s.nb.nb.rn8),
                create_row(s.b.nb.r0), create_row(s.b.nb.r8), create_row(s.b.nb.rn8))
write.csv(round(table1, 3), file.path(out_dir, "table1.csv"), row.names = FALSE)
print(round(table1, 3))

# How the two estimates err in a single data set (checks for the summary table)
#   errors.same.dir: beta-hat_1 - beta_1 and beta-hat_2 - beta_2 have the same sign
#   mags.together:   both estimates are farther from the null than the truth, or both closer
#   same.sign:       beta-hat_1 and beta-hat_2 have the same sign
#   null.opp.if.over: (beta_2 = 0 only) beta-hat_2 has the sign opposite to beta_1
#                    exactly when |beta-hat_1| > |beta_1|
pattern_row <- function(s) {
  e <- sweep(s$beta.multivar, 2, c(s$beta1, s$beta2))
  m <- sweep(abs(s$beta.multivar), 2, abs(c(s$beta1, s$beta2)))
  c(beta1 = s$beta1, beta2 = s$beta2, rho = s$rho,
    errors.same.dir = mean(sign(e[, 1]) == sign(e[, 2])),
    mags.together = if (s$beta1 != 0 && s$beta2 != 0) mean(sign(m[, 1]) == sign(m[, 2])) else NA,
    same.sign = mean(sign(s$beta.multivar[, 1]) == sign(s$beta.multivar[, 2])),
    null.opp.if.over = if (s$beta1 != 0 && s$beta2 == 0)
      mean((m[, 1] > 0) == (sign(s$beta.multivar[, 2]) != sign(s$beta1))) else NA)
}
patterns <- rbind(pattern_row(s.0.0.r0), pattern_row(s.0.0.r8), pattern_row(s.0.0.rn8),
                  pattern_row(s.b.0.r0), pattern_row(s.b.0.r8), pattern_row(s.b.0.rn8),
                  pattern_row(s.b.b.r0), pattern_row(s.b.b.r8), pattern_row(s.b.b.rn8),
                  pattern_row(s.nb.nb.r0), pattern_row(s.nb.nb.r8), pattern_row(s.nb.nb.rn8),
                  pattern_row(s.b.nb.r0), pattern_row(s.b.nb.r8), pattern_row(s.b.nb.rn8))
write.csv(round(patterns, 3), file.path(out_dir, "error_patterns.csv"), row.names = FALSE)
print(round(patterns, 3))

# Saved for Figure 1 (05_figures.R)
keep <- c("beta1", "beta2", "rho", "beta.multivar")
saveRDS(list(s.0.0.r8 = s.0.0.r8[keep], s.b.nb.r8 = s.b.nb.r8[keep],
             s.b.b.r8 = s.b.b.r8[keep], s.01.0.r8 = s.01.0.r8[keep],
             s.0.0.r0 = s.0.0.r0[keep], s.b.nb.r0 = s.b.nb.r0[keep],
             s.b.b.r0 = s.b.b.r0[keep], s.01.0.r0 = s.01.0.r0[keep],
             s.0.0.rn8 = s.0.0.rn8[keep], s.b.nb.rn8 = s.b.nb.rn8[keep],
             s.b.b.rn8 = s.b.b.rn8[keep], s.01.0.rn8 = s.01.0.rn8[keep],
             s.b.0.r8 = s.b.0.r8[keep], s.b.0.r0 = s.b.0.r0[keep], s.b.0.rn8 = s.b.0.rn8[keep],
             s.nb.nb.r8 = s.nb.nb.r8[keep], s.nb.nb.r0 = s.nb.nb.r0[keep],
             s.nb.nb.rn8 = s.nb.nb.rn8[keep]),
        file.path(out_dir, "two_predictor_sims.rds"))

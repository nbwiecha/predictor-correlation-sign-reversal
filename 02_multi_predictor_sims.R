# More than two predictors, linear regression: results plotted in Figure 2.

library(mvtnorm)

n <- 100
B <- 10000
rho <- 0.8
set.seed(2026)

# cors: sampling correlation of (beta-hat_1, beta-hat_2) implied by (X'X)^-1
#   given X, averaged over the B data sets
# cors.lm: empirical correlation of (beta-hat_1, beta-hat_2) across the B data
#   sets (plotted in Figure 2)
cors <- rep(NA, 20)
cors.lm <- rep(NA, 20)
for (p in 2:20) {
  cors.p <- rep(NA, B)
  betas.p <- matrix(NA, nrow = B, ncol = 2)
  Sigma <- matrix(rho, ncol = p, nrow = p) + diag(1 - rho, ncol = p, nrow = p)
  for (b in 1:B) {
    X <- cbind(1, scale(rmvnorm(n = n, sigma = Sigma)))
    XtXI <- solve(t(X) %*% X)
    cors.p[b] <- XtXI[2, 3] / sqrt(XtXI[2, 2] * XtXI[3, 3])
    betas.p[b, ] <- lm.fit(X, rnorm(n))$coefficients[2:3]
  }
  cors[p] <- mean(cors.p)
  cors.lm[p] <- cor(betas.p)[1, 2]
}

# closed form for equal pairwise correlations (eAppendix)
closed_form <- -rho / (1 + (2:20 - 2) * rho)
print(round(rbind(p = 2:20, simulated = cors[2:20], empirical = cors.lm[2:20],
                  closed_form = closed_form), 3))

saveRDS(list(cors = cors, cors.lm = cors.lm), file.path(out_dir, "multi_predictor_sims.rds"))

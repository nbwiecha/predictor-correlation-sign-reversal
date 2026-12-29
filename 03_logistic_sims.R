# More than two predictors, logistic regression with all true effects 0:
# results plotted in Figure 2.

library(mvtnorm)

n <- 100
B <- 10000
rho <- 0.8
set.seed(2026)

# cors.glm: empirical correlation of (beta-hat_1, beta-hat_2) across the B data sets
cors.glm <- rep(NA, 20)
for (p in 2:20) {
  betas.p <- matrix(NA, nrow = B, ncol = 2)
  Sigma <- matrix(rho, ncol = p, nrow = p) + diag(1 - rho, ncol = p, nrow = p)
  for (b in 1:B) {
    X <- cbind(1, scale(rmvnorm(n = n, sigma = Sigma)))
    Y <- rbinom(n, size = 1, prob = 0.5)
    betas.p[b, ] <- glm(Y ~ X - 1, family = "binomial")$coefficients[2:3]
  }
  cors.glm[p] <- cor(betas.p)[1, 2]
}
print(round(cors.glm, 3))

saveRDS(list(cors.glm = cors.glm), file.path(out_dir, "logistic_sims.rds"))

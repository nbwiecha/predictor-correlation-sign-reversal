# NHANES 2001-2002 example: PCB 153 and PCB 180 and leukocyte telomere length.
# Separate and co-adjusted linear models, the correlations reported in the
# Real Data Examples section, and the results plotted in Figures 4 and 5.
# Uses the data set written by 00_nhanes_data.R.

# Weighted partial correlation of x1 and x2 given the columns of Z, using
# weights w (residuals from weighted least squares, weighted inner products)
weighted_partial_cor <- function(x1, x2, Z, w) {
  e1 <- lm.wfit(Z, x1, w)$residuals
  e2 <- lm.wfit(Z, x2, w)$residuals
  sum(w * e1 * e2) / sqrt(sum(w * e1^2) * sum(w * e2^2))
}

load(nhanes_file)  # dat
nh_covars <- c("age", "age2", "female", "high", "some_coll", "college", "nh_black", "mexam",
               "white_ct", "lymph_pct", "mon_pct", "neut_pct", "eos_pct", "bas_pct",
               "under", "over")
lm.153 <- lm(reformulate(c("ln_PCB153", nh_covars), response = "ln_ltl"), data = dat)
lm.180 <- lm(reformulate(c("ln_PCB180", nh_covars), response = "ln_ltl"), data = dat)
lm.1 <- lm(reformulate(c("ln_PCB153", "ln_PCB180", nh_covars), response = "ln_ltl"), data = dat)

slope_rows <- function(fit, terms, adjustment, labels) {
  ci <- confint(fit)[terms, , drop = FALSE]
  data.frame(Exposure = labels, Adjustment = adjustment,
             est = coef(fit)[terms], lower = ci[, 1], upper = ci[, 2])
}
ltl_slopes <- rbind(
  slope_rows(lm.153, "ln_PCB153", "Not co-adjusted", "ln(PCB 153)"),
  slope_rows(lm.180, "ln_PCB180", "Not co-adjusted", "ln(PCB 180)"),
  slope_rows(lm.1, c("ln_PCB153", "ln_PCB180"), "Co-adjusted", c("ln(PCB 153)", "ln(PCB 180)"))
)
print(ltl_slopes, digits = 3)

nh <- model.frame(lm.1)
Z_nh <- model.matrix(reformulate(nh_covars), data = nh)
pcb_terms <- c("ln_PCB153", "ln_PCB180")
nh_cors <- c(
  pearson = cor(nh$ln_PCB153, nh$ln_PCB180),
  partial = weighted_partial_cor(nh$ln_PCB153, nh$ln_PCB180, Z_nh, rep(1, nrow(nh))),
  coef_cor = cov2cor(vcov(lm.1)[pcb_terms, pcb_terms])[1, 2]
)
cat("\nNHANES example: ln(PCB 153) vs ln(PCB 180), n =", nrow(nh), "\n")
print(round(nh_cors, 3))

saveRDS(list(ltl_slopes = ltl_slopes, ltl_coef = coef(lm.1)[pcb_terms],
             ltl_vcov = vcov(lm.1)[pcb_terms, pcb_terms], ltl_df = df.residual(lm.1)),
        file.path(out_dir, "nhanes_example.rds"))

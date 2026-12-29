# Figures 1-5 of the manuscript. Figures 1, 2, 4 and 5 use the results saved by
# scripts 01-04; Figure 3 uses the odds ratios published by Lin et al. (2025).

library(ggplot2)

#################################### Figure 1 ##################################
sims <- readRDS(file.path(out_dir, "two_predictor_sims.rds"))
# Rows: true effects; columns: rho12 = -0.8, 0, 0.8; all panels on common axes.
# Panels lettered A-R across rows.
b <- sims$s.b.b.r0$beta1  # size of the non-null effects
effects <- c("0.0" = "beta[1]==0*','~beta[2]==0", "01.0" = "beta[1]==0.1*','~beta[2]==0",
             "b.0" = paste0("beta[1]==", b, "*','~beta[2]==0"),
             "b.b" = paste0("beta[1]==", b, "*','~beta[2]==", b),
             "nb.nb" = paste0("beta[1]==", -b, "*','~beta[2]==", -b),
             "b.nb" = paste0("beta[1]==", b, "*','~beta[2]==", -b))
rhos <- c(rn8 = "rho[12]==-0.8", r0 = "rho[12]==0", r8 = "rho[12]==0.8")
grid <- expand.grid(r = names(rhos), e = names(effects), stringsAsFactors = FALSE)
grid$scenario <- paste0("s.", grid$e, ".", grid$r)
grid$letter <- LETTERS[seq_len(nrow(grid))]
sims <- sims[grid$scenario]
est <- do.call(rbind, lapply(names(sims), function(k) {
  data.frame(scenario = k, b1 = sims[[k]]$beta.multivar[, 1], b2 = sims[[k]]$beta.multivar[, 2])
}))
truth <- do.call(rbind, lapply(names(sims), function(k) {
  data.frame(scenario = k, b1 = sims[[k]]$beta1, b2 = sims[[k]]$beta2)
}))
add_facets <- function(x) {
  i <- match(x$scenario, grid$scenario)
  x$effect <- factor(effects[grid$e[i]], levels = effects)
  x$rho <- factor(rhos[grid$r[i]], levels = rhos)
  x
}
est <- add_facets(est)
truth <- add_facets(truth)
tags <- add_facets(data.frame(scenario = grid$scenario, letter = grid$letter))
lims <- c(-b - 0.4, b + 0.4)

fig1 <- ggplot(est, aes(b1, b2)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(size = 0.3, alpha = 0.15) +
  geom_point(data = truth, colour = "red", size = 0.8) +
  geom_text(data = tags, aes(x = lims[1], y = lims[2], label = letter),
            hjust = -0.3, vjust = 1.3, fontface = "bold", size = 3.2) +
  facet_grid(effect ~ rho, labeller = label_parsed, switch = "y") +
  coord_fixed(xlim = lims, ylim = lims, expand = FALSE) +
  scale_x_continuous(breaks = c(-b, 0, b)) +
  scale_y_continuous(breaks = c(-b, 0, b), position = "right") +
  labs(x = expression(widehat(beta)[1]), y = expression(widehat(beta)[2])) +
  theme_bw(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8),
        strip.text.y.left = element_text(angle = 0, hjust = 1), strip.placement = "outside",
        panel.grid.minor = element_blank(), axis.text = element_text(size = 7))
ggsave(fig1, filename = "figure1.png", path = out_dir,
       device = "png", dpi = 600, width = 5.5, height = 9, units = "in")

#################################### Figure 2 ##################################
lin <- readRDS(file.path(out_dir, "multi_predictor_sims.rds"))
logit <- readRDS(file.path(out_dir, "logistic_sims.rds"))
p <- 2:20
rho <- 0.8
fig2_dat <- rbind(
  data.frame(p = p, cor = lin$cors.lm[p], series = "Linear regression"),
  data.frame(p = p, cor = logit$cors.glm[p], series = "Logistic regression"),
  data.frame(p = p, cor = -rho / (1 + (p - 2) * rho), series = "Closed form, linear regression")
)
fig2_dat$series <- factor(fig2_dat$series, levels = unique(fig2_dat$series))
fig2 <- ggplot(fig2_dat, aes(p, cor, linetype = series, shape = series)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() +
  geom_point(data = subset(fig2_dat, series != "Closed form, linear regression"), size = 1.8) +
  scale_linetype_manual(values = c("solid", "solid", "dashed")) +
  scale_shape_manual(values = c(19, 1, NA)) +
  scale_x_continuous(breaks = seq(2, 20, by = 2)) +
  labs(x = "Number of predictors (p)",
       y = expression("Correlation between " * widehat(beta)[1] * " and " * widehat(beta)[2])) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.title = element_blank())
ggsave(fig2, filename = "figure2.png", path = out_dir,
       device = "png", dpi = 600, width = 5.5, height = 4.5, units = "in")

################################ Figures 3, 4 and 5 ############################
# Forest plot of separate (filled circles) vs co-adjusted (open circles) estimates
forest_plot <- function(df, ylab, null, theme_fn, scale) {
  df$Exposure <- factor(df$Exposure, levels = rev(unique(df$Exposure)))
  ggplot(df, aes(x = Exposure, y = est, ymin = lower, ymax = upper, shape = Adjustment)) +
    geom_hline(yintercept = null, linetype = 2) +
    geom_linerange(position = position_dodge(width = 0.5), linewidth = 0.8) +
    geom_point(position = position_dodge(width = 0.5), size = 3, fill = "white", stroke = 0.8) +
    scale_shape_manual(values = c("Not co-adjusted" = 19, "Co-adjusted" = 21),
                       breaks = c("Not co-adjusted", "Co-adjusted")) +
    scale +
    labs(x = "", y = ylab) +
    coord_flip() +
    theme_fn(base_size = 12) +
    theme(legend.position = "bottom", legend.title = element_blank())
}

# Figure 3: prenatal lead and adult depression. Odds ratios (95% CI) per IQR of tooth
# lead, as published in Lin et al., JAMA Psychiatry 2025;82(12):1225-1233, Figure 1B
# (single-window models and the model co-adjusting for both trimesters).
lead_or <- data.frame(
  Exposure = rep(c("Second Trimester", "Third Trimester"), 2),
  Adjustment = rep(c("Not co-adjusted", "Co-adjusted"), each = 2),
  est = c(1.33, 1.55, 0.59, 2.00),
  lower = c(0.67, 1.23, 0.26, 1.49),
  upper = c(2.61, 1.97, 1.32, 2.68))
lead_plot <- forest_plot(lead_or, "OR (95% CI)", 1, theme_classic,
                         scale_y_log10(limits = c(0.2, 4), breaks = c(0.25, 0.5, 1, 2, 4)))
ggsave(lead_plot, filename = "figure3.png", path = out_dir,
       device = "png", dpi = 700, width = 6.0, height = 2.5, units = "in")

rd <- readRDS(file.path(out_dir, "nhanes_example.rds"))

# Figure 4
ltl_plot <- forest_plot(rd$ltl_slopes, "Slope (95% CI)", 0, theme_bw,
                        scale_y_continuous(limits = c(-0.1, 0.11)))
ggsave(ltl_plot, filename = "figure4.png", path = out_dir,
       device = "png", dpi = 700, width = 6.0, height = 2.5, units = "in")

# Figure 5: 95% confidence ellipse, as drawn by car::confidenceEllipse for a linear model
radius <- sqrt(2 * qf(0.95, 2, rd$ltl_df))
ell <- as.data.frame(car::ellipse(rd$ltl_coef, shape = rd$ltl_vcov, radius = radius, draw = FALSE))
names(ell) <- c("b153", "b180")
ellipse_plot <- ggplot(ell, aes(b153, b180)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_path(linewidth = 0.8) +
  annotate("point", x = rd$ltl_coef[1], y = rd$ltl_coef[2], size = 3) +
  labs(x = "ln(PCB 153) coefficient", y = "ln(PCB 180) coefficient") +
  theme_bw(base_size = 12)
ggsave(ellipse_plot, filename = "figure5.png", path = out_dir,
       device = "png", dpi = 700, width = 6.0, height = 3.4, units = "in")

# ==============================================================================
# Publication-Grade Figures for Milan Airbnb Bayesian Workflow Report & Slides
# ==============================================================================

.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(bayesplot)
  library(brms)
  library(loo)
  library(posterior)
  library(priorsense)
  library(scales)
})

proj_dir <- "."
fits_dir <- file.path(proj_dir, "fits")
fig_dir  <- file.path(proj_dir, "figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

prep <- readRDS(file.path(fits_dir, "prepared_data.rds"))
res  <- readRDS(file.path(fits_dir, "workflow_results.rds"))
m1   <- readRDS(file.path(fits_dir, "m1_fit.rds"))
m2   <- readRDS(file.path(fits_dir, "m2_fit.rds"))
m3   <- readRDS(file.path(fits_dir, "m3_fit.rds"))
m1_p <- readRDS(file.path(fits_dir, "m1_prior.rds"))
m2_p <- readRDS(file.path(fits_dir, "m2_prior.rds"))
m3_p <- readRDS(file.path(fits_dir, "m3_prior.rds"))

d_train <- prep$d_train
coords  <- prep$df_clean_coords

theme_bda <- function(base_size = 11.0) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.0, hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(color = "#444444", size = base_size - 1.1, margin = margin(b = 7)),
      axis.title = element_text(face = "bold", size = base_size - 0.4),
      strip.text = element_text(face = "bold", size = base_size - 0.2),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      plot.margin = margin(8, 12, 8, 8)
    )
}

save_both <- function(plot_obj, name, w = 10, h = 4.8) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot_obj, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot_obj, width = w, height = h, dpi = 300, bg = "white")
  cat("Saved", name, "\n")
}

# ------------------------------------------------------------------------------
# FIGURE 1: Spatial Map of Milan Listings + Log-Price Distribution by Room Type
# ------------------------------------------------------------------------------
duomo_lat <- 45.464211
duomo_lon <- 9.191383
deg_lat_km <- 1 / 111.32
deg_lon_km <- 1 / (111.32 * cos(duomo_lat * pi / 180))

make_circle <- function(r_km) {
  ang <- seq(0, 2 * pi, length.out = 200)
  tibble(
    r = paste0(r_km, " km"),
    lon = duomo_lon + r_km * deg_lon_km * cos(ang),
    lat = duomo_lat + r_km * deg_lat_km * sin(ang)
  )
}
rings <- bind_rows(make_circle(2.5), make_circle(5.0))

landmarks <- tibble(
  label = c("Duomo", "Brera", "Garibaldi", "Navigli", "Citta' Studi", "Bovisa", "S. Siro", "Corvetto"),
  lon   = c(9.1914,  9.1880,  9.1875,      9.1740,    9.2290,         9.1590,   9.1240,    9.2240),
  lat   = c(45.4642, 45.4745, 45.4855,     45.4505,   45.4780,        45.5030,  45.4780,   45.4400)
)

p1a <- ggplot(coords, aes(x = longitude, y = latitude, z = price_eur)) +
  stat_summary_2d(fun = median, bins = 38, alpha = 0.92) +
  geom_path(data = rings, aes(x = lon, y = lat, group = r), inherit.aes = FALSE,
            linetype = "dashed", color = "white", linewidth = 0.55, alpha = 0.85) +
  geom_point(data = landmarks, aes(x = lon, y = lat), inherit.aes = FALSE,
             shape = 21, fill = "white", color = "black", size = 2.0, stroke = 0.7) +
  geom_label(data = landmarks, aes(x = lon, y = lat, label = label), inherit.aes = FALSE,
             size = 2.55, fontface = "bold", nudge_y = 0.0055, label.padding = unit(0.12, "lines"),
             fill = alpha("white", 0.84), linewidth = 0.2) +
  scale_fill_viridis_c(
    option = "inferno", trans = "log10",
    breaks = c(80, 140, 240, 420),
    labels = c("€80", "€140", "€240", "€420"),
    name = "Median Price",
    guide = guide_colorbar(barwidth = unit(4.8, "cm"), barheight = unit(0.35, "cm"))
  ) +
  coord_quickmap(xlim = c(9.08, 9.265), ylim = c(45.41, 45.528)) +
  labs(
    title = "A. Spatial Geography of Nightly Prices Across Milan",
    x = "Longitude (°E)", y = "Latitude (°N)"
  ) +
  theme_bda(10.3)

p1b <- ggplot(d_train, aes(x = log_price, fill = room_type, color = room_type)) +
  geom_density(alpha = 0.35, linewidth = 0.9) +
  geom_vline(xintercept = median(d_train$log_price), linetype = "dotted", color = "#222222", linewidth = 0.6) +
  scale_fill_manual(values = c("Entire home/apt" = "#1b6ca8", "Private room" = "#d95f02"), name = "Room Type") +
  scale_color_manual(values = c("Entire home/apt" = "#1b6ca8", "Private room" = "#d95f02"), name = "Room Type") +
  scale_x_continuous(
    breaks = log(c(30, 75, 165, 400, 1000)),
    labels = paste0(round(log(c(30, 75, 165, 400, 1000)), 1), "\n(€", c(30, 75, 165, 400, 1000), ")")
  ) +
  labs(
    title = "B. Log-Price Distribution & Tails (N = 3,000)",
    x = "Log Nightly Price  [log(EUR) and EUR equivalent]",
    y = "Kernel Density"
  ) +
  theme_bda(10.3)

save_both(p1a + p1b + plot_layout(widths = c(1.12, 1)), "fig1_milan_eda", w = 11.4, h = 4.9)

# ------------------------------------------------------------------------------
# FIGURE 2: Prior Predictive Checks Across M1, M2, M3
# ------------------------------------------------------------------------------
set.seed(2026)
y_prior_m1 <- as.vector(posterior_predict(m1_p, ndraws = 200))
y_prior_m2 <- as.vector(posterior_predict(m2_p, ndraws = 200))
y_prior_m3 <- as.vector(posterior_predict(m3_p, ndraws = 200))

prior_df <- bind_rows(
  tibble(Model = "M1: Pooled Gaussian", y_sim = y_prior_m1),
  tibble(Model = "M2: Hierarchical Gaussian", y_sim = y_prior_m2),
  tibble(Model = "M3: Distributional Student-t", y_sim = y_prior_m3)
) |> filter(y_sim >= 0, y_sim <= 10)

obs_df <- bind_rows(
  tibble(Model = "M1: Pooled Gaussian", log_price = d_train$log_price),
  tibble(Model = "M2: Hierarchical Gaussian", log_price = d_train$log_price),
  tibble(Model = "M3: Distributional Student-t", log_price = d_train$log_price)
)

p2 <- ggplot() +
  geom_density(data = prior_df, aes(x = y_sim, fill = "Prior predictive p(y_tilde)"),
               color = "#2b5c8f", alpha = 0.35, linewidth = 0.8) +
  geom_density(data = obs_df, aes(x = log_price, color = "Observed Milan data y"),
               linewidth = 1.0, linetype = "solid") +
  geom_vline(xintercept = c(log(20), log(2000)), linetype = "dashed", color = "grey45", linewidth = 0.5) +
  facet_wrap(~Model, ncol = 3) +
  scale_fill_manual(values = c("Prior predictive p(y_tilde)" = "#6baed6"), name = NULL) +
  scale_color_manual(values = c("Observed Milan data y" = "#b30000"), name = NULL) +
  scale_x_continuous(
    limits = c(0, 10),
    breaks = c(1, 3, 5, 7, 9),
    labels = c("1.0\n(€3)", "3.0\n(€20)", "5.0\n(€148)", "7.0\n(€1.1k)", "9.0\n(€8.1k)")
  ) +
  labs(
    title = "Prior Predictive Checks Across Candidate Models (M1, M2, M3)",
    x = "Log Nightly Price [log(EUR)]",
    y = "Density"
  ) +
  theme_bda(10.3)

save_both(p2, "fig2_prior_pc", w = 11.2, h = 4.0)

# ------------------------------------------------------------------------------
# FIGURE 3: Convergence Diagnostics (Rhat vs ESS + Rank Histograms for M3)
# ------------------------------------------------------------------------------
get_par_diag <- function(fit, label) {
  dr <- as_draws_df(fit)
  vars <- setdiff(variables(dr), c(".chain", ".iteration", ".draw", "lprior", "lp__"))
  summarise_draws(subset_draws(dr, variable = vars), "rhat", "ess_bulk", "ess_tail") |>
    mutate(Model = label)
}
all_par_diag <- bind_rows(
  get_par_diag(m1, "M1: Pooled Gaussian"),
  get_par_diag(m2, "M2: Hierarchical Gaussian"),
  get_par_diag(m3, "M3: Distributional Student-t")
)

p3a <- ggplot(all_par_diag, aes(x = ess_bulk, y = rhat, color = Model)) +
  geom_hline(yintercept = 1.01, linetype = "dashed", color = "#b30000", linewidth = 0.6) +
  geom_vline(xintercept = 400, linetype = "dashed", color = "#b30000", linewidth = 0.6) +
  geom_point(alpha = 0.65, size = 1.8) +
  annotate("text", x = 580, y = 1.0108, label = "Rhat = 1.01 threshold", hjust = 0, size = 2.9, color = "#b30000", fontface = "bold") +
  annotate("text", x = 520, y = 0.9993, label = "ESS = 400 threshold ->", hjust = 0, size = 2.9, color = "#b30000", fontface = "bold") +
  scale_color_manual(values = c("#4daf4a", "#377eb8", "#e41a1c")) +
  coord_cartesian(ylim = c(0.999, 1.012)) +
  labs(
    title = "A. Split-Rhat vs. Bulk-ESS (All Parameters)",
    x = "Bulk Effective Sample Size (ESS)", y = "Split-Rhat"
  ) +
  theme_bda(10.0)

dr3_arr <- as_draws_array(m3)
p3b <- mcmc_rank_overlay(
  dr3_arr,
  pars = c("b_Intercept", "sd_nil__Intercept", "b_sigma_is_private_room", "nu"),
  n_bins = 20
) +
  scale_color_brewer(palette = "Dark2", name = "Chain") +
  labs(
    title = "B. Chain Rank-Uniformity Overlay (Model M3)",
    x = "Rank Bin (4,000 post-warmup draws)", y = "Frequency"
  ) +
  theme_bda(10.0)

save_both(p3a + p3b + plot_layout(widths = c(1.02, 1.18)), "fig3_mcmc_diagnostics", w = 11.4, h = 4.5)

# ------------------------------------------------------------------------------
# FIGURE 4: Posterior Predictive Checks (Density Overlay + Tail-to-Bulk Ratio)
# ------------------------------------------------------------------------------
set.seed(2026)
yrep1 <- posterior_predict(m1, ndraws = 300)
yrep2 <- posterior_predict(m2, ndraws = 300)
yrep3 <- posterior_predict(m3, ndraws = 300)
y_obs <- d_train$log_price

# Quantile-based Tail-to-Bulk Ratio: (Q99 - Q01) / (Q75 - Q25)
# Finite even when Student-t degrees of freedom nu < 4!
tail_ratio_fn <- function(x) {
  qs <- quantile(x, probs = c(0.01, 0.25, 0.75, 0.99), names = FALSE)
  (qs[4] - qs[1]) / (qs[3] - qs[2])
}
obs_tail_ratio <- tail_ratio_fn(y_obs)

make_dens_panel <- function(yrep, title_txt) {
  ppc_dens_overlay(y_obs, yrep[1:50, ]) +
    coord_cartesian(xlim = c(3.2, 7.2), ylim = c(0, 1.05)) +
    labs(title = title_txt, x = "log(Price in EUR)", y = "Density") +
    theme_bda(9.6) +
    theme(legend.position = "none")
}

tr_df <- bind_rows(
  tibble(Model = "M1: Pooled Gaussian", tr = apply(yrep1, 1, tail_ratio_fn)),
  tibble(Model = "M2: Hierarchical Gaussian", tr = apply(yrep2, 1, tail_ratio_fn)),
  tibble(Model = "M3: Distributional Student-t", tr = apply(yrep3, 1, tail_ratio_fn))
)

p4_top <- make_dens_panel(yrep1, "M1: Over-Smoothed Peak") |
          make_dens_panel(yrep2, "M2: Still Over-Smoothed") |
          make_dens_panel(yrep3, "M3: Captures Peak & Tails")

p4_bot <- ggplot(tr_df, aes(x = tr)) +
  geom_histogram(bins = 26, fill = "#74a9cf", color = "white", alpha = 0.9) +
  geom_vline(xintercept = obs_tail_ratio, color = "#b30000", linewidth = 1.05, linetype = "solid") +
  facet_wrap(~Model, ncol = 3) +
  labs(
    title = sprintf("Posterior Predictive Tail-to-Bulk Ratio T(y_rep) = (Q99 - Q01) / IQR  [Observed T(y) = %.2f, Red Line]", obs_tail_ratio),
    x = "Tail-to-Bulk Quantile Ratio  [(Q99 - Q01) / IQR]", y = "Predictive Draws"
  ) +
  theme_bda(9.6)

save_both(p4_top / p4_bot + plot_layout(heights = c(1.05, 0.98)), "fig4_ppc_comparison", w = 11.4, h = 6.2)

# ------------------------------------------------------------------------------
# FIGURE 5: LOO-PIT Calibration & Heteroscedastic Room-Type Dispersion PPC
# ------------------------------------------------------------------------------
set.seed(2026)
yrep2_full <- posterior_predict(m2)
yrep3_full <- posterior_predict(m3)

p5a_m2 <- ppc_loo_pit_qq(y = y_obs, yrep = yrep2_full, lw = weights(res$loo2$psis_object)) +
  labs(title = "A1. LOO-PIT Q-Q: M2 (Gaussian)", subtitle = "S-curve indicates peak/tail miscalibration") +
  theme_bda(9.8) +
  theme(legend.position = "none")

p5a_m3 <- ppc_loo_pit_qq(y = y_obs, yrep = yrep3_full, lw = weights(res$loo3$psis_object)) +
  labs(title = "A2. LOO-PIT Q-Q: M3 (Student-t)", subtitle = "Uniform calibration along diagonal") +
  theme_bda(9.8) +
  theme(legend.position = "none")

rm(yrep2_full, yrep3_full); gc()

idx_ent  <- which(d_train$is_private_room == 0)
idx_priv <- which(d_train$is_private_room == 1)

# Use robust IQR dispersion per room type so extreme draws don't skew visual comparison, or SD! Let's check SD:
sd_grp_df <- bind_rows(
  tibble(Model = "M2 (Homoscedastic)", Room = "Entire home/apt", sd_rep = apply(yrep2[, idx_ent], 1, sd), sd_obs = sd(y_obs[idx_ent])),
  tibble(Model = "M2 (Homoscedastic)", Room = "Private room",    sd_rep = apply(yrep2[, idx_priv], 1, sd), sd_obs = sd(y_obs[idx_priv])),
  tibble(Model = "M3 (Heteroscedastic)", Room = "Entire home/apt", sd_rep = apply(yrep3[, idx_ent], 1, sd), sd_obs = sd(y_obs[idx_ent])),
  tibble(Model = "M3 (Heteroscedastic)", Room = "Private room",    sd_rep = apply(yrep3[, idx_priv], 1, sd), sd_obs = sd(y_obs[idx_priv]))
) |> filter(sd_rep <= 0.85)

p5b <- ggplot(sd_grp_df, aes(x = sd_rep, fill = Model)) +
  geom_density(alpha = 0.45, linewidth = 0.7) +
  geom_vline(aes(xintercept = sd_obs), color = "#b30000", linewidth = 1.0, linetype = "dashed") +
  facet_wrap(~Room, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("M2 (Homoscedastic)" = "#377eb8", "M3 (Heteroscedastic)" = "#e41a1c")) +
  labs(
    title = "B. Group SD by Room Type",
    x = "Predictive Group SD [log(EUR)]", y = "Density"
  ) +
  theme_bda(9.8)

save_both((p5a_m2 | p5a_m3 | p5b) + plot_layout(widths = c(1, 1, 1.15)), "fig5_disp_and_loopit", w = 11.4, h = 4.4)

# ------------------------------------------------------------------------------
# FIGURE 6: Prior Sensitivity Analysis (Power-Scaling + Explicit Refits)
# ------------------------------------------------------------------------------
ps_all <- bind_rows(
  as_tibble(res$ps1) |> mutate(Model = "M1"),
  as_tibble(res$ps2) |> mutate(Model = "M2"),
  as_tibble(res$ps3) |> mutate(Model = "M3")
) |>
  mutate(
    clean_var = recode(variable,
      "b_Intercept" = "Intercept",
      "b_log2_acc_c" = "log2(Accommodates)",
      "b_bedrooms_c" = "Bedrooms",
      "b_bathrooms_c" = "Bathrooms",
      "b_is_private_room" = "Private Room",
      "b_dist_duomo_c" = "Distance to Duomo",
      "b_has_elevator" = "Elevator",
      "sd_nil__Intercept" = "NIL Intercept SD",
      "sd_nil__log2_acc_c" = "NIL Slope SD",
      "b_sigma_Intercept" = "Log-Sigma Intercept",
      "b_sigma_is_private_room" = "Log-Sigma Private Room",
      "sigma" = "Sigma",
      "nu" = "Student-t df (nu)"
    )
  )

p6a <- ggplot(ps_all, aes(x = prior, y = reorder(clean_var, prior), color = Model, shape = Model)) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "#b30000", linewidth = 0.7) +
  geom_point(size = 2.7, position = position_dodge(width = 0.45)) +
  annotate("text", x = 0.0508, y = 2.4, label = "CJSD = 0.05\nthreshold", hjust = 0, size = 2.8, color = "#b30000", fontface = "bold") +
  scale_x_continuous(limits = c(0, 0.068)) +
  scale_color_manual(values = c("M1" = "#4daf4a", "M2" = "#377eb8", "M3" = "#e41a1c")) +
  labs(
    title = "A. Power-Scaling Sensitivity (priorsense)",
    x = "Prior Sensitivity (CJSD)", y = NULL
  ) +
  theme_bda(9.8)

refit_plot_df <- res$sens_refit_summary |>
  filter(variable %in% c("b_log2_acc_c", "b_bedrooms_c", "b_is_private_room", "b_dist_duomo_c", "sd_nil__Intercept")) |>
  mutate(
    q05 = `5%`,
    q95 = `95%`,
    clean_var = recode(variable,
      "b_log2_acc_c" = "log2(Accommodates)",
      "b_bedrooms_c" = "Bedrooms",
      "b_is_private_room" = "Private Room",
      "b_dist_duomo_c" = "Dist. to Duomo (km)",
      "sd_nil__Intercept" = "NIL Intercept SD"
    ),
    Prior_Regime = factor(Prior_Regime, levels = c("Tighter Informative", "Baseline Weakly Informative", "Wider Diffuse"))
  )

p6b <- ggplot(refit_plot_df, aes(x = mean, y = clean_var, xmin = q05, xmax = q95, color = Prior_Regime)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.55), size = 0.35, linewidth = 0.65) +
  facet_wrap(~Model, ncol = 3) +
  scale_color_manual(values = c("#1b9e77", "#d95f02", "#7570b3"), name = "Prior Regime") +
  labs(
    title = "B. Explicit Alternative-Prior Refits (M1, M2, M3)",
    x = "Posterior Estimate (Mean & 90% CI)", y = NULL
  ) +
  theme_bda(9.8)

save_both(p6a + p6b + plot_layout(widths = c(0.92, 1.38)), "fig6_sensitivity", w = 11.5, h = 4.6)

# ------------------------------------------------------------------------------
# FIGURE 7: Model Comparison (PSIS-LOO-CV + Held-Out Euro Calibration)
# ------------------------------------------------------------------------------
loo_df <- tibble(
  Model = factor(c("M1: Pooled\nGaussian", "M2: Hierarchical\nGaussian", "M3: Distributional\nStudent-t"),
                 levels = c("M1: Pooled\nGaussian", "M2: Hierarchical\nGaussian", "M3: Distributional\nStudent-t")),
  elpd_diff = c(res$loo_comp["m1", "elpd_diff"], res$loo_comp["m2", "elpd_diff"], 0),
  se_diff   = c(res$loo_comp["m1", "se_diff"],   res$loo_comp["m2", "se_diff"],   0),
  p_loo     = c(res$loo1$estimates["p_loo", "Estimate"],    res$loo2$estimates["p_loo", "Estimate"],    res$loo3$estimates["p_loo", "Estimate"])
)

p7a <- ggplot(loo_df, aes(x = elpd_diff, y = Model, color = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = elpd_diff - 2 * se_diff, xmax = elpd_diff + 2 * se_diff), height = 0.2, linewidth = 0.9) +
  geom_point(size = 3.5) +
  geom_text(aes(label = sprintf("Δelpd = %.0f (SE %.0f) | p_loo = %.1f", elpd_diff, se_diff, p_loo)),
            nudge_y = 0.30, size = 2.95, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("#4daf4a", "#377eb8", "#e41a1c")) +
  coord_cartesian(xlim = c(-560, 105)) +
  labs(
    title = "A. PSIS-LOO-CV Predictive Comparison",
    x = "ELPD Difference vs. M3 (Δelpd_loo)", y = NULL
  ) +
  theme_bda(10.0) +
  theme(legend.position = "none")

ho_df <- res$holdout_metrics |>
  mutate(Short = factor(c("M1: Pooled Gaussian", "M2: Hierarchical Gaussian", "M3: Distributional Student-t"),
                        levels = c("M1: Pooled Gaussian", "M2: Hierarchical Gaussian", "M3: Distributional Student-t")))

p7b <- ggplot(ho_df, aes(x = Mean_90_Width_EUR, y = Cov_90_Pct, color = Short)) +
  geom_hline(yintercept = 90, linetype = "dashed", color = "#b30000", linewidth = 0.7) +
  geom_point(size = 4.0) +
  geom_text(aes(label = sprintf("%s\nMedAE = €%.1f | Cov = %.1f%%", Short, MedAE_EUR, Cov_90_Pct)),
            nudge_y = c(-0.48, 0.44, 0.48), hjust = c(0.75, 0.45, 0.22), size = 2.85, fontface = "bold", show.legend = FALSE) +
  annotate("text", x = 250, y = 89.62, label = "Nominal 90% coverage target", hjust = 0, size = 2.85, color = "#b30000", fontface = "bold") +
  scale_color_manual(values = c("#4daf4a", "#377eb8", "#e41a1c")) +
  coord_cartesian(xlim = c(224, 283), ylim = c(89.3, 93.1)) +
  labs(
    title = "B. Held-Out Test-Set Evaluation (N = 15,949 Listings)",
    x = "Mean 90% Predictive Interval Width (EUR/night)", y = "Empirical 90% Coverage (%)"
  ) +
  theme_bda(10.0) +
  theme(legend.position = "none")

save_both(p7a + p7b, "fig7_loo_and_holdout", w = 11.4, h = 4.3)

# ------------------------------------------------------------------------------
# FIGURE 8: Substantive Results (Hedonic Elasticities + Milan NIL Shrinkage)
# ------------------------------------------------------------------------------
dr3 <- as_draws_df(m3)
hed_vars <- c("b_bathrooms_c", "b_log2_acc_c", "b_bedrooms_c", "b_has_elevator",
              "b_is_superhost", "b_is_multi_host", "b_log_reviews_c",
              "b_dist_duomo_c", "b_is_private_room")

hed_df <- summarise_draws(
  subset_draws(dr3, variable = hed_vars),
  med = ~100 * (exp(median(.x)) - 1),
  q05 = ~100 * (exp(quantile(.x, 0.05, names = FALSE)) - 1),
  q25 = ~100 * (exp(quantile(.x, 0.25, names = FALSE)) - 1),
  q75 = ~100 * (exp(quantile(.x, 0.75, names = FALSE)) - 1),
  q95 = ~100 * (exp(quantile(.x, 0.95, names = FALSE)) - 1)
) |>
  mutate(
    Label = recode(variable,
      "b_bathrooms_c" = "+1 Bathroom",
      "b_log2_acc_c" = "Doubling Guest Capacity",
      "b_bedrooms_c" = "+1 Bedroom",
      "b_has_elevator" = "Building Has Elevator",
      "b_is_superhost" = "Superhost Status",
      "b_is_multi_host" = "Multi-Listing Host (>1)",
      "b_log_reviews_c" = "+1 Unit log(1 + Reviews)",
      "b_dist_duomo_c" = "+1 km Distance from Duomo",
      "b_is_private_room" = "Private Room (vs. Entire Apt)"
    )
  )

p8a <- ggplot(hed_df, aes(x = med, y = reorder(Label, med))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = q05, xmax = q95), height = 0, linewidth = 0.7, color = "#2b5c8f") +
  geom_errorbarh(aes(xmin = q25, xmax = q75), height = 0, linewidth = 1.9, color = "#08306b") +
  geom_point(size = 2.6, color = "#e41a1c") +
  geom_text(aes(label = sprintf("%+.1f%%", med)), nudge_y = 0.34, size = 2.8, fontface = "bold", color = "#222222") +
  scale_x_continuous(labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%"), limits = c(-24, 28)) +
  labs(
    title = "A. Multiplicative Price Associations (Model M3)",
    x = "Multiplicative Association with Median Price (%)", y = NULL
  ) +
  theme_bda(9.8)

epred_m1 <- colMeans(posterior_epred(m1, ndraws = 500))
raw_nil <- d_train |>
  mutate(res_m1 = log_price - epred_m1) |>
  group_by(nil) |>
  summarise(n_j = n(), unpooled = mean(res_m1), .groups = "drop")

re3 <- ranef(m3, probs = c(0.05, 0.95))$nil
shr_df <- tibble(
  nil = rownames(re3[, , "Intercept"]),
  pooled = re3[, "Estimate", "Intercept"],
  q05    = re3[, "Q5", "Intercept"],
  q95    = re3[, "Q95", "Intercept"]
) |> left_join(raw_nil, by = "nil")

hl_nils <- shr_df |>
  filter(nil %in% c("DUOMO", "BRERA", "PAGANO", "S. SIRO", "LODI - CORVETTO", "BOVISA", "FIGINO", "BRUZZANO")) |>
  mutate(
    nx = case_when(
      nil == "BRERA" ~ 0.19,
      nil == "PAGANO" ~ -0.16,
      nil == "S. SIRO" ~ 0.18,
      nil == "BOVISA" ~ -0.15,
      TRUE ~ 0.0
    ),
    ny = case_when(
      nil == "DUOMO" ~ 0.042, nil == "BRERA" ~ 0.005, nil == "PAGANO" ~ 0.030,
      nil == "S. SIRO" ~ 0.015, nil == "FIGINO" ~ 0.042, nil == "BRUZZANO" ~ -0.042,
      nil == "BOVISA" ~ -0.025, nil == "LODI - CORVETTO" ~ -0.042, TRUE ~ 0.032)
  )

p8b <- ggplot(shr_df, aes(x = unpooled, y = pooled)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey55") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey55") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(ymin = q05, ymax = q95), width = 0, alpha = 0.26, color = "#555555") +
  geom_point(aes(size = n_j, fill = log10(n_j)), shape = 21, color = "black", stroke = 0.35, alpha = 0.9) +
  geom_label(data = hl_nils, aes(x = unpooled + nx, y = pooled + ny, label = paste0(nil, " (n=", n_j, ")")),
             size = 2.4, fontface = "bold", label.padding = unit(0.11, "lines"),
             fill = alpha("white", 0.88), linewidth = 0.2) +
  scale_fill_viridis_c(
    option = "viridis", name = "log10(n_j)",
    guide = guide_colorbar(barwidth = unit(4.0, "cm"), barheight = unit(0.32, "cm"))
  ) +
  scale_size_continuous(range = c(1.8, 5.8), guide = "none") +
  coord_cartesian(xlim = c(-0.38, 1.22), ylim = c(-0.30, 0.43)) +
  labs(
    title = "B. M1 Mean Log-Residuals vs. M3 NIL Intercepts",
    x = "M1 Mean Log-Residual by NIL", y = "M3 Posterior NIL Intercept (u_0j & 90% CI)"
  ) +
  theme_bda(9.8)

save_both(p8a + p8b + plot_layout(widths = c(0.95, 1.22)), "fig8_substantive_milan", w = 11.5, h = 4.9)
cat("ALL 8 FIGURES GENERATED SUCCESSFULLY!\n")


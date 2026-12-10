# ==============================================================================
# Complete Bayesian Workflow Pipeline: Milan Airbnb Pricing Dynamics (2026)
# Course: Bayesian Data Analysis (CS-E5710)
# ==============================================================================

.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
rtools_paths <- c("C:/rtools44/usr/bin", "C:/rtools44/x86_64-w64-mingw32.static.posix/bin")
Sys.setenv(PATH = paste(paste(rtools_paths, collapse = ";"), Sys.getenv("PATH"), sep = ";"))

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(brms)
  library(cmdstanr)
  library(loo)
  library(posterior)
  library(priorsense)
})

options(mc.cores = 4, brms.backend = "cmdstanr")

proj_dir <- "."
fits_dir <- file.path(proj_dir, "fits")
if (!dir.exists(fits_dir)) dir.create(fits_dir, recursive = TRUE)

cat("=== [1/6] Loading and Preprocessing Milan Inside Airbnb Data ===\n")
df_raw <- read_csv(file.path(proj_dir, "data", "listings.csv.gz"), show_col_types = FALSE)

n_raw <- nrow(df_raw)

df_step1 <- df_raw |>
  mutate(
    price_eur = as.numeric(gsub("[^0-9.]", "", price)),
    bathrooms_num = case_when(
      str_detect(tolower(bathrooms_text), "half") ~ 0.5,
      TRUE ~ as.numeric(str_extract(bathrooms_text, "[0-9]+\\.?[0-9]*"))
    ),
    nil = str_replace_all(neighbourhood_cleansed, "CITT[^\x20-\x7E]+", "CITTA'"),
    dist_duomo_km = sqrt(((latitude - 45.464211) * 111.32)^2 +
                         ((longitude - 9.191383) * 111.32 * cos(45.464211 * pi / 180))^2),
    is_private_room = as.integer(room_type == "Private room"),
    is_superhost = as.integer(host_is_superhost),
    is_multi_host = as.integer(calculated_host_listings_count > 1),
    has_elevator = as.integer(str_detect(tolower(amenities), "elevator")),
    has_cin = as.integer(!is.na(license) & str_detect(toupper(license), "IT015146")),
    log_reviews = log1p(number_of_reviews)
  )

n_with_price <- sum(!is.na(df_step1$price_eur) & df_step1$price_eur > 0)
df_short_term <- df_step1 |> filter(!is.na(price_eur), price_eur > 0, !is.na(minimum_nights), minimum_nights <= 30)
n_short_term <- nrow(df_short_term)

df_clean <- df_short_term |>
  filter(
    room_type %in% c("Entire home/apt", "Private room"),
    price_eur >= 20, price_eur <= 2000,
    !is.na(accommodates), accommodates >= 1,
    !is.na(bedrooms),
    !is.na(bathrooms_num), bathrooms_num >= 0.5, bathrooms_num <= 8,
    !is.na(is_superhost)
  ) |>
  mutate(
    log_price = log(price_eur),
    log2_acc_c = log2(accommodates) - 1,     # 0 = 2 guests; +1 = doubling capacity
    bedrooms_c = bedrooms - 1,               # 0 = 1 bedroom (typical Milanese bilocale)
    bathrooms_c = bathrooms_num - 1,         # 0 = 1 bathroom
    dist_duomo_c = dist_duomo_km - 2.5       # 0 = 2.5 km from Piazza del Duomo
  )

n_clean <- nrow(df_clean)

set.seed(2026)
train_idx <- sample(seq_len(n_clean), size = 3000)
mean_log_rev_train <- mean(df_clean$log_reviews[train_idx])

d_train <- df_clean[train_idx, ] |>
  mutate(log_reviews_c = log_reviews - mean_log_rev_train) |>
  select(id, name, nil, latitude, longitude, price_eur, log_price,
         accommodates, log2_acc_c, bedrooms, bedrooms_c, bathrooms_num, bathrooms_c,
         room_type, is_private_room, dist_duomo_km, dist_duomo_c,
         has_elevator, is_superhost, is_multi_host, has_cin,
         number_of_reviews, log_reviews, log_reviews_c, minimum_nights)

d_test <- df_clean[-train_idx, ] |>
  mutate(log_reviews_c = log_reviews - mean_log_rev_train) |>
  select(id, name, nil, latitude, longitude, price_eur, log_price,
         accommodates, log2_acc_c, bedrooms, bedrooms_c, bathrooms_num, bathrooms_c,
         room_type, is_private_room, dist_duomo_km, dist_duomo_c,
         has_elevator, is_superhost, is_multi_host, has_cin,
         number_of_reviews, log_reviews, log_reviews_c, minimum_nights)

funnel_df <- tibble(
  Step = c(
    "Raw Inside Airbnb Milan snapshot (Sept 2026)",
    "Active listings with non-missing nightly price",
    "Legal short-term rentals (minimum_nights <= 30)",
    "Residential Entire apt / Private room, 20 <= price <= 2000 EUR",
    "Random Bayesian estimation sample",
    "Held-out external validation set"
  ),
  Listings = c(n_raw, n_with_price, n_short_term, n_clean, nrow(d_train), nrow(d_test)),
  NIL_Count = c(
    length(unique(df_raw$neighbourhood_cleansed)),
    length(unique(df_step1$nil[!is.na(df_step1$price_eur) & df_step1$price_eur > 0])),
    length(unique(df_short_term$nil)),
    length(unique(df_clean$nil)),
    length(unique(d_train$nil)),
    length(unique(d_test$nil))
  )
)
print(funnel_df)

saveRDS(list(
  funnel = funnel_df,
  d_train = d_train,
  d_test = d_test,
  df_clean_coords = df_clean |> select(id, nil, latitude, longitude, price_eur, log_price, dist_duomo_km, room_type),
  mean_log_rev_train = mean_log_rev_train
), file.path(fits_dir, "prepared_data.rds"))

# ==============================================================================
# Formulas & Priors
# ==============================================================================
f1 <- bf(
  log_price ~ 1 + log2_acc_c + bedrooms_c + bathrooms_c + is_private_room +
    dist_duomo_c + has_elevator + is_superhost + is_multi_host + log_reviews_c,
  family = gaussian()
)
p1 <- c(
  prior(normal(5.0, 0.7), class = "Intercept"),
  prior(normal(0, 0.5), class = "b"),
  prior(exponential(2), class = "sigma")
)

f2 <- bf(
  log_price ~ 1 + log2_acc_c + bedrooms_c + bathrooms_c + is_private_room +
    dist_duomo_c + has_elevator + is_superhost + is_multi_host + log_reviews_c +
    (1 + log2_acc_c | nil),
  family = gaussian()
)
p2 <- c(
  prior(normal(5.0, 0.7), class = "Intercept"),
  prior(normal(0, 0.5), class = "b"),
  prior(normal(0, 0.4), class = "sd", coef = "Intercept", group = "nil"),
  prior(normal(0, 0.25), class = "sd", coef = "log2_acc_c", group = "nil"),
  prior(lkj(2), class = "cor", group = "nil"),
  prior(exponential(2), class = "sigma")
)

f3 <- bf(
  log_price ~ 1 + log2_acc_c + bedrooms_c + bathrooms_c + is_private_room +
    dist_duomo_c + has_elevator + is_superhost + is_multi_host + log_reviews_c +
    (1 + log2_acc_c | nil),
  sigma ~ 1 + is_private_room + dist_duomo_c + log2_acc_c,
  family = student()
)
p3 <- c(
  prior(normal(5.0, 0.7), class = "Intercept"),
  prior(normal(0, 0.5), class = "b"),
  prior(normal(0, 0.4), class = "sd", coef = "Intercept", group = "nil"),
  prior(normal(0, 0.25), class = "sd", coef = "log2_acc_c", group = "nil"),
  prior(lkj(2), class = "cor", group = "nil"),
  prior(normal(-1.0, 0.5), class = "Intercept", dpar = "sigma"),
  prior(normal(0, 0.3), class = "b", dpar = "sigma"),
  prior(gamma(2, 0.1), class = "nu")
)

cat("\n=== [2/6] Prior Predictive Simulations ===\n")
m1_prior <- brm(f1, data = d_train, prior = p1, sample_prior = "only",
                chains = 4, iter = 1000, warmup = 500, seed = 2026, refresh = 0,
                file = file.path(fits_dir, "m1_prior"))
m2_prior <- brm(f2, data = d_train, prior = p2, sample_prior = "only",
                chains = 4, iter = 1000, warmup = 500, seed = 2026, refresh = 0,
                file = file.path(fits_dir, "m2_prior"))
m3_prior <- brm(f3, data = d_train, prior = p3, sample_prior = "only",
                chains = 4, iter = 1000, warmup = 500, seed = 2026, refresh = 0,
                file = file.path(fits_dir, "m3_prior"))
cat("Prior predictive models fitted.\n")

cat("\n=== [3/6] Fitting Core Models (M1, M2 initial, M2 adapted, M3) ===\n")
t0 <- Sys.time()
m1 <- brm(f1, data = d_train, prior = p1,
          chains = 4, iter = 2000, warmup = 1000,
          control = list(adapt_delta = 0.95), seed = 2026, refresh = 0,
          file = file.path(fits_dir, "m1_fit"))
cat("M1 fitted in", round(difftime(Sys.time(), t0, units = "secs"), 1), "s\n")

# Initial fit of M2 with default adapt_delta = 0.80 to check funnel divergences
t0 <- Sys.time()
m2_init <- brm(f2, data = d_train, prior = p2,
               chains = 4, iter = 2000, warmup = 1000,
               control = list(adapt_delta = 0.80), seed = 2026, refresh = 0,
               file = file.path(fits_dir, "m2_init_fit"))
cat("M2 (adapt_delta=0.80) fitted in", round(difftime(Sys.time(), t0, units = "secs"), 1), "s\n")

# Adapted fit of M2 with adapt_delta = 0.95
t0 <- Sys.time()
m2 <- brm(f2, data = d_train, prior = p2,
          chains = 4, iter = 2000, warmup = 1000,
          control = list(adapt_delta = 0.95), seed = 2026, refresh = 0,
          file = file.path(fits_dir, "m2_fit"))
cat("M2 (adapt_delta=0.95) fitted in", round(difftime(Sys.time(), t0, units = "secs"), 1), "s\n")

# Fit M3 with adapt_delta = 0.95
t0 <- Sys.time()
m3 <- brm(f3, data = d_train, prior = p3,
          chains = 4, iter = 2000, warmup = 1000,
          control = list(adapt_delta = 0.95), seed = 2026, refresh = 0,
          file = file.path(fits_dir, "m3_fit"))
cat("M3 (adapt_delta=0.95) fitted in", round(difftime(Sys.time(), t0, units = "secs"), 1), "s\n")

# Helper to summarize HMC & MCMC convergence diagnostics
extract_diag <- function(fit, model_label) {
  np <- nuts_params(fit)
  n_div <- sum(subset(np, Parameter == "divergent__")$Value)
  max_td <- max(subset(np, Parameter == "treedepth__")$Value)
  n_max_td <- sum(subset(np, Parameter == "treedepth__")$Value >= 10)
  dr <- as_draws_df(fit)
  # Exclude lp__ and lprior for parameter summary or include core + group params
  vars <- setdiff(variables(dr), c(".chain", ".iteration", ".draw", "lprior", "lp__"))
  summ <- summarise_draws(subset_draws(dr, variable = vars), "rhat", "ess_bulk", "ess_tail")
  tibble(
    Model = model_label,
    Divergences = n_div,
    Max_Treedepth = max_td,
    Hits_Max_TD10 = n_max_td,
    Max_Rhat = max(summ$rhat, na.rm = TRUE),
    Min_ESS_Bulk = min(summ$ess_bulk, na.rm = TRUE),
    Median_ESS_Bulk = median(summ$ess_bulk, na.rm = TRUE),
    Min_ESS_Tail = min(summ$ess_tail, na.rm = TRUE)
  )
}

diag_table <- bind_rows(
  extract_diag(m1, "M1: Pooled Gaussian (adapt_delta = 0.95)"),
  extract_diag(m2_init, "M2 (initial): Hierarchical Gaussian (adapt_delta = 0.80)"),
  extract_diag(m2, "M2: Hierarchical Gaussian (adapt_delta = 0.95)"),
  extract_diag(m3, "M3: Hierarchical Distributional Student-t (adapt_delta = 0.95)")
)
cat("\n=== Convergence Diagnostics Table ===\n")
print(diag_table)

cat("\n=== [4/6] Computing PSIS-LOO-CV and LOO-PIT ===\n")
loo1 <- loo(m1, save_psis = TRUE)
loo2 <- loo(m2, save_psis = TRUE)
loo3 <- loo(m3, save_psis = TRUE)
loo_comp <- loo_compare(loo1, loo2, loo3)
print(loo_comp)

cat("Pareto-k summary M1:\n"); print(pareto_k_table(loo1))
cat("Pareto-k summary M2:\n"); print(pareto_k_table(loo2))
cat("Pareto-k summary M3:\n"); print(pareto_k_table(loo3))

cat("\n=== [5/6] Prior Sensitivity Analysis (Power-Scaling + Explicit Refits for ALL 3 Models) ===\n")
ps1 <- powerscale_sensitivity(m1, variable = c("b_Intercept", "b_log2_acc_c", "b_bedrooms_c", "b_bathrooms_c", "b_is_private_room", "b_dist_duomo_c", "b_has_elevator", "sigma"))
ps2 <- powerscale_sensitivity(m2, variable = c("b_Intercept", "b_log2_acc_c", "b_bedrooms_c", "b_bathrooms_c", "b_is_private_room", "b_dist_duomo_c", "sd_nil__Intercept", "sd_nil__log2_acc_c", "sigma"))
ps3 <- powerscale_sensitivity(m3, variable = c("b_Intercept", "b_log2_acc_c", "b_bedrooms_c", "b_bathrooms_c", "b_is_private_room", "b_dist_duomo_c", "sd_nil__Intercept", "sd_nil__log2_acc_c", "b_sigma_Intercept", "b_sigma_is_private_room", "nu"))

cat("Power-scaling M1:\n"); print(ps1)
cat("Power-scaling M2:\n"); print(ps2)
cat("Power-scaling M3:\n"); print(ps3)

# Explicit Alternative Priors (Tight/Informative vs Wide/Diffuse) for ALL 3 Models
p1_tight <- c(
  prior(normal(4.9, 0.3), class = "Intercept"),
  prior(normal(0, 0.2), class = "b"),
  prior(exponential(4), class = "sigma")
)
p1_wide <- c(
  prior(normal(5.0, 1.5), class = "Intercept"),
  prior(normal(0, 1.5), class = "b"),
  prior(exponential(0.5), class = "sigma")
)

p2_tight <- c(
  prior(normal(4.9, 0.3), class = "Intercept"),
  prior(normal(0, 0.2), class = "b"),
  prior(normal(0, 0.15), class = "sd", coef = "Intercept", group = "nil"),
  prior(normal(0, 0.10), class = "sd", coef = "log2_acc_c", group = "nil"),
  prior(lkj(4), class = "cor", group = "nil"),
  prior(exponential(4), class = "sigma")
)
p2_wide <- c(
  prior(normal(5.0, 1.5), class = "Intercept"),
  prior(normal(0, 1.5), class = "b"),
  prior(normal(0, 1.0), class = "sd", coef = "Intercept", group = "nil"),
  prior(normal(0, 0.8), class = "sd", coef = "log2_acc_c", group = "nil"),
  prior(lkj(1), class = "cor", group = "nil"),
  prior(exponential(0.5), class = "sigma")
)

p3_tight <- c(
  prior(normal(4.9, 0.3), class = "Intercept"),
  prior(normal(0, 0.2), class = "b"),
  prior(normal(0, 0.15), class = "sd", coef = "Intercept", group = "nil"),
  prior(normal(0, 0.10), class = "sd", coef = "log2_acc_c", group = "nil"),
  prior(lkj(4), class = "cor", group = "nil"),
  prior(normal(-1.0, 0.25), class = "Intercept", dpar = "sigma"),
  prior(normal(0, 0.15), class = "b", dpar = "sigma"),
  prior(gamma(4, 0.2), class = "nu")
)
p3_wide <- c(
  prior(normal(5.0, 1.5), class = "Intercept"),
  prior(normal(0, 1.5), class = "b"),
  prior(normal(0, 1.0), class = "sd", coef = "Intercept", group = "nil"),
  prior(normal(0, 0.8), class = "sd", coef = "log2_acc_c", group = "nil"),
  prior(lkj(1), class = "cor", group = "nil"),
  prior(normal(-1.0, 1.2), class = "Intercept", dpar = "sigma"),
  prior(normal(0, 1.0), class = "b", dpar = "sigma"),
  prior(gamma(2, 0.05), class = "nu")
)

m1_tight <- brm(f1, data = d_train, prior = p1_tight, chains = 4, iter = 1500, warmup = 750, control = list(adapt_delta = 0.95), seed = 2026, refresh = 0, file = file.path(fits_dir, "m1_tight"))
m1_wide  <- brm(f1, data = d_train, prior = p1_wide,  chains = 4, iter = 1500, warmup = 750, control = list(adapt_delta = 0.95), seed = 2026, refresh = 0, file = file.path(fits_dir, "m1_wide"))
m2_tight <- brm(f2, data = d_train, prior = p2_tight, chains = 4, iter = 1500, warmup = 750, control = list(adapt_delta = 0.95), seed = 2026, refresh = 0, file = file.path(fits_dir, "m2_tight"))
m2_wide  <- brm(f2, data = d_train, prior = p2_wide,  chains = 4, iter = 1500, warmup = 750, control = list(adapt_delta = 0.95), seed = 2026, refresh = 0, file = file.path(fits_dir, "m2_wide"))
m3_tight <- brm(f3, data = d_train, prior = p3_tight, chains = 4, iter = 1500, warmup = 750, control = list(adapt_delta = 0.95), seed = 2026, refresh = 0, file = file.path(fits_dir, "m3_tight"))
m3_wide  <- brm(f3, data = d_train, prior = p3_wide,  chains = 4, iter = 1500, warmup = 750, control = list(adapt_delta = 0.95), seed = 2026, refresh = 0, file = file.path(fits_dir, "m3_wide"))
cat("All 6 sensitivity refit models completed.\n")

# Summarize sensitivity shifts on key quantities of interest
extract_sens <- function(fit, model_name, regime) {
  dr <- as_draws_df(fit)
  keep <- intersect(c("b_Intercept", "b_log2_acc_c", "b_bedrooms_c", "b_is_private_room",
                      "b_dist_duomo_c", "sd_nil__Intercept", "sd_nil__log2_acc_c", "sigma", "nu"),
                    variables(dr))
  summarise_draws(subset_draws(dr, variable = keep),
                  mean = mean, sd = sd,
                  q5 = ~quantile(.x, 0.05), q95 = ~quantile(.x, 0.95)) |>
    mutate(Model = model_name, Prior_Regime = regime)
}

sens_refit_summary <- bind_rows(
  extract_sens(m1_tight, "M1", "Tighter Informative"),
  extract_sens(m1,       "M1", "Baseline Weakly Informative"),
  extract_sens(m1_wide,  "M1", "Wider Diffuse"),
  extract_sens(m2_tight, "M2", "Tighter Informative"),
  extract_sens(m2,       "M2", "Baseline Weakly Informative"),
  extract_sens(m2_wide,  "M2", "Wider Diffuse"),
  extract_sens(m3_tight, "M3", "Tighter Informative"),
  extract_sens(m3,       "M3", "Baseline Weakly Informative"),
  extract_sens(m3_wide,  "M3", "Wider Diffuse")
)

cat("\n=== [6/6] Practical Predictive Evaluation on Held-Out Set (N = 15,949) ===\n")
eval_holdout <- function(fit, newdata, model_label) {
  set.seed(2026)
  # Draw 500 posterior predictive draws across all 15,949 held-out listings
  yrep_log <- posterior_predict(fit, newdata = newdata, ndraws = 500,
                                allow_new_levels = TRUE, sample_new_levels = "gaussian")
  yrep_eur <- exp(yrep_log)
  pred_med_eur <- apply(yrep_eur, 2, median)
  q05_eur <- apply(yrep_eur, 2, quantile, probs = 0.05)
  q95_eur <- apply(yrep_eur, 2, quantile, probs = 0.95)
  q25_eur <- apply(yrep_eur, 2, quantile, probs = 0.25)
  q75_eur <- apply(yrep_eur, 2, quantile, probs = 0.75)

  y_true <- newdata$price_eur
  tibble(
    Model = model_label,
    MAE_EUR = mean(abs(y_true - pred_med_eur)),
    MedAE_EUR = median(abs(y_true - pred_med_eur)),
    MAPE_Pct = 100 * median(abs(y_true - pred_med_eur) / y_true),
    Cov_50_Pct = 100 * mean(y_true >= q25_eur & y_true <= q75_eur),
    Cov_90_Pct = 100 * mean(y_true >= q05_eur & y_true <= q95_eur),
    Mean_90_Width_EUR = mean(q95_eur - q05_eur),
    Median_90_Width_EUR = median(q95_eur - q05_eur)
  )
}

holdout_metrics <- bind_rows(
  eval_holdout(m1, d_test, "M1: Pooled Gaussian"),
  eval_holdout(m2, d_test, "M2: Hierarchical Gaussian"),
  eval_holdout(m3, d_test, "M3: Hierarchical Distributional Student-t")
)
print(holdout_metrics)

# Save all precomputed diagnostics, LOO, sensitivity, and holdout objects
saveRDS(list(
  diag_table = diag_table,
  loo1 = loo1,
  loo2 = loo2,
  loo3 = loo3,
  loo_comp = loo_comp,
  ps1 = ps1,
  ps2 = ps2,
  ps3 = ps3,
  sens_refit_summary = sens_refit_summary,
  holdout_metrics = holdout_metrics
), file.path(fits_dir, "workflow_results.rds"))

cat("\n=== PIPELINE COMPLETED SUCCESSFULLY ===\n")

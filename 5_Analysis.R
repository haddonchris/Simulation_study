rm(list = ls())
graphics.off()

{
  library(ggplot2)
  library(tidyverse)
  library(DescTools)
  library(overlapping)
  library(cowplot)
  library(patchwork)
  library(ggh4x)
  library(car)
}

# READ IN THE DATA, COMBINE, AND EDIT: ####
# ==================================== #

{
  linear <- read.csv("./Data/Final_data/Linear_truth_comparison_metrics.csv")
  non <- read.csv("./Data/Final_data/Non_linear_truth_comparison_metrics.csv")
  semi <- read.csv(
    "./Data/Final_data/Semi_non_linear_truth_comparison_metrics.csv"
  )

  # Combine the three data frames into one and edit the sim column to be more descriptive:
  metrics <- rbind(linear, semi, non) |>
    dplyr::mutate(
      sim_mod_id = paste0(sim, "_", mod_id),
      sim = dplyr::case_when(
        sim == "L" ~ "Linear",
        sim == "SNL" ~ "Semi-Linear",
        sim == "NL" ~ "Non-Linear"
      ),
      sim = factor(sim, levels = c("Linear", "Semi-Linear", "Non-Linear"))
    )

  rm(linear, semi, non)
}

# ======================================================================================================== #
# ======================================================================================================== #

# ============= #
# OVERLAP TEST: ####
# ============= #

sim_levels <- unique(metrics$sim)

# Create an empty data frame to store the results of the overlap test
results_overlap <- data.frame(
  sim = character(),
  overlap_estimate = numeric(),
  overlap_ci_low = numeric(),
  overlap_ci_high = numeric(),
  stringsAsFactors = FALSE
)

{
  set.seed(3791)

  for (s in sim_levels) {
    cat("Calculating RMSE overlap for simulation: ", s, "\n")

    sub <- metrics[metrics$sim == s, ]

    lr_rmse <- sub$rmse[sub$mod_type == "Logistic Regression"]
    rf_rmse <- sub$rmse[sub$mod_type == "Random Forest"]

    ov_input <- list(LR = lr_rmse, RF = rf_rmse)

    ov_est <- overlap(ov_input)$OV
    boot_out <- boot.overlap(ov_input, B = 1000)
    ci <- quantile(as.vector(boot_out$OVboot_dist), probs = c(0.025, 0.975))

    results_overlap <- rbind(
      results_overlap,
      data.frame(
        sim = s,
        overlap_estimate = unname(ov_est),
        overlap_ci_low = unname(ci[1]),
        overlap_ci_high = unname(ci[2])
      )
    )
  }
}

print(results_overlap)

rm(s, sub, lr_rmse, rf_rmse, ov_input, ov_est, boot_out, ci)


# ------------------------------------------------------------------------------------------------------- #

# ============================= #
# GRAPHING THE OVERLAP RESULTS: ####
# ============================= #

sim_order <- c("Linear", "Semi-Linear", "Non-Linear")

model_cols <- c(
  "Logistic Regression" = "#023047",
  "Random Forest" = "#219ebc"
)

# Same x-axis for every panel, rounded out to the nearest 0.05
x_lim <- range(metrics$rmse, na.rm = TRUE)
x_lim <- c(floor(x_lim[1] * 20) / 20, ceiling(x_lim[2] * 20) / 20)

plot_dat <- metrics
plot_dat$sim <- factor(plot_dat$sim, levels = sim_order)

p_overlap <- ggplot(plot_dat, aes(x = rmse, colour = mod_type)) +
  geom_density(linewidth = 1.2, key_glyph = "path") +
  facet_wrap(~sim, nrow = 1) +
  scale_x_continuous(limits = x_lim, breaks = seq(0.1, 0.3, by = 0.1)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_colour_manual(values = model_cols, name = "Model") +
  labs(x = "RMSE", y = "Density") +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    panel.spacing = unit(0.6, "cm"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    axis.line = element_line(linewidth = 0.8),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    plot.margin = margin(5.5, 8, 5.5, 5.5)
  )

p_overlap

ggsave(
  "./Data/Figures/Final_figures/overlap_rmse_plot.png",
  p_overlap,
  width = 15.92,
  height = 8.5,
  units = "cm",
  dpi = 800,
  bg = "white"
)

rm(x_lim, model_cols, plot_dat)


# ======================================================================================================== #
# ======================================================================================================== #

# ================================ #
# PAIRWISE (PER-DATASET) COMPARISON: RMSE ####
# ================================ #

# Pairs LR and RF on the same dataset (sim_mod_id), diff = RF - LR
#   - RMSE: negative diff = RF better

{
  lr_rmse <- metrics[
    metrics$mod_type == "Logistic Regression",
    c("sim", "sim_mod_id", "rmse")
  ]
  rf_rmse <- metrics[
    metrics$mod_type == "Random Forest",
    c("sim", "sim_mod_id", "rmse")
  ]

  names(lr_rmse)[names(lr_rmse) == "rmse"] <- "lr_val"
  names(rf_rmse)[names(rf_rmse) == "rmse"] <- "rf_val"

  rmse_wide <- merge(lr_rmse, rf_rmse, by = c("sim", "sim_mod_id"))

  rmse_wide$diff <- rmse_wide$lr_val - rmse_wide$rf_val
  rmse_wide$rf_better <- rmse_wide$diff > 0
}

pairwise_rmse <- data.frame(
  sim = character(),
  n_datasets = integer(),
  n_rf_better = integer(),
  pct_rf_better = numeric(),
  binom_ci_low = numeric(),
  binom_ci_high = numeric(),
  stringsAsFactors = FALSE
)

for (s in sim_levels) {
  x <- rmse_wide$rf_better[rmse_wide$sim == s]

  n_total <- length(x)
  n_rf <- sum(x)

  # Exact binomial (Clopper-Pearson) CI
  binom_ci <- 100 * binom.test(n_rf, n_total)$conf.int

  pairwise_rmse <- rbind(
    pairwise_rmse,
    data.frame(
      sim = s,
      n_datasets = n_total,
      n_rf_better = n_rf,
      pct_rf_better = round(100 * n_rf / n_total, 1),
      binom_ci_low = round(binom_ci[1], 1),
      binom_ci_high = round(binom_ci[2], 1)
    )
  )
}

cat("\n==== Pairwise comparison: RMSE ====\n")
print(pairwise_rmse, row.names = FALSE)

rm(lr_rmse, rf_rmse, s, x)

# ======================================================================================================== #
# ======================================================================================================== #

# ======================================================= #
# EFFECT SIZES ACROSS LINEARITY LEVELS: CALCULATIONS ####
# ======================================================= #

# Needs the pairwise section to have been run first:
#   rmse_wide with columns sim, diff (RF - LR) and rf_better (TRUE/FALSE).
# Also uses sim_levels from earlier in the script.
#
# Two effect sizes per simulation (RMSE only):
#   1. % of datasets where RF did better, with exact binomial 95% CI
#   2. Median paired difference (RF - LR), with bootstrapped 95% CI

B <- 1000 # number of bootstrap resamples
set.seed(3791)

pct_lab <- "% datasets RF better"
diff_lab <- "Median paired difference"

effect_rows <- list()
i <- 1

for (s in sim_levels) {
  keep <- rmse_wide$sim == s & !is.na(rmse_wide$rf_better)
  x <- rmse_wide$rf_better[keep]
  d <- rmse_wide$diff[keep]

  # --- 1. % RF better + exact binomial CI ---
  n_total <- length(x)
  n_rf <- sum(x)
  binom_ci <- 100 * binom.test(n_rf, n_total)$conf.int

  effect_rows[[i]] <- data.frame(
    sim = s,
    measure = pct_lab,
    n = n_total,
    estimate = 100 * n_rf / n_total,
    ci_low = binom_ci[1],
    ci_high = binom_ci[2]
  )
  i <- i + 1

  # --- 2. Median paired difference + bootstrapped CI ---
  boot_med <- numeric(B)
  for (b in 1:B) {
    boot_med[b] <- median(sample(d, replace = TRUE))
  }
  med_ci <- quantile(boot_med, probs = c(0.025, 0.975))

  effect_rows[[i]] <- data.frame(
    sim = s,
    measure = diff_lab,
    n = n_total,
    estimate = median(d),
    ci_low = unname(med_ci[1]),
    ci_high = unname(med_ci[2])
  )
  i <- i + 1
}

effect_summary <- do.call(rbind, effect_rows)
rownames(effect_summary) <- NULL

# Numbers for the results text / a table
print(effect_summary, digits = 3)

rm(
  effect_rows,
  i,
  s,
  keep,
  x,
  d,
  n_total,
  n_rf,
  binom_ci,
  boot_med,
  b,
  med_ci,
  B,
  pairwise_rmse
)


# ======================================================= #
# EFFECT SIZES ACROSS LINEARITY LEVELS: FIGURE ####
# ======================================================= #

# Uses effect_summary, pct_lab and diff_lab from the calculations section.

effect_plot_df <- effect_summary
# effect_plot_df$metric <- "RMSE\n(negative diff = RF better)" # heading strip
effect_plot_df <- effect_plot_df |>
  mutate(
    sim = dplyr::case_when(
      sim == "Linear" ~ "Linear",
      sim == "Semi-Linear" ~ "Semi-\nLinear",
      sim == "Non-Linear" ~ "Non-\nLinear"
    ),
    sim = factor(sim, levels = c("Linear", "Semi-\nLinear", "Non-\nLinear"))
  )
effect_plot_df$measure <- factor(
  effect_plot_df$measure,
  levels = c(pct_lab, diff_lab)
)

line_col <- "#219ebc" # your green

make_effect_row <- function(df, ref_y, y_lab) {
  ggplot(df, aes(x = sim, y = estimate)) +
    geom_hline(yintercept = ref_y, linetype = "dashed", colour = "grey50") +
    geom_line(aes(group = 1), colour = line_col, linewidth = 0.8) +
    geom_errorbar(
      aes(ymin = ci_low, ymax = ci_high),
      width = 0.15,
      linewidth = 0.8,
      colour = line_col
    ) +
    geom_point(size = 3, colour = line_col) +
    # facet_wrap(~metric, nrow = 1) +
    labs(x = "Simulation", y = y_lab) +
    theme_classic() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(linewidth = 0.6),
      axis.title.x = element_text(size = 12, face = "bold"),
      axis.title.y = element_text(size = 10, face = "bold"),
      axis.text.y = element_text(size = 10, colour = "black"),
      axis.text.x = element_text(size = 10, colour = "black"),
      strip.text = element_text(size = 10, face = "bold", colour = "black"),
      strip.background = element_blank()
    )
}

# A: % datasets RF better
effect_left <- make_effect_row(
  effect_plot_df[effect_plot_df$measure == pct_lab, ],
  ref_y = 50,
  y_lab = pct_lab
)

# B: median paired difference
effect_right <- make_effect_row(
  effect_plot_df[effect_plot_df$measure == diff_lab, ],
  ref_y = 0,
  y_lab = diff_lab
)

effect_plot <- (effect_left | effect_right) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

effect_plot

ggsave(
  "./Data/Figures/Final_figures/effect_size_trend_plot.png",
  effect_plot,
  width = 15.92,
  height = 9,
  units = "cm",
  dpi = 800
)

rm(
  effect_plot_df,
  line_col,
  make_effect_row,
  effect_left,
  effect_right,
  diff_lab,
  pct_lab
)

# ======================================================================================================== #
# ======================================================================================================== #

# ======================================================= #
# RMSE DECOMPOSITION (SB / NU / LC): CALCULATIONS ####
# ======================================================= #

# MSE = SB + NU + LC  (Murphy 1988; Gauch et al. 2003)
#   SB : squared bias          -> whole map shifted up/down
#   NU : non-unity slope       -> map too flat (or too stretched)
#   LC : lack of correlation   -> highs and lows in the wrong places
# Population SDs (divide by n) are used so the three parts add up exactly to MSE.

# Must be the same for the LR and RF fit of a dataset (as in the pairwise section).
# id_col <- "mod_id"

# READ IN THE RAW PROBABILITIES ####
# -------------------------------- #
# Check these file names match yours (only the Linear one is confirmed)
prob_files <- c(
  "Linear" = "./Data/Final_data/Linear_probability_comparison.csv",
  "Semi-Linear" = "./Data/Final_data/Semi_non_linear_probability_comparison.csv",
  "Non-Linear" = "./Data/Final_data/Non_linear_probability_comparison.csv"
)

probs <- data.frame()

for (s in names(prob_files)) {
  tmp <- read.csv(prob_files[[s]])
  tmp$sim <- s
  probs <- rbind(probs, tmp)
}

rm(s, tmp)


# COMPONENTS PER DATASET PER MODEL ####
# ----------------------------------- #
decomp <- probs |>
  tidyr::pivot_longer(
    cols = c(lr_p, rf_p),
    names_to = "mod_type",
    values_to = "pred"
  ) |>
  dplyr::mutate(
    mod_type = dplyr::if_else(
      mod_type == "rf_p",
      "Random Forest",
      "Logistic Regression"
    )
  ) |>
  dplyr::group_by(sim, mod_id, mod_type) |>
  dplyr::summarise(
    mse = mean((pred - true_p)^2),
    bias = mean(pred - true_p), # signed: + = over-predicts
    r = cor(pred, true_p),
    sd_p = sqrt(mean((pred - mean(pred))^2)),
    sd_t = sqrt(mean((true_p - mean(true_p))^2)),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    rmse = sqrt(mse),
    SB = bias^2,
    NU = (sd_p - r * sd_t)^2,
    LC = sd_t^2 * (1 - r^2),
    # Slope of truth on predictions: >1 = too FLAT, <1 = too STRETCHED, 1 = right spread
    slope = r * sd_t / sd_p,
    check = mse - (SB + NU + LC) # should be ~0
  )

decomp$sim <- factor(decomp$sim, levels = sim_order)

cat("Max decomposition error (should be ~0):", max(abs(decomp$check)), "\n")


# SUMMARY TABLE ####
# ---------------- #
# Means add up (mean MSE = mean SB + mean NU + mean LC), so they can be stacked.
decomp_summary <- decomp |>
  dplyr::group_by(sim, mod_type) |>
  dplyr::summarise(
    n = dplyr::n(),
    mse_mean = mean(mse) * 1000,
    mse_sd = sd(mse) * 1000,
    mean_SB = mean(SB) * 1000,
    SB_sd = sd(SB) * 1000,
    mean_NU = mean(NU) * 1000,
    NU_sd = sd(NU) * 1000,
    mean_LC = mean(LC) * 1000,
    LC_sd = sd(LC) * 1000,
    pct_SB = 100 * mean(SB) / mean(mse), # share of the stacked bar
    pct_NU = 100 * mean(NU) / mean(mse),
    pct_LC = 100 * mean(LC) / mean(mse),
    median_slope = median(slope),
    .groups = "drop"
  ) |>
  dplyr::arrange(sim, mod_type)

print(as.data.frame(decomp_summary), digits = 3)


# ======================================================= #
# RMSE DECOMPOSITION: FIGURE ####
# ======================================================= #

# Absolute values: stacked mean MSE per model, one panel per simulation
comp_labels <- c(
  "mean_SB" = "Squared bias (SB)",
  "mean_NU" = "Non-unity slope (NU)",
  "mean_LC" = "Lack of correlation (LC)"
)

decomp_long <- decomp_summary |>
  dplyr::select(sim, mod_type, mean_SB, mean_NU, mean_LC) |>
  tidyr::pivot_longer(
    cols = c(mean_SB, mean_NU, mean_LC),
    names_to = "component",
    values_to = "value"
  ) |>
  dplyr::mutate(
    # rev() puts SB on top of the stack, LC at the bottom
    component = factor(comp_labels[component], levels = rev(comp_labels))
  )

decomp_plot <- ggplot(
  decomp_long,
  aes(x = mod_type, y = value, fill = component)
) +
  geom_col(width = 0.6) +
  facet_wrap(~sim, nrow = 1) +
  scale_fill_manual(
    name = NULL,
    values = c(
      "Squared bias (SB)" = "#023047",
      "Non-unity slope (NU)" = "#219ebc",
      "Lack of correlation (LC)" = "#8ecae6"
    ),
    breaks = unname(comp_labels) # legend in SB, NU, LC order
  ) +
  scale_x_discrete(
    labels = c(
      "Logistic Regression" = "LR",
      "Random Forest" = "RF"
    )
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Model", y = "Mean MSE") +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.6),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 10, colour = "black"),
    axis.text.x = element_text(size = 10, colour = "black"),
    strip.text = element_text(size = 11, face = "bold", colour = "black"),
    strip.background = element_blank()
  )

decomp_plot

ggsave(
  "./Data/Figures/Final_figures/rmse_decomposition_plot.png",
  decomp_plot,
  width = 15.92,
  height = 9,
  units = "cm",
  dpi = 800
)

rm(prob_files, comp_labels, decomp_long, id_col)

# ======================================================================================================== #
# ======================================================================================================== #

# ============================ #
# SUMMARY STATISTICS: TABLE ####
# ============================ #

median_stats <- metrics |>
  dplyr::group_by(sim, mod_type) |>
  dplyr::summarise(
    median_rmse = median(rmse),
    q1_rmse = quantile(rmse, 0.25),
    q3_rmse = quantile(rmse, 0.75),
    median_bias = median(bias),
    q1_bias = quantile(bias, 0.25),
    q3_bias = quantile(bias, 0.75),
    median_cor = median(cor),
    q1_cor = quantile(cor, 0.25),
    q3_cor = quantile(cor, 0.75),
    .groups = "drop"
  )

median_stats


mean_stats <- metrics |>
  dplyr::group_by(sim, mod_type) |>
  dplyr::summarise(
    mean_rmse = mean(rmse),
    sd_rmse = sd(rmse),
    mean_bias = mean(bias),
    sd_bias = sd(bias),
    mean_cor = mean(cor),
    sd_cor = sd(cor),
    .groups = "drop"
  )

mean_stats


mean_stats <- metrics |>
  dplyr::mutate(
    cor_z = atanh(pmin(pmax(cor, -0.999999), 0.999999))
  ) |>
  dplyr::group_by(sim, mod_type) |>
  dplyr::summarise(
    mean_rmse = mean(rmse),
    sd_rmse = sd(rmse),
    mean_bias = mean(bias),
    sd_bias = sd(bias),
    mean_cor = mean(cor), # plain mean, kept for comparison
    sd_cor = sd(cor),
    mean_z = mean(cor_z),
    sd_z = sd(cor_z),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    mean_cor_fz = tanh(mean_z), # Fisher-z mean on the r scale
    cor_lo = tanh(mean_z - sd_z), # back-transformed ±1 SD band
    cor_hi = tanh(mean_z + sd_z),
    cor_diff = mean_cor_fz - mean_cor # how much the choice matters
  ) |>
  dplyr::select(-mean_z, -sd_z)

mean_stats

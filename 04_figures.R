# Results figures and model diagnostics ---------------------------------------
# Open the RStudio project. Run this script after scripts 01–03, or use the
# included CSVs. Type fig3, for example, to inspect a plot before saving it.
library(ggplot2)
library(patchwork)
source("R/ricker.R")

read_result <- function(name) read.csv(file.path("outputs", paste0(name, ".csv")))
days <- read_result("daily")
fits <- read_result("models")
obs <- read_result("observed_fitted")
obs$date <- as.Date(obs$date)
est <- read_result("estimates")
boot <- read_result("bootstrap")
loo <- read_result("leave_one_out")

trees <- sort(unique(days$tree))
species <- c("larch", "spruce")
tree_species <- days$species[match(trees, days$tree)]
tree_labels <- setNames(paste(tools::toTitleCase(tree_species), trees), trees)
tree_col <- setNames(c("#A04C21", "#C47832", "#806699", "#2F677D", "#53898A", "#526F56"), trees)
year_col <- c("2012" = "#0476AA", "2013" = "#CF6109", "2014" = "#895C96", "2015" = "#927600")
teal <- "#205B60"
orange <- "#AD4C25"
wet_dry <- c("10%" = orange, "16%" = "#23718A", "All days" = teal)
flux_label <- expression(
  "Daily mean sap flux density" ~ (cm^3 ~ cm^{
    -2
  } ~ h^{
    -1
  })
)
vpd_label <- "Daily mean VPD (kPa)"
water_label <- "Shallow soil moisture at 10 cm (%)"
paper_theme <- theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0)
  )

# Figure 1 | Observed daily sap flux and atmospheric demand --------------------
# The invisible points give trees of the same species identical vertical limits.
species_limits <- aggregate(flux ~ species, days, max)
tree_limits <- merge(unique(days[c("tree", "species")]), species_limits)
fig1 <- ggplot(days, aes(vpd, flux)) +
  geom_blank(data = tree_limits, aes(x = 0, y = flux)) +
  geom_point(aes(colour = moisture), alpha = .65, size = 1) +
  facet_wrap(~tree, scales = "free_y", ncol = 3, labeller = labeller(tree = tree_labels)) +
  scale_colour_viridis_c(name = water_label, option = "C") +
  expand_limits(y = 0) +
  labs(x = vpd_label, y = flux_label) +
  paper_theme

# Figure 2 | Flux across the moisture gradient at 1 kPa ------------------------
grid <- expand.grid(
  tree = trees,
  moisture = seq(min(days$moisture), max(days$moisture), length.out = 120),
  stringsAsFactors = FALSE
)
grid$species <- ifelse(substr(grid$tree, 1, 1) == "L", "larch", "spruce")
grid$vpd <- 1
moisture_curves <- do.call(
  rbind,
  lapply(1:6, function(m) {
    data.frame(
      grid,
      model = paste("Model", m),
      fit = predict_flux(grid, unlist(fits[fits$model == m, ]))
    )
  })
)
fig2 <- ggplot(moisture_curves, aes(moisture, fit, colour = tree)) +
  geom_point(data = subset(days, abs(vpd - 1) <= .1), aes(y = flux), size = .8, alpha = .35) +
  geom_line(linewidth = .7) +
  facet_grid(
    species ~ model,
    scales = "free_y",
    labeller = labeller(species = tools::toTitleCase)
  ) +
  scale_colour_manual(name = "Tree", values = tree_col) +
  expand_limits(y = 0) +
  labs(x = water_label, y = flux_label) +
  paper_theme

# Figures 3–5 | Shared interval layout -----------------------------------------
# Teal = full-data estimate. The open year symbols show what happens when one
# summer is withheld. Fig. 5 uses that summer's actual out-of-sample error.
interval_plot <- function(rows, figure, xlab, observed = NULL) {
  rows$row <- rev(seq_len(nrow(rows)))
  omitted <- do.call(
    rbind,
    lapply(seq_len(nrow(rows)), function(i) {
      fold <- loo[loo$model == rows$model[i], ]
      data.frame(
        year = factor(fold$year, levels = names(year_col)),
        row = rows$row[i] +
          seq(-.16, .16, length.out = length(year_col))[match(fold$year, names(year_col))],
        value = if (figure == 5) fold$rmse_holdout else fold[[rows$term[i]]]
      )
    })
  )
  ticks <- rows$row
  labels <- rows$label
  fmt <- if (figure == 5) "%.3f" else "%.2f"
  p <- ggplot(rows, aes(estimate, row)) +
    geom_segment(aes(x = lower, xend = upper, yend = row), colour = teal, linewidth = .85) +
    geom_point(colour = teal, size = 2.8) +
    geom_point(
      data = omitted,
      aes(value, row, colour = year),
      shape = 21,
      fill = "white",
      size = 2.1
    ) +
    geom_text(aes(x = lower, label = sprintf(fmt, lower)), nudge_y = .27, hjust = 1.1, size = 3) +
    geom_text(
      aes(label = sprintf(fmt, estimate)),
      nudge_y = .48,
      colour = teal,
      fontface = "bold",
      size = 3.1
    ) +
    geom_text(aes(x = upper, label = sprintf(fmt, upper)), nudge_y = .27, hjust = -.1, size = 3) +
    scale_colour_manual(values = year_col) +
    scale_x_continuous(expand = expansion(mult = .12))
  if (length(observed)) {
    strip <- data.frame(value = as.numeric(observed), row = max(ticks) + .95)
    p <- p +
      geom_point(
        data = strip,
        aes(value, row),
        size = .9,
        alpha = .30,
        colour = "grey45",
        position = position_jitter(width = 0, height = .05, seed = 3)
      )
    ticks <- c(ticks, strip$row[1])
    labels <- c(labels, "Observed dates")
  }
  p +
    scale_y_continuous(breaks = ticks, labels = labels, expand = expansion(add = c(.36, .67))) +
    labs(x = xlab, y = NULL, colour = "Summer omitted") +
    paper_theme +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(colour = "grey93", linewidth = .3)
    )
}

# Figure 3 | Shallow soil-moisture breakpoints --------------------------------
# Model one has no breakpoint. In model two the one estimate applies to both species.
breaks <- subset(est, term %in% c("theta_larch", "theta_spruce") & model >= 2)
breaks <- subset(breaks, !(model == 2 & term == "theta_spruce"))
species_label <- ifelse(breaks$term == "theta_larch", "Larch", "Spruce")
breaks$label <- paste("Model", breaks$model, ifelse(breaks$model == 2, "Shared", species_label))
breaks <- breaks[order(breaks$model, breaks$term), ]
daily_moisture <- tapply(days$moisture, days$date, median)
fig3 <- interval_plot(breaks, 3, "Soil moisture at 10 cm (%)", daily_moisture)

# Figure 4 | VPD at peak sap flux ---------------------------------------------
# Only models four and five fit a separate peak for each species.
peaks <- subset(est, term %in% c("peak_larch", "peak_spruce"))
peaks <- subset(peaks, term == "peak_larch" | model %in% c(4, 5))
species_label <- ifelse(peaks$term == "peak_larch", "Larch", "Spruce")
peaks$label <- paste(
  "Model",
  peaks$model,
  ifelse(peaks$model %in% c(4, 5), species_label, "Shared")
)
peaks <- peaks[order(peaks$model, peaks$term), ]
daily_vpd <- tapply(days$vpd, days$date, median)
fig4 <- interval_plot(peaks, 4, "Daily mean VPD at peak sap flux (kPa)", daily_vpd)

# Figure 5 | Environmental RMSE ------------------------------------------------
# Filled points and intervals use the full fit. Open circles score withheld summers.
rmse <- subset(est, term == "rmse_full")
delta_aic <- fits$delta_AIC[match(rmse$model, fits$model)]
rmse$label <- sprintf("Model %d (%.1f)", rmse$model, delta_aic)
fig5 <- interval_plot(rmse, 5, "Environmental RMSE on the log(1 + sap flux) scale") +
  labs(y = expression("Model" ~ (Delta * AIC)), colour = "Summer held out")

# Figure 6 | Fitted responses at 10% and 16% moisture ----------------------
# Model three gives fitted medians at two shallow soil-moisture levels.
# Predict from each paired set of refitted coefficients to obtain pointwise percentile bands.
grid <- expand.grid(
  vpd = seq(min(days$vpd), max(days$vpd), length.out = 90),
  moisture = c(10, 16),
  tree = trees,
  stringsAsFactors = FALSE
)
grid$species <- ifelse(substr(grid$tree, 1, 1) == "L", "larch", "spruce")
b3 <- subset(boot, model == 3)
grid$fit <- predict_flux(grid, unlist(fits[fits$model == 3, ]))
curves <- vapply(
  seq_len(nrow(b3)),
  function(i) predict_flux(grid, unlist(b3[i, ])),
  numeric(nrow(grid))
)
grid$lower <- apply(curves, 1, quantile, .025)
grid$upper <- apply(curves, 1, quantile, .975)
figure6_curves <- grid # Original numeric values for the CSV used by collaborators.

# The same layers draw Figure 6 and the six model pages in the diagnostic PDF.
response_plot <- function(curves, limits = NULL) {
  curves$condition <- ifelse(is.na(curves$moisture), "All days", paste0(curves$moisture, "%"))
  p <- ggplot(curves, aes(vpd, fit)) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = condition), alpha = .20, colour = NA) +
    geom_point(data = days, aes(vpd, flux), colour = "grey35", alpha = .28, size = .85) +
    geom_line(aes(colour = condition), linewidth = .9) +
    facet_wrap(~tree, ncol = 3, scales = "free_y", labeller = labeller(tree = tree_labels)) +
    scale_fill_manual("Soil moisture", values = wet_dry) +
    scale_colour_manual("Soil moisture", values = wet_dry) +
    expand_limits(y = 0) +
    labs(x = vpd_label, y = flux_label) +
    paper_theme
  if (!is.null(limits)) {
    p <- p + geom_blank(data = limits, aes(x = 0, y = high))
  }
  p
}
fig6 <- response_plot(figure6_curves)

# Figure 7 | Temporal correlation in model errors --------------------------
# Correlate errors from the same tree for observations exactly k calendar days apart.
# Center and scale each tree's standardized errors before pooling matched pairs within species.
# Date matching avoids treating adjacent records separated by missing dates as consecutive days.
acf_rows <- list()
for (m in c(4, 5)) {
  for (sp in species) {
    d <- obs[obs$model == m & obs$species == sp, ]
    d$z <- ave(d$innovation_std, d$tree, FUN = function(x) as.numeric(scale(x)))
    key <- paste(d$tree, d$date)
    for (lag in 1:14) {
      previous <- match(paste(d$tree, d$date - lag), key)
      keep <- !is.na(previous)
      r <- cor(d$z[keep], d$z[previous[keep]])
      acf_rows[[length(acf_rows) + 1]] <- data.frame(
        model = m,
        species = sp,
        lag = lag,
        pairs = sum(keep),
        correlation = r
      )
    }
  }
}
correlation <- do.call(rbind, acf_rows)
lag_plot <- correlation
lag_plot$error <- ifelse(
  lag_plot$model == 4,
  "Model four residuals",
  "Model five standardized innovations"
)
lag_plot$error <- factor(
  lag_plot$error,
  levels = c("Model four residuals", "Model five standardized innovations")
)
fig7 <- ggplot(lag_plot, aes(lag, correlation, colour = error, linetype = error)) +
  geom_hline(yintercept = 0, colour = "grey65") +
  geom_line(linewidth = .9) +
  geom_point(size = 2) +
  facet_wrap(~species, labeller = labeller(species = tools::toTitleCase)) +
  scale_colour_manual(NULL, values = c(orange, teal)) +
  scale_linetype_manual(NULL, values = c("solid", "dashed")) +
  scale_x_continuous(breaks = c(1, 3, 5, 7, 9, 11, 14)) +
  labs(x = "Calendar lag (days)", y = "Within-tree error correlation") +
  paper_theme

# Absolute fit | Observations and binned means on the fitting scale -------------
fit_check <- subset(obs, model %in% c(1, 2, 5))
fit_check$pred <- log1p(fit_check$fitted_flux)
fit_check$bin <- ave(fit_check$pred, fit_check$model, fit_check$species, FUN = function(x) {
  ceiling(10 * rank(x, ties.method = "first") / length(x))
})
rank_means <- aggregate(cbind(pred, y) ~ species + model + bin, fit_check, mean)
# The gallery groups predictions by the empirical deciles within each model and species.
fit_check$decile <- ave(fit_check$pred, fit_check$model, fit_check$species, FUN = function(x) {
  cut(x, unique(quantile(x, seq(0, 1, .1))), include.lowest = TRUE, labels = FALSE)
})
bin_means <- aggregate(cbind(pred, y) ~ species + model + decile, fit_check, mean)
calibration <- ggplot(fit_check, aes(pred, y)) +
  geom_point(alpha = .15, size = .85) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_point(data = bin_means, colour = teal, size = 2) +
  coord_equal() +
  labs(x = "Predicted log(1 + flux)", y = "Observed log(1 + flux)") +
  paper_theme
fig_absolute <- ggplot(subset(fit_check, model == 5), aes(pred, y)) +
  geom_point(alpha = .15, size = .85) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_point(data = subset(rank_means, model == 5), colour = teal, size = 2) +
  facet_wrap(~species, labeller = labeller(species = tools::toTitleCase)) +
  coord_equal() +
  labs(title = "Model five", x = "Predicted log(1 + flux)", y = "Observed log(1 + flux)") +
  paper_theme

# Diagnostic gallery A–E | Contrasts, prediction, calibration and simulation ----
paired <- read_result("paired_rmse")
recovery <- read_result("recovery_draws")
null <- read_result("null_simulations")
tests <- read_result("moisture_tests")

contrast_plot <- function(x, labels, title, units, zero = TRUE) {
  x$label <- factor(labels, levels = rev(unique(labels)))
  p <- ggplot(x, aes(estimate, label)) +
    geom_segment(aes(x = lower, xend = upper, yend = label), colour = teal, linewidth = .9) +
    geom_point(colour = teal, size = 2.6) +
    labs(title = title, x = units, y = NULL) +
    paper_theme
  if (zero) {
    p <- p + geom_vline(xintercept = 0, colour = "grey55", linetype = 2)
  }
  p
}
bp_diff <- subset(est, term == "breakpoint_difference" & model >= 3)
dry_diff <- subset(est, term == "decline_difference" & model >= 2)
peak_diff <- subset(est, term == "peak_difference" & model %in% c(4, 5))
gallery_a <- wrap_plots(
  contrast_plot(
    bp_diff,
    paste("Model", bp_diff$model),
    "Drying breakpoint",
    "Spruce minus larch (pp)"
  ),
  contrast_plot(
    dry_diff,
    paste("Model", dry_diff$model),
    "Decline per point of drying",
    "Larch minus spruce (pp)"
  ),
  contrast_plot(peak_diff, paste("Model", peak_diff$model), "Peak VPD", "Spruce minus larch (kPa)"),
  nrow = 1
) +
  plot_annotation(
    title = "A   Species differences",
    caption = "Bars show paired 95% block-bootstrap intervals. pp = percentage points."
  )

pooled <- subset(est, term == "rmse_holdout_pooled")
paired$estimate <- paired$delta_rmse
gallery_b <- wrap_plots(
  contrast_plot(
    pooled,
    paste("Model", pooled$model),
    "Prediction in withheld summers",
    "Pooled RMSE on log(1 + flux)",
    FALSE
  ),
  contrast_plot(
    paired,
    paste(paired$second, "vs", paired$first),
    "Change in prediction error",
    "RMSE difference"
  )
) +
  plot_annotation(
    title = "B   Predicting another summer",
    caption = "Negative differences favor the first model named on the axis. Intervals condition on the four trained folds."
  )
gallery_c <- calibration +
  geom_line(data = bin_means, colour = teal) +
  facet_grid(
    species ~ model,
    labeller = labeller(model = function(x) paste("Model", x), species = tools::toTitleCase)
  ) +
  labs(
    title = "C   Observed and fitted sap flux",
    caption = "Teal points are means within tenths of the fitted predictions."
  )

recovery_long <- rbind(
  data.frame(
    simulation = recovery$simulation,
    term = "Breakpoint difference (pp)",
    value = recovery$theta_spruce - recovery$theta_larch,
    truth = 4
  ),
  data.frame(
    simulation = recovery$simulation,
    term = "Peak VPD difference (kPa)",
    value = 1 / recovery$b_spruce - 1 / recovery$b_larch,
    truth = .35
  ),
  data.frame(
    simulation = recovery$simulation,
    term = "One-day residual correlation",
    value = recovery$rho,
    truth = .7
  )
)
gallery_d <- ggplot(recovery_long, aes(simulation, value)) +
  geom_point(colour = teal) +
  geom_hline(
    data = unique(recovery_long[c("term", "truth")]),
    aes(yintercept = truth),
    colour = orange,
    linetype = 2
  ) +
  facet_wrap(~term, scales = "free_y") +
  labs(
    title = "D   Recovery of known model five parameters",
    x = "Simulated dataset",
    y = "Fitted estimate",
    caption = "Dashed lines show the generating values. Differences are spruce minus larch."
  ) +
  paper_theme

null$test <- paste("Model", null$reduced, "vs", null$larger)
tests$test <- paste("Model", tests$reduced, "vs", tests$larger)
tests$note <- sprintf(
  "Observed LR %.1f\n%d of %d as large",
  tests$LR,
  tests$n_exceed,
  tests$n_simulated
)
gallery_e <- ggplot(null, aes(LR)) +
  geom_histogram(bins = 16, fill = "#91B4B6", colour = "white") +
  geom_text(
    data = tests,
    aes(x = Inf, y = Inf, label = note),
    inherit.aes = FALSE,
    hjust = 1.08,
    vjust = 1.3
  ) +
  facet_wrap(~test, scales = "free") +
  labs(
    title = "E   Likelihood gains under the simpler model",
    x = "Simulated likelihood-ratio statistic",
    y = "Datasets"
  ) +
  paper_theme

# Diagnostic gallery F | Fitted response curves for all six models --------------
# Compute pointwise limits for each tree. Its vertical range is the same on all six pages.
all_curves <- list()
for (m in 1:6) {
  grid <- expand.grid(
    vpd = seq(.02, max(days$vpd), length.out = 90),
    moisture = if (m == 1) 10 else c(10, 16),
    tree = trees,
    stringsAsFactors = FALSE
  )
  grid$species <- ifelse(substr(grid$tree, 1, 1) == "L", "larch", "spruce")
  draw <- boot[boot$model == m, ]
  pred <- vapply(
    seq_len(nrow(draw)),
    function(k) predict_flux(grid, unlist(draw[k, ])),
    numeric(nrow(grid))
  )
  grid$lower <- apply(pred, 1, quantile, .025)
  grid$upper <- apply(pred, 1, quantile, .975)
  grid$fit <- predict_flux(grid, unlist(fits[fits$model == m, ]))
  if (m == 1) {
    grid$moisture <- NA_real_
  }
  all_curves[[m]] <- grid
}
curve_data <- do.call(rbind, all_curves)
curve_data$high <- pmax(curve_data$upper, curve_data$fit)
curve_limits <- aggregate(high ~ tree, curve_data, max)
model_pages <- lapply(1:6, function(m) {
  response_plot(all_curves[[m]], curve_limits) +
    labs(
      title = paste("Model", m),
      caption = "Gray points show all retained tree-days. Bands show pointwise 95% block-bootstrap intervals."
    )
})

# Breakpoint recovery | Simulated and field curves on matched dates ------------
example <- read_result("recovery_example")
params <- read_result("recovery_summary")
truth <- setNames(params$truth, params$term)
first_fit <- unlist(recovery[1, ])
field_fit <- unlist(fits[fits$model == 5, ])
slice <- subset(example, tree %in% c("L1", "S1") & abs(vpd - 1) <= .2)
points_data <- rbind(
  transform(slice, dataset = "Simulated", value = simulated_flux),
  transform(slice, dataset = "Field", value = flux)
)
curve_list <- list()
for (tree_id in c("L1", "S1")) {
  d <- subset(slice, tree == tree_id)
  g <- data.frame(
    tree = tree_id,
    species = d$species[1],
    vpd = 1,
    moisture = seq(min(d$moisture), max(d$moisture), length.out = 400)
  )
  for (which_fit in c("Planted", "Recovered", "Field fit")) {
    p <- switch(which_fit, Planted = truth, Recovered = first_fit, "Field fit" = field_fit)
    curve_list[[length(curve_list) + 1]] <- data.frame(
      g,
      line = which_fit,
      dataset = if (which_fit == "Field fit") "Field" else "Simulated",
      theta = unname(p[paste0("theta_", g$species[1])]),
      value = predict_flux(g, p)
    )
  }
}
comparison_curves <- do.call(rbind, curve_list)
break_lines <- unique(comparison_curves[c("dataset", "tree", "line", "theta")])
break_lines$label <- sprintf("%s %.2f%%", break_lines$line, break_lines$theta)
recovery_panels <- list()
for (set in c("Simulated", "Field")) {
  for (id in c("L1", "S1")) {
    x <- subset(points_data, dataset == set & tree == id)
    lines <- subset(comparison_curves, dataset == set & tree == id)
    bp <- subset(break_lines, dataset == set & tree == id)
    lim <- range(
      0,
      points_data$value[points_data$tree == id],
      comparison_curves$value[comparison_curves$tree == id]
    )
    recovery_panels[[length(recovery_panels) + 1]] <- ggplot(x, aes(moisture, value)) +
      geom_point(alpha = .3, size = 1) +
      geom_line(data = lines, aes(colour = line, linetype = line), linewidth = .9) +
      geom_vline(data = bp, aes(xintercept = theta, colour = line, linetype = line)) +
      scale_colour_manual(
        values = c(Planted = orange, Recovered = teal, "Field fit" = teal),
        guide = "none"
      ) +
      scale_linetype_manual(
        values = c(Planted = "dashed", Recovered = "solid", "Field fit" = "solid"),
        guide = "none"
      ) +
      coord_cartesian(ylim = lim) +
      labs(
        title = paste(set, id),
        subtitle = paste(bp$label, collapse = "    "),
        x = water_label,
        y = flux_label
      ) +
      paper_theme
  }
}
recovery1 <- wrap_plots(recovery_panels, ncol = 2) +
  plot_annotation(
    title = "Recovery of the change in slope",
    caption = "Points show days at 0.8–1.2 kPa. Curves use 1 kPa. Orange dashed lines show the planted response. Teal lines show fits."
  )

# Recovery errors and sensitivity of field estimates ---------------------------
errors <- rbind(
  data.frame(
    simulation = recovery$simulation,
    group = "Larch (11%)",
    error = recovery$theta_larch - 11
  ),
  data.frame(
    simulation = recovery$simulation,
    group = "Spruce (15%)",
    error = recovery$theta_spruce - 15
  )
)
stats_by_species <- do.call(
  rbind,
  lapply(split(errors, errors$group), function(x) {
    planted <- if (x$group[1] == "Larch (11%)") 11 else 15
    data.frame(
      group = x$group[1],
      label = sprintf(
        "Median %.2f%%   |   RMSE %.2f pp",
        planted + median(x$error),
        sqrt(mean(x$error^2))
      )
    )
  })
)
recovery2 <- ggplot(errors, aes(simulation, error)) +
  geom_hline(yintercept = 0, colour = orange, linetype = 2) +
  geom_segment(aes(xend = simulation, y = 0, yend = error), colour = teal, alpha = .4) +
  geom_point(colour = teal) +
  geom_text(
    data = stats_by_species,
    aes(x = 10.5, y = Inf, label = label),
    inherit.aes = FALSE,
    vjust = 1.4,
    size = 3.5
  ) +
  facet_wrap(~group) +
  expand_limits(y = c(-.6, .65)) +
  labs(
    title = "Recovery of species breakpoints",
    x = "Simulated dataset",
    y = "Estimated minus known breakpoint (percentage points)"
  ) +
  paper_theme

boot5 <- subset(boot, model == 5)
fold5 <- subset(loo, model == 5)
field_points <- rbind(
  data.frame(sp = "Larch", value = boot5$theta_larch),
  data.frame(sp = "Spruce", value = boot5$theta_spruce)
)
field_folds <- rbind(
  data.frame(sp = "Larch", year = fold5$year, value = fold5$theta_larch),
  data.frame(sp = "Spruce", year = fold5$year, value = fold5$theta_spruce)
)
field_folds$row <- .8 + .16 * (field_folds$year - min(field_folds$year))
field_interval <- subset(est, model == 5 & term %in% c("theta_larch", "theta_spruce"))
field_interval$sp <- ifelse(field_interval$term == "theta_larch", "Larch", "Spruce")
recovery3 <- ggplot() +
  geom_point(
    data = field_points,
    aes(value, 2),
    position = position_jitter(width = 0, height = .10, seed = 417),
    alpha = .2
  ) +
  geom_segment(
    data = field_interval,
    aes(x = lower, xend = upper, y = 2, yend = 2),
    colour = teal,
    linewidth = 1
  ) +
  geom_point(data = field_interval, aes(estimate, 2), colour = teal, size = 3) +
  geom_text(
    data = field_interval,
    aes(estimate, 2.29, label = sprintf("%.2f%% (%.2f–%.2f%%)", estimate, lower, upper)),
    colour = teal
  ) +
  geom_point(data = field_folds, aes(value, row), shape = 1, colour = orange) +
  geom_text(data = field_folds, aes(value, row, label = year), hjust = -.25, size = 3.3) +
  facet_wrap(~sp, ncol = 1) +
  scale_y_continuous(
    breaks = c(1, 2),
    labels = c("Omit summer", "Bootstrap"),
    limits = c(.6, 2.48)
  ) +
  scale_x_continuous(expand = expansion(mult = c(.10, .20))) +
  labs(title = "Field breakpoints under resampling", x = water_label, y = NULL) +
  paper_theme

# Single-tree recovery | One fitted example and all 100 estimated thresholds ----
single <- read_result("tree_recovery")
s2 <- subset(example, tree == "S2")
water <- seq(min(s2$moisture), max(s2$moisture), length.out = 300)
one <- single[1, ]
s2_curves <- rbind(
  data.frame(
    moisture = water,
    line = "Generating",
    theta = 13,
    value = 29 * exp(-.21 * pmax(13 - water, 0) - 1 / 1.4)
  ),
  data.frame(
    moisture = water,
    line = "Fitted",
    theta = one$theta,
    value = exp(one$log_a + one$alpha * pmax(one$theta - water, 0) - one$b)
  )
)
s2_curve <- ggplot(s2_curves, aes(moisture, value, colour = line, linetype = line)) +
  geom_line(linewidth = 1) +
  geom_vline(
    data = unique(s2_curves[c("line", "theta")]),
    aes(xintercept = theta, colour = line, linetype = line)
  ) +
  scale_colour_manual(NULL, values = c(Fitted = teal, Generating = orange)) +
  scale_linetype_manual(NULL, values = c(Fitted = "solid", Generating = "dashed")) +
  labs(
    title = "First simulated dataset",
    x = water_label,
    y = expression(
      "Median sap flux density at 1 kPa" ~ (cm^3 ~ cm^{
        -2
      } ~ h^{
        -1
      })
    )
  ) +
  paper_theme
s2_hist <- ggplot(single, aes(theta)) +
  geom_histogram(bins = 14, fill = "#91B4B6", colour = "white") +
  geom_vline(xintercept = 13, colour = orange, linetype = 2) +
  labs(title = "100 simulated datasets", x = "Recovered breakpoint (% moisture)", y = "Datasets") +
  paper_theme
recovery4 <- s2_curve +
  s2_hist +
  plot_annotation(title = "Hypothetical spruce with a 13% moisture breakpoint")

# Field diagnostic | Same-date errors among trees --------------------------
# Check whether trees have correlated standardized innovations on shared dates.
field_innov <- subset(obs, model == 5, select = c(date, tree, innovation_std))
wide <- reshape(field_innov, direction = "wide", idvar = "date", timevar = "tree")
pairs <- combn(names(wide)[-1], 2)
pair_stats <- lapply(seq_len(ncol(pairs)), function(i) {
  cols <- pairs[, i]
  values <- na.omit(wide[cols])
  data.frame(
    tree1 = sub("innovation_std.", "", cols[1], fixed = TRUE),
    tree2 = sub("innovation_std.", "", cols[2], fixed = TRUE),
    paired_dates = nrow(values),
    correlation = cor(values[[1]], values[[2]])
  )
})
same_date <- do.call(rbind, pair_stats)

# Figure S1 | Breakpoint recovery across the two simulation designs -------------
all_errors <- rbind(
  errors,
  data.frame(simulation = single$simulation, group = "Single spruce (13%)", error = single$error_pp)
)
all_errors$group <- factor(
  all_errors$group,
  levels = c("Single spruce (13%)", "Spruce (15%)", "Larch (11%)")
)
figS1 <- ggplot(all_errors, aes(error, group)) +
  geom_vline(xintercept = 0, colour = "grey50", linetype = 2) +
  geom_point(
    aes(shape = "Simulated dataset"),
    position = position_jitter(width = 0, height = .15, seed = 431),
    alpha = .55,
    colour = teal
  ) +
  stat_summary(
    aes(shape = "Median"),
    fun = median,
    geom = "point",
    orientation = "y",
    fill = "white",
    size = 3
  ) +
  scale_shape_manual(NULL, values = c("Simulated dataset" = 16, "Median" = 23)) +
  labs(x = "Estimated minus known breakpoint (percentage points)", y = NULL) +
  paper_theme

# Save all manuscript figures, galleries and plotting tables --------------------
# Change the size or DPI here. All plot objects above are available in RStudio.
figure_dir <- file.path("outputs", "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave("figure_1.png", fig1, path = figure_dir, width = 10, height = 6.9, dpi = 300, bg = "white")
ggsave("figure_2.png", fig2, path = figure_dir, width = 10, height = 7, dpi = 300, bg = "white")
ggsave("figure_3.png", fig3, path = figure_dir, width = 10, height = 9.3, dpi = 300, bg = "white")
ggsave("figure_4.png", fig4, path = figure_dir, width = 10, height = 7.6, dpi = 300, bg = "white")
ggsave("figure_5.png", fig5, path = figure_dir, width = 10, height = 7.6, dpi = 300, bg = "white")
ggsave("figure_6.png", fig6, path = figure_dir, width = 10, height = 6.7, dpi = 300, bg = "white")
ggsave("figure_7.png", fig7, path = figure_dir, width = 10, height = 5.1, dpi = 300, bg = "white")
ggsave("observed_vs_fitted.png", fig_absolute, path = figure_dir, width = 10, height = 5.4, dpi = 300, bg = "white")
ggsave("breakpoint_recovery_summary.png", figS1, path = figure_dir, width = 10, height = 4.7, dpi = 300, bg = "white")

# Print each ggplot or patchwork to its own page in the two PDFs.
diagnostics <- c(list(gallery_a, gallery_b, gallery_c, gallery_d, gallery_e), model_pages)
cairo_pdf(file.path(figure_dir, "model_diagnostics.pdf"), width = 11, height = 7, onefile = TRUE)
for (p in diagnostics) print(p)
dev.off()

cairo_pdf(file.path(figure_dir, "breakpoint_recovery.pdf"), width = 11, height = 8, onefile = TRUE)
for (p in list(recovery1, recovery2, recovery3, recovery4)) print(p)
dev.off()

write.csv(figure6_curves, "outputs/figure6_curves.csv", row.names = FALSE)
write.csv(correlation, "outputs/lag_correlations.csv", row.names = FALSE)
write.csv(same_date, "outputs/same_date_innovations.csv", row.names = FALSE)

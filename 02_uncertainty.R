# Model comparison and uncertainty
# Run from the repository folder after 01_models.R.
# Resample calendar dates within summers. All trees measured on a date travel together.

# Read the full-data fits and set the resampling design --------------------
source("R/ricker.R")
days <- read_days()
models <- read.csv("outputs/models.csv")
years <- sort(unique(days$year))
n_boot <- 199L
block_days <- 14L
set.seed(241120)

# Calculate breakpoints, drying effects and peak VPD -----------------------
# Translate fitted coefficients into the ecological quantities used in the paper.
summarize_fit <- function(d, par) {
  peak <- 1 / par[c("b_larch", "b_spruce")] # kPa at peak sap flux
  decline <- -100 * expm1(par[c("alpha_larch", "alpha_spruce")])
  rmse <- sqrt(mean((d$y - log1p(predict_flux(d, par)))^2))
  c(
    par,
    peak_larch = unname(peak[1]),
    peak_spruce = unname(peak[2]),
    peak_difference = unname(peak[2] - peak[1]), # spruce minus larch, kPa
    breakpoint_difference = unname(par["theta_spruce"] - par["theta_larch"]),
    decline_larch = unname(decline[1]),
    decline_spruce = unname(decline[2]),
    decline_difference = unname(decline[1] - decline[2]), # larch minus spruce, % points
    rmse_full = rmse
  )
}

# Use the full-data solutions as starting values. Every refit estimates its own parameters.
parameter_names <- c(
  paste0("a_", levels(days$tree)),
  "b_larch",
  "b_spruce",
  "theta_larch",
  "theta_spruce",
  "alpha_larch",
  "alpha_spruce",
  "rho",
  "sigma_larch",
  "sigma_spruce"
)
starts <- lapply(1:6, function(m) unlist(models[models$model == m, parameter_names]))
observed <- lapply(starts, function(par) summarize_fit(days, par))

# Predict each summer from the other three ---------------------------------
# Withhold one summer for all trees and fit each model to the three remaining summers.
# Environmental predictions depend only on the fitted response and that day's predictors.
folds <- list()
cv_error <- matrix(NA_real_, nrow(days), 6)
for (yr in years) {
  test <- days$year == yr
  for (m in 1:6) {
    # Fit from training data alone; even the starting values exclude the withheld year.
    fit <- fit_model(days[!test, ], m)
    pred <- predict_flux(days[test, ], fit$par)
    cv_error[test, m] <- (days$y[test] - log1p(pred))^2
    folds[[length(folds) + 1L]] <- data.frame(
      year = yr,
      model = m,
      as.list(summarize_fit(days[!test, ], fit$par)),
      rmse_holdout = sqrt(mean(cv_error[test, m]))
    )
  }
}
write.csv(do.call(rbind, folds), "outputs/leave_one_out.csv", row.names = FALSE)
cv_rmse <- sqrt(colMeans(cv_error)) # pool predictions before taking the square root

# Sample 14-day calendar blocks within each summer -------------------------
# Sample from calendar days, including dates without usable tree-days. Trim the last
# block to retain each original summer's length. A wrap starts a new AR sequence.
calendars <- lapply(years, function(yr) {
  seq(as.Date(paste0(yr, "-06-01")), as.Date(paste0(yr, "-09-30")), by = "day")
})
blocks <- vector("list", n_boot)
for (b in seq_len(n_boot)) {
  sampled <- lapply(calendars, function(dates) {
    n <- length(dates)
    start <- sample.int(n, ceiling(n / block_days), replace = TRUE)
    offset <- rep(0:(block_days - 1L), length(start))
    position <- (rep(start - 1L, each = block_days) + offset) %% n + 1L
    i <- seq_len(n)
    data.frame(date = dates[position[i]], new_block = offset[i] == 0L | position[i] == 1L)
  })
  plan <- do.call(rbind, sampled)
  plan$block <- cumsum(plan$new_block) # break at each join, wrap, and new summer
  blocks[[b]] <- plan[c("date", "block")]
}
days$row_id <- seq_len(nrow(days))
days$block <- NULL # reassign sequences for the bootstrap data

# Refit all six models to the same sampled dates ---------------------------
# Draw calendar plans before computing fits so results do not depend on the worker count.
# On Unix, SAP_WORKERS=4 Rscript 02_uncertainty.R runs four replicates at a time.
one_bootstrap <- function(b) {
  sample_days <- merge(blocks[[b]], days, by = "date", sort = FALSE)
  results <- vector("list", 6)
  # Fit the shared-peak AR model first. A separate peak must fit at least as well.
  for (m in c(1:4, 6, 5)) {
    fit <- fit_model(sample_days, m, starts[[m]])
    if (m == 6) {
      shared <- fit
    }
    if (m == 5 && fit$nll > shared$nll + 1e-5) {
      fit <- fit_model(sample_days, 5, shared$par)
    }
    # Score the refit on the same resampled series for its full-fit RMSE interval.
    # For held-out RMSE, resample the stored test predictions as paired blocks.
    # This interval describes uncertainty in the score conditional on the four trained folds.
    held_out <- sqrt(mean(cv_error[sample_days$row_id, m]))
    results[[m]] <- data.frame(
      replicate = b,
      model = m,
      as.list(summarize_fit(sample_days, fit$par)),
      rmse_holdout_pooled = held_out,
      nll = fit$nll
    )
  }
  do.call(rbind, results)
}
workers <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("SAP_WORKERS", "1"))
draws <- parallel::mclapply(seq_len(n_boot), one_bootstrap, mc.cores = workers)
if (!all(vapply(draws, is.data.frame, logical(1)))) {
  stop("Bootstrap failed; inspect the fit error before reporting intervals.")
}
draws <- do.call(rbind, draws)
write.csv(draws, "outputs/bootstrap.csv", row.names = FALSE)

# Summarize 95% bootstrap intervals ----------------------------------------
# Calculate percentile intervals from the corresponding column of paired model refits.
summaries <- list()
for (m in 1:6) {
  centre <- c(observed[[m]], rmse_holdout_pooled = unname(cv_rmse[m]))
  for (term in names(centre)[is.finite(centre)]) {
    endpoints <- quantile(draws[draws$model == m, term], c(0.025, 0.975), names = FALSE)
    summaries[[length(summaries) + 1L]] <- data.frame(
      model = m,
      term = term,
      estimate = unname(centre[term]),
      lower = endpoints[1],
      upper = endpoints[2]
    )
  }
}
estimates <- do.call(rbind, summaries)
write.csv(estimates, "outputs/estimates.csv", row.names = FALSE)

# Compare AIC and prediction error -----------------------------------------
# Compare full-data fit and prediction on withheld summers side by side.
scores <- subset(
  estimates,
  term == "rmse_holdout_pooled",
  select = c(model, estimate, lower, upper)
)
names(scores)[2:4] <- c("held_out_RMSE", "held_out_lower_95", "held_out_upper_95")
comparison <- merge(models[c("model", "k", "AIC", "delta_AIC")], scores, by = "model")
write.csv(comparison, "outputs/model_comparison.csv", row.names = FALSE)

# Estimate paired changes in prediction error ------------------------------
# Paired differences in environmental prediction error, with identical tree-days for both fits.
# Negative values mean lower held-out error in the second model.
comparisons <- data.frame(first = c(1, 2, 3, 4, 3, 6, 1), second = c(2, 3, 4, 5, 6, 5, 3))
for (j in seq_len(nrow(comparisons))) {
  i <- comparisons$first[j]
  k <- comparisons$second[j]
  a <- draws$rmse_holdout_pooled[draws$model == i]
  b <- draws$rmse_holdout_pooled[draws$model == k]
  comparisons[j, c("delta_rmse", "lower", "upper")] <- c(
    cv_rmse[k] - cv_rmse[i],
    quantile(b - a, c(0.025, 0.975))
  )
  comparisons[j, c("percent_change", "percent_lower", "percent_upper")] <- c(
    100 * (cv_rmse[k] / cv_rmse[i] - 1),
    quantile(100 * (b / a - 1), c(0.025, 0.975))
  )
}
write.csv(comparisons, "outputs/paired_rmse.csv", row.names = FALSE)

# Test the shared and species-specific breakpoints -------------------------
# Parametric-bootstrap likelihood-ratio tests for the two steps that add moisture terms.
# Keep the observed trees, dates and predictors. Simulate log(1 + flux) under the simpler
# model, including its species-specific residual SDs. Both null models have independent errors.
# Restore the original tree-summer AR blocks for these refits.
test_days <- read_days()
test_starts <- starts[1:3]
test_limits <- quantile(tapply(test_days$moisture, test_days$date, median), c(.1, .9))
set.seed(281126)
# Generate independent Gaussian draws before parallel execution for reproducibility.
test_errors <- matrix(rnorm(nrow(test_days) * n_boot * 2), nrow = nrow(test_days))
run_null_test <- function(j) {
  reduced <- if (j <= n_boot) 1L else 2L
  larger <- reduced + 1L
  p <- test_starts[[reduced]]
  simulated <- test_days
  simulated$y <- log1p(predict_flux(test_days, p)) +
    test_errors[, j] * p[paste0("sigma_", test_days$species)]

  # Refit both models. Searches initialized at the fitted null can reproduce its likelihood.
  null_fit <- fit_model(simulated, reduced, start = p)
  initial <- null_fit$par
  if (reduced == 1) {
    # With zero drying slopes the null leaves the threshold unspecified. Screen 21
    # values across the whole allowed range before the continuous multistart search.
    # At each value, approximate the two slopes using a weighted linearization.
    f <- predict_flux(simulated, initial)
    sd_y <- initial[paste0("sigma_", simulated$species)]
    residual <- (simulated$y - log1p(f)) / sd_y
    sensitivity <- f / (1 + f) / sd_y
    grid <- seq(test_limits[1], test_limits[2], length.out = 21)
    gains <- slopes <- matrix(0, length(grid), 2)
    for (s in 1:2) {
      keep <- simulated$species == c("larch", "spruce")[s]
      d <- outer(simulated$moisture[keep], grid, function(w, t) pmax(0, t - w))
      x <- sensitivity[keep] * d
      score <- drop(crossprod(residual[keep], x))
      slopes[, s] <- score / pmax(colSums(x^2), 1e-12)
      gains[, s] <- score * slopes[, s]
    }
    best <- which.max(rowSums(gains))
    initial["theta_larch"] <- grid[best]
    initial[c("alpha_larch", "alpha_spruce")] <- slopes[best, ]
  }
  alt_fit <- fit_model(simulated, larger, start = initial)
  lr <- 2 * (null_fit$nll - alt_fit$nll)
  if (lr < -1e-5) {
    stop("Nested likelihood reversal in replicate ", j)
  }
  data.frame(replicate = (j - 1L) %% n_boot + 1L, reduced, larger, LR = max(0, lr))
}
null_draws <- parallel::mclapply(seq_len(2L * n_boot), run_null_test, mc.cores = workers)
if (!all(vapply(null_draws, is.data.frame, logical(1)))) {
  stop("A null-model simulation failed.")
}
null_draws <- do.call(rbind, null_draws)
write.csv(null_draws, "outputs/null_simulations.csv", row.names = FALSE)

# Report the simulated likelihood-ratio tests ------------------------------
# The plus-one correction prevents a P value of zero when no null simulation exceeds the data.
null_tests <- data.frame(reduced = 1:2, larger = 2:3)
for (j in 1:2) {
  likelihood_gain <- 2 *
    (models$nll[models$model == j] -
      models$nll[models$model == j + 1L])
  null_lr <- null_draws$LR[null_draws$reduced == j]
  exceedances <- sum(null_lr >= likelihood_gain)
  null_tests[j, c("LR", "n_simulated", "null_95", "n_exceed", "bootstrap_p")] <- c(
    likelihood_gain,
    length(null_lr),
    quantile(null_lr, .95),
    exceedances,
    (exceedances + 1) / (length(null_lr) + 1)
  )
}
write.csv(null_tests, "outputs/moisture_tests.csv", row.names = FALSE)

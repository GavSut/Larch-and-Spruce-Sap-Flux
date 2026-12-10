# Recovery of known signals
# Run from the repository root after 01_models.R.
# Check whether known signals can be recovered under the actual sampling design.

# Set up the six-tree simulation -------------------------------------------
source("R/ricker.R")
d <- read_days()
d <- d[order(d$tree, d$block, d$date), ]
model <- 5 # Separate peaks and breakpoints, AR(1) errors.
set.seed(90608)

# Specify the generating parameters ----------------------------------------
# These constants define the synthetic trees. Breakpoints are percentages, peaks are 1/b (kPa).
truth <- c(
  a_L1 = log(155),
  a_L2 = log(32),
  a_L4 = log(85),
  a_S1 = log(11),
  a_S2 = log(29),
  a_S3 = log(33),
  b_larch = 1 / 1.05,
  b_spruce = 1 / 1.40,
  theta_larch = 11,
  theta_spruce = 15,
  alpha_larch = -0.38,
  alpha_spruce = -0.21,
  rho = 0.7,
  sigma_larch = 0.40,
  sigma_spruce = 0.32
)
mu <- log1p(predict_flux(d, truth)) # Expected response on the likelihood scale.
sigma <- truth[paste0("sigma_", d$species)] # Marginal residual SD for each observation.
series <- split(seq_len(nrow(d)), list(d$tree, d$block), drop = TRUE)

# Generate Gaussian errors within each tree and summer ---------------------
# Generate independent errors for each tree and summer, carrying AR dependence across calendar gaps.
simulate_response <- function(mu, sigma, dates, series, rho) {
  error <- numeric(length(mu))
  noise <- rnorm(length(mu))
  for (rows in series) {
    first <- rows[1]
    error[first] <- sigma[first] * noise[first]
    for (j in rows[-1]) {
      lag <- as.numeric(dates[j] - dates[j - 1])
      persistence <- rho^lag
      error[j] <- persistence * error[j - 1] + sigma[j] * sqrt(1 - persistence^2) * noise[j]
    }
  }
  mu + error
}

# Fit model five to 20 simulated datasets ----------------------------------
# Generate independent data sets on the same dates, with the same trees, VPD and soil moisture.
# Errors start afresh each summer. Within a summer, elapsed days determine their persistence.
n_sim <- 20
sim_results <- vector("list", n_sim)
for (i in seq_len(n_sim)) {
  sim <- d
  sim$y <- simulate_response(mu, sigma, d$date, series, truth["rho"]) # Generate on the model's Gaussian response scale.
  sim$flux <- expm1(sim$y) # Back-transform without censoring negative draws.
  if (i == 1) {
    # Save the first simulated dataset with its matched observations for the figure.
    example <- d[c("tree", "species", "date", "vpd", "moisture", "flux")]
    example$simulated_flux <- sim$flux
    write.csv(example, "outputs/recovery_example.csv", row.names = FALSE)
  }
  fitted <- fit_model(sim, model) # Use the data-fitting procedure, without truth as a start.
  sim_results[[i]] <- data.frame(simulation = i, as.list(fitted$par), check.names = FALSE)
}
recovery <- do.call(rbind, sim_results)
write.csv(recovery, "outputs/recovery_draws.csv", row.names = FALSE)

# Compare estimated and known parameters -----------------------------------
# Summarize both species contrasts and each input parameter across simulated data sets.
recovery$peak_larch <- 1 / recovery$b_larch
recovery$peak_spruce <- 1 / recovery$b_spruce
recovery$peak_difference <- recovery$peak_spruce - recovery$peak_larch
recovery$breakpoint_difference <- recovery$theta_spruce - recovery$theta_larch
truth <- c(
  truth,
  peak_larch = 1.05,
  peak_spruce = 1.40,
  peak_difference = 0.35,
  breakpoint_difference = 4
)
recovered <- data.frame(
  term = names(truth),
  truth = unname(truth),
  median_fit = NA_real_,
  mean_error = NA_real_,
  rmse = NA_real_,
  min_fit = NA_real_,
  max_fit = NA_real_
)
for (j in seq_len(nrow(recovered))) {
  v <- recovery[[recovered$term[j]]]
  recovered[j, 3:7] <- c(
    median(v),
    mean(v - truth[j]),
    sqrt(mean((v - truth[j])^2)),
    min(v),
    max(v)
  )
}
write.csv(recovered, "outputs/recovery_summary.csv", row.names = FALSE)

# Set up the hypothetical spruce -------------------------------------------
# Single-tree recovery using the same generator and the S2 sampling design.
d <- subset(read.csv("outputs/daily.csv"), tree == "S2", select = c(date, year, vpd, moisture))
d <- d[order(d$date), ]
d$date <- as.Date(d$date)
v <- d$vpd
w <- d$moisture
first <- !duplicated(d$year)
gap <- c(0, diff(as.numeric(d$date)))
gap[first] <- 0

# A hypothetical spruce with S2-like baseline and the previous simulation's spruce parameters.
# Change the true breakpoint from 15% to 13%; moisture is expressed as percent throughout.
truth <- c(log_a = log(29), b = 1 / 1.40, alpha = -.21, theta = 13, rho = .70)
sd_error <- .32
expected <- log1p(29 * v * exp(-v / 1.40 - .21 * pmax(13 - w, 0)))

# Write the single-tree negative log-likelihood ----------------------------
# Fit all mean parameters and the one-day correlation. Profile out the marginal residual SD.
# The first day of each summer has a stationary error; later days use actual calendar gaps.
tree_nll <- function(p, y) {
  flux <- exp(p[1] + p[3] * pmax(p[4] - w, 0)) * v * exp(-p[2] * v)
  error <- y - log1p(flux)
  weight <- p[5]^gap
  weight[first] <- 0
  innovation <- error - weight * c(0, head(error, -1))
  factor <- 1 - weight^2
  variance <- mean(innovation^2 / factor)
  sum(log(2 * pi * variance * factor) + innovation^2 / (variance * factor)) / 2
}

# Fit the hypothetical spruce 100 times ------------------------------------
limits <- quantile(w, c(.1, .9), names = FALSE)
starts <- quantile(w, c(.25, .5, .75), names = FALSE)
series <- split(seq_len(nrow(d)), d$year)
set.seed(48231)
results <- list()
for (i in 1:100) {
  y <- simulate_response(expected, rep(sd_error, nrow(d)), d$date, series, truth["rho"])
  # Each start derives from observations or generic values, never the generating parameters.
  fits <- lapply(starts, function(th) {
    initial <- c(median(y - log(v) + v), 1, -.1, th, .5)
    optim(
      initial,
      tree_nll,
      y = y,
      method = "L-BFGS-B",
      lower = c(-8, .001, -1, limits[1], 0),
      upper = c(10, 8, 1, limits[2], .995),
      control = list(maxit = 400, factr = 1e6)
    )
  })
  ok <- Filter(function(f) f$convergence == 0 && is.finite(f$value), fits)
  if (!length(ok)) {
    stop("No converged fit for replicate ", i)
  }
  best <- ok[[which.min(vapply(ok, function(f) f$value, numeric(1)))]]
  names(best$par) <- names(truth)
  results[[i]] <- data.frame(
    simulation = i,
    true_breakpoint = 13,
    as.list(best$par),
    error_pp = unname(best$par["theta"]) - 13
  )
}
draws <- do.call(rbind, results)
write.csv(draws, "outputs/tree_recovery.csv", row.names = FALSE)

# Summarize recovery of the 13% breakpoint ---------------------------------
# Report error in percentage points of volumetric soil moisture.
summary <- data.frame(
  replicates = nrow(draws),
  tree_days = nrow(d),
  below = sum(w < 13),
  at_or_above = sum(w >= 13),
  true_breakpoint = 13,
  median_estimate = median(draws$theta),
  lower_5 = unname(quantile(draws$theta, .05)),
  upper_95 = unname(quantile(draws$theta, .95)),
  minimum = min(draws$theta),
  maximum = max(draws$theta),
  mean_error = mean(draws$error_pp),
  rmse = sqrt(mean(draws$error_pp^2)),
  within_half_point = sum(abs(draws$error_pp) <= .5)
)
write.csv(summary, "outputs/tree_recovery_summary.csv", row.names = FALSE)

# Influence of individual trees on the species breakpoint contrast -----------
# Refit M5 on five trees, retaining all available dates for those trees.
# These six deletions measure sensitivity to individual sampled trees.
field_days <- read_days()
tree_ids <- levels(field_days$tree)
tree_influence <- lapply(tree_ids, function(omitted) {
  retained <- droplevels(subset(field_days, tree != omitted))
  fit <- fit_model(retained, 5)
  baseline_terms <- grep("^a_", names(fit$par), value = TRUE)
  stopifnot(setequal(baseline_terms, paste0("a_", levels(retained$tree))),
            fit$k == nlevels(retained$tree) + 9L, is.finite(fit$nll))
  lim <- quantile(tapply(retained$moisture, retained$date, median), c(.1, .9), names = FALSE)
  larch <- fit$par[["theta_larch"]]
  spruce <- fit$par[["theta_spruce"]]
  data.frame(omitted_tree = omitted, n_trees = nlevels(retained$tree), tree_days = nrow(retained),
             theta_larch = larch, theta_spruce = spruce, spruce_minus_larch_pp = spruce - larch,
             search_lower = lim[1], search_upper = lim[2],
             boundary_fit = any(abs(outer(c(larch, spruce), lim, "-")) < 1e-5),
             n_parameters = fit$k, nll = fit$nll)
})
write.csv(do.call(rbind, tree_influence), "outputs/tree_influence.csv", row.names = FALSE)

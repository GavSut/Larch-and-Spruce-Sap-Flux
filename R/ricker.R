# Daily sap flux and environmental predictors ------------------------------
read_days <- function(path = "data/hourly_shallow.csv") {
  hourly <- read.csv(path)
  hourly$date <- as.Date(hourly$date)
  hourly$tree <- sub(".*_", "", hourly$tree_name)
  hourly$species <- c("Larix decidua" = "larch", "Picea abies" = "spruce")[hourly$species]
  measures <- c("vpd_mean", "swc_shallow", "sap_flux_mean")
  hourly <- hourly[complete.cases(hourly[, measures]), ]

  # Compute each daily average from the same valid hours for that tree.
  groups <- hourly[c("year", "date", "tree", "species")]
  d <- aggregate(hourly[measures], groups, mean)
  counts <- aggregate(list(hours = hourly$hour), groups, length)
  d <- merge(d, counts, by = names(groups))
  d <- subset(d, hours >= 10)
  d$tree <- factor(d$tree)
  d$vpd <- d$vpd_mean
  d$moisture <- 100 * d$swc_shallow # Convert water fraction to percent.
  d$flux <- d$sap_flux_mean
  d$y <- log1p(d$flux)
  d$block <- d$year # Start an AR sequence each summer.
  d <- d[order(d$tree, d$date), c(names(groups), "hours", "vpd", "moisture", "flux", "y", "block")]
  rownames(d) <- NULL
  d
}

# Ricker response curve ----------------------------------------------------
# Predict the median sap flux on its original scale, for new or observed tree-days.
predict_flux <- function(d, par, curve = c("ricker", "saturating")) {
  curve <- match.arg(curve)
  sp <- d$species
  theta <- unname(par[paste0("theta_", sp)])
  deficit <- ifelse(is.na(theta), 0, pmax(0, theta - d$moisture))
  log_a <- unname(par[paste0("a_", d$tree)]) + unname(par[paste0("alpha_", sp)]) * deficit
  b <- unname(par[paste0("b_", sp)])
  if (curve == "saturating") {
    return(exp(log_a) * (-expm1(-b * d$vpd)) / b)
  }
  exp(log_a) * d$vpd * exp(-b * d$vpd)
}

# Gaussian likelihood and bounded optimization -----------------------------
# 1: VPD alone. 2: add a common breakpoint and separate drying slopes.
# 3: separate breakpoints. 4: also separate VPD peaks.
# 5: model 4 with AR(1) errors. 6: model 5 with one shared VPD peak.
fit_model <- function(d, model, start = NULL, curve = c("ricker", "saturating")) {
  curve <- match.arg(curve)
  saturating <- curve == "saturating"
  d <- d[order(d$tree, d$block, d$date), ]
  trees <- sort(unique(as.character(d$tree)))
  tree <- match(d$tree, trees)
  species <- match(d$species, c("larch", "spruce"))
  sp_counts <- tabulate(species, 2L)
  has_moisture <- model >= 2
  separate_shapes <- model %in% c(4, 5)
  ar <- model %in% c(5, 6)

  # Index only parameters that are actually estimated in this model.
  a_names <- paste0("a_", trees)
  b_names <- if (separate_shapes) c("b_larch", "b_spruce") else "b_larch"
  theta_names <- if (model == 2) "theta_larch" else c("theta_larch", "theta_spruce")
  alpha_names <- c("alpha_larch", "alpha_spruce")
  initial <- tapply(d$y - log(d$vpd) + d$vpd, tree, median)
  p <- c(setNames(as.numeric(initial), a_names), setNames(rep(1, length(b_names)), b_names))
  lower <- c(rep(-8, length(trees)), rep(.001, length(b_names)))
  b_upper <- if (saturating) 80 else 8
  upper <- c(rep(10, length(trees)), rep(b_upper, length(b_names)))
  if (has_moisture) {
    # Each date contributes once. Repeated sampled blocks get their own date medians.
    date_med <- tapply(d$moisture, interaction(d$block, d$date, drop = TRUE), median)
    limits <- quantile(date_med, c(.10, .90), names = FALSE)
    p <- c(
      p,
      setNames(c(-.15, -.15), alpha_names),
      setNames(rep(mean(limits), length(theta_names)), theta_names)
    )
    lower <- c(lower, -1, -1, rep(limits[1], length(theta_names)))
    upper <- c(upper, 1, 1, rep(limits[2], length(theta_names)))
  }
  if (ar) {
    p <- c(p, rho = .75)
    lower <- c(lower, 0)
    upper <- c(upper, .995)
  }
  # For the larger AR model, the shared-peak fit supplies a nested starting curve.
  if (model == 5 && is.null(start)) {
    start <- fit_model(d, 6, curve = curve)$par
  }
  if (!is.null(start)) {
    p[] <- start[names(p)]
  }
  p[] <- pmin(upper, pmax(lower, p))

  # Calculate elapsed calendar time only between consecutive observations of the
  # same tree in the same summer (or in the same resampled block).
  n <- nrow(d)
  gap <- c(0, diff(as.numeric(d$date)))
  linked <- c(FALSE, diff(tree) == 0 & d$block[-1] == d$block[-n])
  gap[!linked] <- 0
  log_vpd <- log(d$vpd)
  tree_matrix <- outer(tree, seq_along(trees), "==") * 1
  sp_matrix <- outer(species, 1:2, "==") * 1

  # Profile out the two species' marginal residual SDs. For a fixed mean and rho,
  # sigma^2 is the species mean of innovation^2 / (1 - rho^(2*gap)).
  likelihood <- function(p, gradient = FALSE, details = FALSE) {
    b <- p[b_names]
    if (!separate_shapes) {
      b <- rep(b, 2)
    }
    rate <- b[species]
    # Log flux before the soil-moisture adjustment. Both curves start with slope a.
    if (saturating) {
      eta <- p[tree] + log(-expm1(-rate * d$vpd)) - log(rate)
    } else {
      eta <- p[tree] + log_vpd - rate * d$vpd
    }
    if (has_moisture) {
      alpha <- p[alpha_names]
      theta <- p[theta_names]
      if (model == 2) {
        theta <- rep(theta, 2)
      }
      deficit <- pmax(theta[species] - d$moisture, 0)
      eta <- eta + alpha[species] * deficit
    }
    flux <- exp(eta)
    residual <- d$y - log1p(flux)
    weight <- numeric(n)
    if (ar) {
      weight[linked] <- p["rho"]^gap[linked]
    }
    previous <- c(0, residual[-n])
    innovation <- residual - weight * previous
    variance_ratio <- 1 - weight^2
    variance <- drop(crossprod(sp_matrix, innovation^2 / variance_ratio)) / sp_counts
    # The floor protects the log-likelihood in a degenerate zero-variance sample.
    variance <- pmax(variance, 1e-12)
    cond_var <- variance[species] * variance_ratio
    if (details) {
      return(list(sigma = sqrt(variance), z = innovation / sqrt(cond_var)))
    }
    if (!gradient) {
      return(sum(log(2 * pi * cond_var) + innovation^2 / cond_var) / 2)
    }

    # Analytic derivatives avoid a separate likelihood evaluation per parameter.
    score <- innovation / cond_var
    mean_score <- (-score + c((weight * score)[-1], 0)) * flux / (1 + flux)
    a_grad <- drop(crossprod(tree_matrix, mean_score))
    # Derivative of log flux with respect to the VPD shape parameter.
    d_eta_db <- if (saturating) d$vpd / expm1(rate * d$vpd) - 1 / rate else -d$vpd
    b_grad <- drop(crossprod(sp_matrix, d_eta_db * mean_score))
    g <- c(a_grad, if (separate_shapes) b_grad else sum(b_grad))
    if (has_moisture) {
      alpha_grad <- drop(crossprod(sp_matrix, deficit * mean_score))
      theta_grad <- drop(crossprod(sp_matrix, (deficit > 0) * alpha[species] * mean_score))
      g <- c(g, alpha_grad, if (model == 2) sum(theta_grad) else theta_grad)
    }
    if (ar) {
      dweight <- numeric(n)
      dweight[linked] <- gap[linked] * p["rho"]^(gap[linked] - 1)
      g <- c(
        g,
        sum(dweight * (-previous * score + weight / variance_ratio * (innovation^2 / cond_var - 1)))
      )
    }
    unname(g)
  }

  # Breakpoint likelihoods can have local maxima. Try several locations across
  # the date-based range; a supplied warm start competes with these candidates.
  starts <- list(p)
  if (has_moisture) {
    fractions <- if (model == 2) list(.25, .75) else list(c(.15, .65), c(.55, .2), c(.3, .75))
    for (fraction in fractions) {
      trial <- p
      trial[theta_names] <- limits[1] + fraction * diff(limits)
      starts[[length(starts) + 1]] <- trial
    }
  }
  fits <- lapply(starts, function(trial) {
    optim(
      trial,
      likelihood,
      function(x) likelihood(x, gradient = TRUE),
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(factr = 1e6, maxit = 400)
    )
  })
  converged <- vapply(fits, function(f) f$convergence == 0 && is.finite(f$value), logical(1))
  if (!any(converged)) {
    stop("No converged fit for model ", model)
  }
  fits <- fits[converged]
  best <- fits[[which.min(vapply(fits, function(f) f$value, numeric(1)))]]
  par <- best$par
  residuals <- likelihood(par, details = TRUE)

  # Expand common or absent parameters into consistent columns for the plots.
  if (!separate_shapes) {
    par["b_spruce"] <- par["b_larch"]
  }
  if (!has_moisture) {
    par[theta_names] <- NA_real_
    par[alpha_names] <- 0
  }
  if (model == 2) {
    par["theta_spruce"] <- par["theta_larch"]
  }
  if (!ar) {
    par["rho"] <- 0
  }
  par[c("sigma_larch", "sigma_spruce")] <- residuals$sigma
  # Keep the fitted values and standardized innovations beside their sorted observations.
  list(
    par = par,
    nll = best$value,
    k = length(p) + 2,
    residuals = data.frame(
      d,
      fitted_flux = predict_flux(d, par, curve),
      innovation_std = residuals$z,
      row.names = NULL
    )
  )
}

# Daily sap flux, shallow soil moisture and atmospheric demand
# Run the setup first. Each model below can then be fitted and inspected separately.

# Prepare one observation per tree and date --------------------------------
source("R/ricker.R")
dir.create("outputs", showWarnings = FALSE)

# Average sap flux, VPD and shallow moisture over the same hours (at least 10 per day).
daily <- read_days()
write.csv(daily, "outputs/daily.csv", row.names = FALSE)
print(table(daily$tree, daily$year))

# Model notation used in the report ---------------------------------------------
# F is median daily sap flux, D is daily mean VPD in kPa and W is moisture at 10 cm (%).
# a0 is a tree's baseline slope. A species' drying coefficient is alpha.
# b controls the VPD at peak flux (1/b). All models use Y = log(1 + observed flux).
# Each estimates a separate residual SD for larch and spruce on this transformed scale.

# Model one | VPD only -----------------------------------------------------
# At what VPD does sap flux peak when the six trees share a response shape?
# F = a0 * D * exp(-b * D). Each tree has its own a0. Errors are independent.
model_one <- fit_model(daily, model = 1)

# Shared peak VPD (kPa).
print(c(peak_kPa = 1 / model_one$par[["b_larch"]]))

# Model two | Shared soil-moisture breakpoint ------------------------------
# Below what shallow soil moisture does the initial response to VPD begin to change?
# H = max(0, theta - W). Multiply the VPD-only response by exp(alpha * H).
# Both species share theta and b. Each has its own alpha. Errors are independent.
model_two <- fit_model(daily, model = 2)

# Shared breakpoint (%) and species drying coefficients.
# The export stores shared thresholds in both species columns; display it once here.
print(c(shared_breakpoint_pct = model_two$par[["theta_larch"]],
        model_two$par[c("alpha_larch", "alpha_spruce")]))

# Model three | Species-specific soil-moisture breakpoints -----------------
# Does drying begin to affect the fitted response at different moisture levels?
# H = max(0, theta_s - W), using the threshold for the species of the tree.
# As in model two, the VPD peak is shared and errors are independent.
model_three <- fit_model(daily, model = 3)

# Breakpoints in percent volumetric water content.
print(model_three$par[c("theta_larch", "theta_spruce")])

# Model four | Species-specific VPD peaks ----------------------------------
# Do larch and spruce reach peak flux at different VPDs?
# F = a0 * exp(alpha_s * H) * D * exp(-b_s * D).
# Model four keeps the species breakpoints from model three and uses independent errors.
model_four <- fit_model(daily, model = 4)

# Peak VPD by species (kPa).
peak_kPa <- 1 / model_four$par[c("b_larch", "b_spruce")]
names(peak_kPa) <- c("larch_kPa", "spruce_kPa")
print(peak_kPa)

# Model five | Species-specific peaks with autoregressive errors -----------
# How does accounting for persistent deviations within a tree change the fit?
# The mean curve is the same as in model four. Over a gap of g days,
# the expected residual is rho^g times the previous residual, within tree and summer.
model_five <- fit_model(daily, model = 5)

# Species breakpoints (%) and one-day residual correlation.
print(model_five$par[c("theta_larch", "theta_spruce", "rho")])

# Model six | Shared peak with autoregressive errors -----------------------
# With temporal dependence included, how well does a common peak describe both species?
# Model six shares b while retaining species-specific thresholds, drying slopes,
# and residual SDs. The AR(1) error structure is the same as in model five.
model_six <- fit_model(daily, model = 6)

# Shared peak VPD (kPa) under autoregressive errors.
print(c(peak_kPa = 1 / model_six$par[["b_larch"]]))

# Compare full-data fits ---------------------------------------------------
# Count the parameters actually fitted, including the breakpoint(s) and residual SDs.
fits <- list(model_one, model_two, model_three, model_four, model_five, model_six)
model_rows <- list()
fitted_rows <- list()
for (m in seq_along(fits)) {
  fit <- fits[[m]]
  model_rows[[m]] <- data.frame(
    model = m,
    k = fit$k,
    nll = fit$nll,
    AIC = 2 * fit$nll + 2 * fit$k,
    as.list(fit$par)
  )
  fitted_rows[[m]] <- data.frame(model = m, fit$residuals)
}
models <- do.call(rbind, model_rows)
models$delta_AIC <- models$AIC - min(models$AIC)
print(models[c("model", "k", "AIC", "delta_AIC")])
write.csv(models, "outputs/models.csv", row.names = FALSE)
write.csv(do.call(rbind, fitted_rows), "outputs/observed_fitted.csv", row.names = FALSE)

# Table 1 | Summer coverage and environmental conditions -------------------
# Table 1. Count each observed date once, even when multiple trees were measured.
date_values <- aggregate(cbind(vpd, moisture) ~ year + date, data = daily, FUN = median)
thresholds <- models[models$model == 5, c("theta_larch", "theta_spruce")]
summer_rows <- list()
for (yr in unique(date_values$year)) {
  summer <- date_values[date_values$year == yr, ]
  summer_rows[[as.character(yr)]] <- data.frame(
    "Summer" = yr,
    "Observed dates" = nrow(summer),
    "VPD, kPa, median (range)" = sprintf(
      "%.2f (%.2f–%.2f)",
      median(summer$vpd),
      min(summer$vpd),
      max(summer$vpd)
    ),
    "Soil moisture, %, median (range)" = sprintf(
      "%.2f (%.2f–%.2f)",
      median(summer$moisture),
      min(summer$moisture),
      max(summer$moisture)
    ),
    "Days below larch breakpoint" = sum(summer$moisture < thresholds$theta_larch),
    "Days at or above spruce breakpoint" = sum(summer$moisture >= thresholds$theta_spruce),
    check.names = FALSE
  )
}
write.csv(do.call(rbind, summer_rows), "outputs/table1_summer_conditions.csv", row.names = FALSE)

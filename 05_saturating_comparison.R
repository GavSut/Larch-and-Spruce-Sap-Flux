# Exponential saturation versus a Ricker peak, in the six manuscript scenarios.
# Run from the project root. This script needs only the hourly CSV and ggplot2.
source("R/ricker.R")
library(ggplot2)
days <- read_days()
models <- 1:6
output_dir <- "outputs"
figure_dir <- file.path(output_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# At VPD D, F = a*D*exp(-b*D) for Ricker and a*(1-exp(-b*D))/b for saturation.
# a is the initial slope, including any tree and moisture effects. Only Ricker peaks.
# Independently fit each family on the same days and on the same log1p(flux) scale.
ricker_fits <- lapply(models, function(m) fit_model(days, m))
sat_fits <- vector("list", length(models))
set.seed(6829)
for (m in c(1, 2, 3, 4, 6, 5)) {
  # Each starting point is optimized, also trying the fitter's built-in breakpoint starts.
  starts <- list(NULL, ricker_fits[[m]]$par)
  for (j in seq_len(6)) {
    trial <- ricker_fits[[m]]$par
    trial[c("b_larch", "b_spruce")] <- exp(runif(2, log(.25), log(18)))
    trial[c("theta_larch", "theta_spruce")] <- runif(2, 8.5, 19)
    starts[[length(starts) + 1]] <- trial
  }
  # Also try the nested saturating fit. Fit M6 before M5 to supply a shared-shape start.
  nested <- c(NA, NA, 2, 3, 6, 3)[m]
  if (!is.na(nested)) starts[[length(starts) + 1]] <- sat_fits[[nested]]$par
  candidates <- lapply(starts, function(s) fit_model(days, m, start = s, curve = "saturating"))
  sat_fits[[m]] <- candidates[[which.min(vapply(candidates, function(f) f$nll, numeric(1)))]]
}

# The pairwise difference is positive when the Ricker curve has lower AIC.
parameter_names <- names(ricker_fits[[5]]$par)
fit_row <- function(f) {
  stopifnot(setequal(names(f$par), parameter_names))
  c(k = f$k, nll = f$nll, AIC = 2 * (f$nll + f$k), f$par[parameter_names])
}
sat_parameters <- data.frame(model = models, do.call(rbind, lapply(sat_fits, fit_row)))
ricker_parameters <- data.frame(model = models, do.call(rbind, lapply(ricker_fits, fit_row)))
stopifnot(all(sat_parameters$k == ricker_parameters$k))
comparison <- data.frame(model = paste0("M", models), tree_days = nrow(days), k = sat_parameters$k,
                         ricker_AIC = ricker_parameters$AIC, saturating_AIC = sat_parameters$AIC,
                         saturating_minus_ricker = sat_parameters$AIC - ricker_parameters$AIC)
write.csv(comparison, file.path(output_dir, "ricker_saturating_AIC.csv"), row.names = FALSE)
write.csv(sat_parameters, file.path(output_dir, "saturating_models.csv"), row.names = FALSE)
print(comparison, row.names = FALSE)

# AIC comparison and wet-soil predictions for the two example trees.
paper_theme <- theme_classic(base_size = 12) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
aic_data <- comparison
aic_data$model <- factor(aic_data$model, levels = rev(comparison$model))
aic_plot <- ggplot(aic_data, aes(saturating_minus_ricker, model)) +
  geom_segment(aes(x = 0, xend = saturating_minus_ricker, yend = model),
               colour = "#205B60", linewidth = .85) +
  geom_point(colour = "#205B60", size = 2.7) +
  geom_text(aes(label = sprintf("%+.2f", saturating_minus_ricker)), hjust = -.15, size = 3.7) +
  scale_x_continuous(expand = expansion(mult = c(.01, .15))) +
  labs(title = "Ricker and saturating curves across six scenarios",
       subtitle = "Positive differences favor the Ricker curve.",
       x = "AIC difference (saturating − Ricker)", y = NULL) + paper_theme

wet_days <- subset(days, tree %in% c("L1", "S1") & moisture >= 16)
wet_days$panel <- ifelse(wet_days$tree == "L1", "Larch L1", "Spruce S1")
grid <- do.call(rbind, lapply(split(wet_days, wet_days$panel), function(d) {
  data.frame(tree = as.character(d$tree[1]), species = d$species[1], panel = d$panel[1],
             moisture = 16, vpd = seq(min(d$vpd), max(d$vpd), length.out = 200))
}))
curves <- do.call(rbind, lapply(models, function(m) {
  rbind(data.frame(grid, model = paste0("M", m), curve = "Ricker",
                   flux = predict_flux(grid, ricker_fits[[m]]$par)),
        data.frame(grid, model = paste0("M", m), curve = "Saturating",
                   flux = predict_flux(grid, sat_fits[[m]]$par, curve = "saturating")))
}))
curve_plot <- ggplot(curves, aes(vpd, flux)) +
  geom_point(data = wet_days, colour = "grey40", alpha = .26, size = .8) +
  geom_line(aes(colour = curve, linetype = curve), linewidth = .88) +
  facet_grid(panel ~ model, scales = "free_y", switch = "y") +
  scale_colour_manual(NULL, values = c(Ricker = "#205B60", Saturating = "#AD4C25")) +
  scale_linetype_manual(NULL, values = c(Ricker = "solid", Saturating = "dashed")) +
  scale_x_continuous(breaks = c(0, .5, 1, 1.5), expand = expansion(mult = c(.02, .04))) +
  expand_limits(x = 0, y = 0) +
  labs(title = "Predicted sap flux under wet soil conditions",
       subtitle = "Curves use 16% soil moisture at 10 cm. Gray points show days at or above 16% for each example tree.",
       x = "Daily mean VPD (kPa)",
       y = expression("Daily mean sap flux density" ~ (cm^3 ~ cm^{-2} ~ h^{-1}))) +
  paper_theme + theme(strip.placement = "outside", panel.spacing = grid::unit(.65, "lines"))

ggsave(file.path(figure_dir, "ricker_saturating_AIC.png"), aic_plot,
       width = 8.2, height = 3.8, dpi = 500, bg = "white")
ggsave(file.path(figure_dir, "ricker_saturating_curves.png"), curve_plot,
       width = 12.5, height = 5.8, dpi = 500, bg = "white")

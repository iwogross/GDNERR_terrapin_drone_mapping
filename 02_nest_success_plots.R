# Nest success GLM Visualization

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/GDNERR_terrapin_drone_mapping")

# Load data
#load("gbnerr_mapping_analysis_20260921.rdata")

# Load packages
library(emmeans)
library(ggplot2)
library(gridExtra)

# Helper logging function
log_step <- function(msg) cat("\n=== ", msg, " ===\n", sep = "")

# Data prep
cols2include <- c("nestID", "year", "clutchSize", "hatched", "avgEggDept", "chm_stdev", "dtm_mean",
                  "marsh_mean", "aspect_mean", "slope_mean")

dat <- subset(datum, depredated == "N")[, cols2include]

dat$nestID <- as.factor(dat$nestID)
dat$year <- as.factor(dat$year)
dat$avgEggDept <- as.numeric(dat$avgEggDept)
dat$clutchSize <- as.numeric(dat$clutchSize)
dat$hatched <- as.numeric(dat$hatched)
dat$chm_stdev <- as.numeric(dat$chm_stdev)
dat$dtm_mean <- as.numeric(dat$dtm_mean)
dat$marsh_mean <- as.numeric(dat$marsh_mean)
dat$aspect_cos <- cos(as.numeric(dat$aspect_mean) * pi/180)
dat$aspect_sin <- sin(as.numeric(dat$aspect_mean) * pi/180)
dat$slope_mean <- as.numeric(dat$slope_mean)

# Add MEM spatial variables
mems_subset <- model_data[model_data$nestID %in% levels(dat$nestID),
                          c("broad_mems", "moderate_mems", "fine_mems")]
model_dat <- cbind(dat, mems_subset)

# --- Scaling predictors ---
scale_vars <- c("chm_stdev", "dtm_mean", "avgEggDept", "marsh_mean", "aspect_cos", "aspect_sin", "slope_mean")
scale_params <- lapply(scale_vars, function(v) {
  vals <- model_dat[[v]]
  list(mean = mean(vals, na.rm = TRUE), sd = sd(vals, na.rm = TRUE))
})
names(scale_params) <- scale_vars
model_dat[scale_vars] <- lapply(model_dat[scale_vars], scale)
cat("Final sample size:", nrow(model_dat), "nests\n")

# Fit reduced GLM
hatching_glm <- glm(
  cbind(hatched, clutchSize - hatched) ~
        broad_mems + moderate_mems + fine_mems + avgEggDept + chm_stdev +
        dtm_mean + marsh_mean + aspect_sin + aspect_cos + slope_mean,
        family = binomial,
        data = model_dat
)

log_step("REDUCED MODEL SUMMARY")
summary(hatching_glm)

# emmeans-based plotting function
create_glm_plot_emm <- function(model, var_name, x_label, color = "steelblue",
                                 xlim = NULL, ylim = NULL,
                                 x_breaks = NULL, y_breaks = NULL) {
  x_min <- min(model_dat[[var_name]], na.rm = TRUE)
  x_max <- max(model_dat[[var_name]], na.rm = TRUE)
  x_seq <- seq(x_min, x_max, length.out = 100)
  emm <- emmeans(model, specs = var_name,
                 at = setNames(list(x_seq), var_name), type = "response")
  emm_df <- as.data.frame(emm)
  x_mean <- if (!is.null(scale_params[[var_name]])) scale_params[[var_name]]$mean else 0
  x_sd   <- if (!is.null(scale_params[[var_name]])) scale_params[[var_name]]$sd   else 1
  emm_df$x_orig <- emm_df[[var_name]] * x_sd + x_mean
  obs <- data.frame(
    x = model_dat[[var_name]] * x_sd + x_mean,
    hatching_rate = model_dat$hatched / model_dat$clutchSize
  )
  p <- ggplot() +
    geom_ribbon(data = emm_df, aes(x = x_orig, ymin = asymp.LCL, ymax = asymp.UCL),
                alpha = 0.3, fill = color) +
    geom_line(data = emm_df, aes(x = x_orig, y = prob), size = 1.2, color = color) +
    geom_point(data = obs, aes(x = x, y = hatching_rate),
               alpha = 0.5, color = "black", size = 1.5) +
    labs(x = x_label, y = "Hatching success probability") +
    theme_classic(base_size = 14) +
    theme(axis.title = element_text(size = 14),
          axis.text  = element_text(size = 14))
  if (!is.null(xlim))    p <- p + scale_x_continuous(limits = xlim, breaks = x_breaks)
  if (!is.null(ylim))    p <- p + scale_y_continuous(limits = ylim, breaks = y_breaks)
  if (is.null(xlim) & is.null(ylim))
    p <- p + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2))
  p
}


# Plot saving
save_plot <- function(filename, plot_obj, w = 7, h = 6, dpi = 300) {
  ggsave(filename, plot_obj, width = w, height = h, dpi = dpi)
  message("Saved: ", filename)
}

# Create & save plots
log_step("Creating main effect plots")

# Updated calls
p_aspect_cos <- create_glm_plot_emm(hatching_glm, "aspect_cos",
                                     "Aspect (south → north component)",
                                     color = "black",
                                     xlim = c(-1, -0.91),
                                     ylim = c(0, 1),
                                     x_breaks = seq(-1, 0.92, 0.02),
                                     y_breaks = seq(0, 1, 0.2))


p_slope_mean <- create_glm_plot_emm(hatching_glm, "slope_mean",
                                     "Slope (degrees)",
                                     color = "black",
                                     xlim = c(0, 12),
                                     ylim = c(0, 1),
                                     x_breaks = seq(0, 12, 2),
                                     y_breaks = seq(0, 1, 0.2))

p_aspect_sin <- create_glm_plot_emm(hatching_glm, "aspect_sin",
                                     "Aspect (west → east component)",
                                     color = "black",
                                     xlim = c(-0.4, 0.4),
                                     ylim = c(0, 1),
                                     x_breaks = seq(-0.4, 0.4, 0.2),
                                     y_breaks = seq(0, 1, 0.2))

p_chm_stdev <- create_glm_plot_emm(hatching_glm, "chm_stdev",
                                    "Vegetation complexity\n(SD of height, m)",
                                    color = "black",
                                    xlim = c(0, 0.2),
                                    ylim = c(0, 1),
                                    x_breaks = seq(0, 0.2, 0.05),
                                    y_breaks = seq(0, 1, 0.2))

p_dtm_mean   <- create_glm_plot_emm(hatching_glm, "dtm_mean",
                                    "Elevation (m)",
                                    color = "black")


log_step("Saving plots")
save_plot("plots/hatching_slope_mean.png", p_slope_mean)
save_plot("plots/hatching_chm_stdev.png",  p_chm_stdev)
save_plot("plots/hatching_dtm_mean.png",   p_dtm_mean)
save_plot("plots/hatching_aspect_sin.png", p_aspect_sin)
save_plot("plots/hatching_aspect_cos.png", p_aspect_cos)
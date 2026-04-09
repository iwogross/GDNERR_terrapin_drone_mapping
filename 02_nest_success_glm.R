
# Nest success GLM Visualization

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/Library/Mobile Documents/com~apple~CloudDocs/Desktop/NestSiteChoice_Manu/map_manu_code")

# Load data
load("gbnerr_mapping_analysis_2023_only.rdata")

# Load packages
library(emmeans)
library(ggplot2)
library(gridExtra)

# Helper logging function
log_step <- function(msg) cat("\n=== ", msg, " ===\n", sep = "")

# Data prep
cols2include <- c("nestID", "year", "clutchSize", "hatched", "avgEggDept", "chm_mean", "chm_stdev", "dtm_mean",
                  "marsh_mean", "aspect_mean", "slope_mean")

dat <- subset(datum, depredated == "N" & year == "2023")[, cols2include]

dat$nestID <- as.factor(dat$nestID)
dat$year <- as.factor(dat$year)
dat$avgEggDept <- as.numeric(dat$avgEggDept)
dat$clutchSize <- as.numeric(dat$clutchSize)
dat$hatched <- as.numeric(dat$hatched)
dat$chm_mean <- as.numeric(dat$chm_mean)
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
scale_vars <- c("chm_mean", "chm_stdev", "dtm_mean", "avgEggDept", "marsh_mean", "aspect_cos", "aspect_sin", "slope_mean")
scale_params <- lapply(scale_vars, function(v) {
  vals <- model_dat[[v]]
  list(mean = mean(vals, na.rm = TRUE), sd = sd(vals, na.rm = TRUE))
})
names(scale_params) <- scale_vars
model_dat[scale_vars] <- lapply(model_dat[scale_vars], scale)
cat("Final sample size:", nrow(model_dat), "nests\n")

# --- Fit REDUCED GLM ---
hatching_glm <- glm(
  cbind(hatched, clutchSize - hatched) ~
        broad_mems + moderate_mems + fine_mems + avgEggDept + chm_mean + chm_stdev +
        dtm_mean + marsh_mean + aspect_sin + aspect_cos + slope_mean,
        family = binomial,
        data = model_dat
)

log_step("REDUCED MODEL SUMMARY")
summary(hatching_glm)

# ===============================
# emmeans-based plotting functions
# ===============================

## --- Main effects ---
create_glm_plot_emm <- function(model, var_name, x_label, color = "steelblue") {
  x_min <- min(model_dat[[var_name]], na.rm = TRUE)
  x_max <- max(model_dat[[var_name]], na.rm = TRUE)
  x_seq <- seq(x_min, x_max, length.out = 100)
  emm <- emmeans(
    model,
    specs = var_name,
    at = setNames(list(x_seq), var_name),
    type = "response"
  )
  emm_df <- as.data.frame(emm)
  x_mean <- if (!is.null(scale_params[[var_name]])) scale_params[[var_name]]$mean else 0
  x_sd   <- if (!is.null(scale_params[[var_name]])) scale_params[[var_name]]$sd   else 1
  emm_df$x_orig <- emm_df[[var_name]] * x_sd + x_mean
  obs <- data.frame(
    x = model_dat[[var_name]] * x_sd + x_mean,
    hatching_rate = model_dat$hatched / model_dat$clutchSize
  )
  ggplot() +
    geom_ribbon(data = emm_df, aes(x = x_orig, ymin = asymp.LCL, ymax = asymp.UCL),
                alpha = 0.3, fill = color) +
    geom_line(data = emm_df, aes(x = x_orig, y = prob), size = 1.2, color = color) +
    geom_point(data = obs, aes(x = x, y = hatching_rate),
               alpha = 0.5, color = "black", size = 1.5) +
    labs(x = x_label, y = "Hatching success probability") +
    theme_classic(base_size = 12) +
    theme(axis.title = element_text(size = 11)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2))
}

## --- Plot saving ---
save_plot <- function(filename, plot_obj, w = 8, h = 5, dpi = 300) {
  ggsave(filename, plot_obj, width = w, height = h, dpi = dpi)
  message("Saved: ", filename)
}

# ===============================
# Create & save plots
# ===============================

log_step("Creating main effect plots")
p_broad_mems     <- create_glm_plot_emm(hatching_glm, "broad_mems",    "Broad-scale spatial pattern (MEM)",       color = "black")
p_moderate_mems  <- create_glm_plot_emm(hatching_glm, "moderate_mems", "Moderate-scale spatial pattern (MEM)",    color = "black")
p_chm_mean       <- create_glm_plot_emm(hatching_glm, "chm_mean",      "Mean vegetation height (m)",              color = "black")
p_chm_stdev      <- create_glm_plot_emm(hatching_glm, "chm_stdev",     "Vegetation complexity (SD of height, m)", color = "black")
p_avg_egg_dept   <- create_glm_plot_emm(hatching_glm, "avgEggDept",    "Average egg depth",                       color = "black")
p_aspect_sin     <- create_glm_plot_emm(hatching_glm, "aspect_sin",    "Aspect (west → east component)",          color = "black")

log_step("Saving plots")
save_plot("plots/hatching_broad_mems.png",    p_broad_mems)
save_plot("plots/hatching_moderate_mems.png", p_moderate_mems)
save_plot("plots/hatching_chm_mean.png",      p_chm_mean)
save_plot("plots/hatching_chm_stdev.png",     p_chm_stdev)
save_plot("plots/hatching_avg_egg_dept.png",  p_avg_egg_dept)
save_plot("plots/hatching_aspect_sin.png",    p_aspect_sin)

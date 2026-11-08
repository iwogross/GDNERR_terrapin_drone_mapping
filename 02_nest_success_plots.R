# Hatching success GLMM and visualization

# Clear the environment
rm(list = ls())

# Load data
load("gbnerr_visualization_objects_20261103.rdata")

# Load packages
library(lme4)
library(emmeans)
library(ggplot2)
## Data prep

cols2include <- c("nestID", "clutchSize", "hatched",
                  "chm_stdev", "dtm_mean", "marsh_mean")

dat <- subset(datum, depredated == "N")[, cols2include]
dat[, -1] <- lapply(dat[, -1], as.numeric)

# Raw (unscaled) MEM composites for used nests, matched by nestID
used <- model_data[model_data$actran == 1, ]
mem_vars <- c("broad_mems", "moderate_mems", "fine_mems")
for (v in mem_vars) {
  used[[v]] <- used[[v]] * scaling_params[[v]]$scale + scaling_params[[v]]$center
}
model_dat <- merge(dat, used[, c("nestID", mem_vars)], by = "nestID")

# Keep complete cases before scaling
hatch_vars <- c(mem_vars, "chm_stdev", "dtm_mean", "marsh_mean")
model_dat  <- model_dat[complete.cases(model_dat[, c("clutchSize", "hatched", hatch_vars)]), ]
model_dat$nestID <- droplevels(as.factor(model_dat$nestID))

# Scale predictors within the hatching dataset
hatch_scaling <- lapply(hatch_vars, function(v)
  list(center = mean(model_dat[[v]]), scale = sd(model_dat[[v]])))
names(hatch_scaling) <- hatch_vars
model_dat[hatch_vars] <- lapply(model_dat[hatch_vars], function(x) as.numeric(scale(x)))

cat("Final sample size:", nrow(model_dat), "nests\n")

## Fit GLMM (nestID = observation-level random effect for overdispersion)
hatching_glmm <- glmer(cbind(hatched, clutchSize - hatched) ~
                         broad_mems + moderate_mems + fine_mems +
                         chm_stdev + dtm_mean + marsh_mean +
                         (1 | nestID),
                       family = binomial,
                       data = model_dat)
summary(hatching_glmm)


## emmeans-based plotting function
create_glm_plot_emm <- function(model, var_name, x_label, data = model_dat,
                                scaling = hatch_scaling, back_transform = TRUE,
                                color = "steelblue",
                                xlim = NULL, ylim = c(0, 1),
                                x_breaks = waiver(), y_breaks = seq(0, 1, 0.2)) {
  x_seq <- seq(min(data[[var_name]]), max(data[[var_name]]), length.out = 100)
  emm_df <- as.data.frame(emmeans(model, specs = var_name, type = "response",
                                  at = setNames(list(x_seq), var_name)))
  
  x_center <- if (back_transform) scaling[[var_name]]$center else 0
  x_scale  <- if (back_transform) scaling[[var_name]]$scale  else 1
  emm_df$x_plot <- emm_df[[var_name]] * x_scale + x_center
  
  obs <- data.frame(x             = data[[var_name]] * x_scale + x_center,
                    hatching_rate = data$hatched / data$clutchSize)
  
  ggplot() +
    geom_ribbon(data = emm_df, aes(x = x_plot, ymin = asymp.LCL, ymax = asymp.UCL),
                alpha = 0.3, fill = color) +
    geom_line(data = emm_df, aes(x = x_plot, y = prob), linewidth = 1.2, color = color) +
    geom_point(data = obs, aes(x = x, y = hatching_rate),
               alpha = 0.5, color = "black", size = 1.5) +
    labs(x = x_label, y = "Hatching success probability") +
    scale_x_continuous(breaks = x_breaks) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    theme_classic(base_size = 14)
}

## Plot saving (PNG and PDF)
save_plot <- function(basename, plot_obj, w = 7, h = 6, dpi = 300) {
  for (ext in c("png", "pdf")) {
    filename <- paste0(basename, ".", ext)
    ggsave(filename, plot_obj, width = w, height = h, dpi = dpi)
    message("Saved: ", filename)
  }
}

## Hatching success plots
p_chm_stdev <- create_glm_plot_emm(hatching_glmm, "chm_stdev",
                                   "Vegetation complexity\n(SD of height, m)",
                                   color = "black",
                                   xlim = c(0, 0.2),
                                   x_breaks = seq(0, 0.2, 0.05))

p_dtm_mean  <- create_glm_plot_emm(hatching_glmm, "dtm_mean",
                                   "Elevation (m)",
                                   color = "black")

save_plot("plots/hatching_chm_stdev", p_chm_stdev)
save_plot("plots/hatching_dtm_mean",  p_dtm_mean)
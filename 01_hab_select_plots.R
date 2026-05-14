## CODE TO CREATE INDIVIDUAL AND COMPOSITE MEM PLOTS AND SKREE PLOT

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/GDNERR_terrapin_drone_mapping")

# Load data
load("gbnerr_mapping_analysis_20260506.rdata")

# Load packages
library(ggplot2)
library(emmeans)
library(gridExtra)

## Create unscaled model_data object for visuals
model_data_unscaled <- model_data

for (var in scale_vars) {
  model_data_unscaled[[paste0(var, "_unscaled")]] <- 
    model_data[[var]] * scaling_params[[var]]$scale + scaling_params[[var]]$center
}

# Extract Moran's I
moran_values <- attr(final_dbmem, "values")
mem_numbers  <- 1:length(moran_values)
sig_mems     <- selected_mem_nums


## Used vs. Available comparison boxplots

plot_data_unscaled <- model_data_unscaled
plot_data_unscaled$site_type <- factor(plot_data_unscaled$actran,
                                       levels = c(0, 1),
                                       labels = c("Available", "Used"))

var_labels <- c(
  broad_mems_unscaled    = "Broad-scale spatial\nstructure",
  moderate_mems_unscaled = "Moderate-scale spatial\nstructure",
  fine_mems_unscaled     = "Fine-scale spatial\nstructure",
  chm_stdev_unscaled     = "Vegetation complexity\n(SD of height, m)",
  dtm_mean_unscaled      = "Elevation (m)",
  marsh_mean_unscaled    = "Distance to marsh (m)",
  slope_mean_unscaled    = "Slope (degrees)",
  aspect_sin_unscaled    = "Aspect (west → east)",
  aspect_cos_unscaled    = "Aspect (south → north)"
)

plot_list    <- list()
vars_to_plot <- c("broad_mems_unscaled", "moderate_mems_unscaled", "fine_mems_unscaled",
                  "chm_stdev_unscaled", "dtm_mean_unscaled", "marsh_mean_unscaled",
                  "slope_mean_unscaled", "aspect_sin_unscaled", "aspect_cos_unscaled")

for (var in vars_to_plot) {
  p <- ggplot(plot_data_unscaled, aes(x = site_type, y = .data[[var]], fill = site_type)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.15, size = 0.8) +
    scale_fill_manual(values = c("Available" = "gray70", "Used" = "white")) +
    labs(x = "", y = var_labels[var]) +
    theme_classic(base_size = 20) +
    theme(legend.position = "none",
          axis.title.y = element_text(size = 15),
          plot.margin  = margin(5, 5, 5, 5))
  plot_list[[var]] <- p
}

invisible(combined_plot <- grid.arrange(
  plot_list$broad_mems_unscaled,
  plot_list$moderate_mems_unscaled,
  plot_list$fine_mems_unscaled,
  plot_list$chm_stdev_unscaled,
  plot_list$dtm_mean_unscaled,
  plot_list$marsh_mean_unscaled,
  plot_list$slope_mean_unscaled,
  plot_list$aspect_sin_unscaled,
  plot_list$aspect_cos_unscaled,
  ncol = 3, nrow = 3
))

ggsave("plots/used_vs_available_comparison_grid_unscaled.png", combined_plot,
       width = 12, height = 14, dpi = 300)
message("Saved: used_vs_available_comparison_grid_unscaled.png")


## Skree plot

sig_MEM <- as.numeric(sub("MEM", "", selected_mem_names))

point_shapes <- ifelse(sig_MEM %in% broad_mem_indices,    1,
                ifelse(sig_MEM %in% moderate_mem_indices,  5,
                                                            3))

png("plots/skree_plot.png", width = 5, height = 5, units = "in", res = 300)

plot(mem_numbers, moran_values,
     type = "p", pch = 1, cex = 0.8,
     xlab = "MEM number", ylab = "Moran's I")

points(sig_MEM, moran_values[sig_MEM],
       pch   = point_shapes,
       col   = "red",
       lwd   = 2,
       cex   = 1.4)

legend("topright",
       legend = c("Broad", "Moderate", "Fine"),
       pch    = c(1, 5, 3),
       col    = "red",
       lwd    = 2,
       lty    = 0,
       pt.cex = 1.4,
       bty    = "n")

dev.off()


## Individual MEM maps

plot_mem <- function(mem_index, coords, mem_matrix, data) {
  df <- data.frame(
    x     = coords[, 1],
    y     = coords[, 2],
    value = mem_matrix[, mem_index],
    used  = data$actran
  )
  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    geom_point(aes(color = value), size = 0.4) +
    geom_point(data = subset(df, used == 1),
               shape = 21, fill = NA, color = "black", size = 2, stroke = 0.1) +
    scale_color_gradient2(low = "#1E88E5", mid = "white", high = "#D81B60",
                          midpoint = 0, name = "MEM loading") +
    coord_equal()
}

for (mem in sig_mems) {
  png_filename <- paste0("plots/MEM", mem, "_plot.png")
  png(png_filename, width = 6, height = 4, units = "in", res = 300, bg = "transparent")
  print(plot_mem(mem, final_coords, final_dbmem, model_data_unscaled))
  dev.off()
  message("Saved ", png_filename)
}


## Composite (broad, moderate, fine) MEM maps

mem_composites <- data.frame(
  x        = final_coords[, 1],
  y        = final_coords[, 2],
  broad    = broad_mems,
  moderate = moderate_mems,
  fine     = fine_mems,
  used     = model_data_unscaled$actran
)

plot_composite <- function(df, column_name, title) {
  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    geom_point(aes(color = .data[[column_name]]), size = 0.4) +
    scale_color_gradient2(low = "#1E88E5", mid = "white", high = "#D81B60",
                          midpoint = 0, name = "MEM loading") +
    geom_point(data = subset(df, used == 1),
               shape = 21, fill = NA, color = "black", size = 2, stroke = 0.1) +
    coord_equal()
}

composite_list <- list(
  broad    = "Broad-scale MEM",
  moderate = "Moderate-scale MEM",
  fine     = "Fine-scale MEM"
)

for (mem_type in names(composite_list)) {
  filename <- paste0("plots/Composite_MEM_", mem_type, ".png")
  png(filename, width = 6, height = 4, units = "in", res = 300, bg = "transparent")
  print(plot_composite(mem_composites, mem_type, composite_list[[mem_type]]))
  message("Saved ", filename)
  dev.off()
}


## Habitat variable maps

plot_hab <- function(var) {
  df <- data.frame(
    x     = model_data_unscaled[, 3],
    y     = model_data_unscaled[, 4],
    value = model_data_unscaled[, var],
    used  = model_data_unscaled$actran
  )
  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    geom_point(aes(color = value), size = 0.4) +
    geom_point(data = subset(df, used == 1),
               shape = 21, fill = NA, color = "black", size = 2, stroke = 0.1) +
    scale_color_gradient2(low = "#004D40", mid = "white", high = "#07FF13",
                          midpoint = 0, name = var) +
    coord_equal()
}

habs <- c("dtm_mean_unscaled", "chm_stdev_unscaled", "aspect_sin_unscaled")

for (hab in habs) {
  png_filename <- paste0("plots/hab_", hab, "_plot_map.png")
  png(png_filename, width = 6, height = 4, units = "in", res = 300, bg = "transparent")
  print(plot_hab(hab))
  dev.off()
  message("Saved ", png_filename)
}


## Predicted nesting probability plots

# Unified emmeans back-transform function
get_emm_unscaled <- function(model, var_x, data, indices, scaling_params,
                              var_group = NULL, vals_group = NULL, n = 100) {
  mu_x   <- scaling_params[[var_x]]$center
  sd_x   <- scaling_params[[var_x]]$scale
  grid_x <- seq(min(data[[var_x]]), max(data[[var_x]]), length.out = n)

  if (is.null(var_group)) {
    emm <- as.data.frame(emmeans(model, reformulate(var_x), type = "response",
                                 at = setNames(list(grid_x), var_x)))
  } else {
    emm <- as.data.frame(emmeans(model, reformulate(c(var_x, var_group)),
                                 type = "response",
                                 at = setNames(list(grid_x, vals_group),
                                               c(var_x, var_group))))
  }
  emm[[var_x]] <- emm[[var_x]] * sd_x + mu_x
  list(emm = emm, mu = mu_x, sd = sd_x)
}

# OR and CI calculation
get_or <- function(model, var, sd, label) {
  contrast_vals <- setNames(list(c(0, 1)), var)
  emm_pair <- as.data.frame(contrast(emmeans(model, reformulate(var), at = contrast_vals),
                                     "revpairwise", type = "link"))
  OR       <- exp(emm_pair$estimate)
  CI_lower <- exp(emm_pair$estimate - 1.96 * emm_pair$SE)
  CI_upper <- exp(emm_pair$estimate + 1.96 * emm_pair$SE)
  cat(sprintf(
    "A %.2f-unit (1 SD) increase in %s corresponds to %.1f%% %s odds of nesting (OR = %.2f; 95%% CI = %.2f to %.2f).\n",
    sd, label, abs((OR - 1) * 100), ifelse(OR >= 1, "higher", "lower"), OR, CI_lower, CI_upper
  ))
  invisible(data.frame(OR, CI_lower, CI_upper))
}

# Interaction plot function
plot_interaction <- function(model, var_x, var_group, vals_group, labels_group,
                             data, indices, scaling_params,
                             xlabel, outfile, xlim = NULL, x_breaks = NULL,
                             x_labels = waiver(), ylim = NULL) {
  g      <- get_emm_unscaled(model, var_x, data, indices, scaling_params,
                              var_group, vals_group)
  emm_df <- g$emm
  emm_df$group_label <- factor(emm_df[[var_group]], levels = vals_group, labels = labels_group)

  line_colors <- c("#1E88E5", "black", "#D81B60")
  fill_colors <- c("#1E88E5", "black", "#D81B60")

  mu_x     <- scaling_params[[var_x]]$center
  sd_x     <- scaling_params[[var_x]]$scale
  rug_data <- data[data$actran == 1, ]
  rug_data$x_orig <- rug_data[[var_x]] * sd_x + mu_x

  p <- ggplot(emm_df, aes_string(x = var_x, y = "prob",
                                  color = "group_label", fill = "group_label")) +
    geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, color = NA) +
    geom_line(size = 1.2) +
    geom_rug(data        = rug_data,
             aes(x       = x_orig),
             inherit.aes = FALSE,
             sides       = "b",
             length      = unit(0.03, "npc"),
             alpha       = 0.5,
             color       = "black") +
    scale_color_manual(values = line_colors, name = "Spatial eigenvector\nloadings") +
    scale_fill_manual( values = fill_colors, name = "Spatial eigenvector\nloadings") +
    labs(x = xlabel, y = "Predicted probability of nesting") +
    theme_classic(base_size = 14) +
    theme(legend.position = "right",
          legend.title    = element_text(size = 12),
          legend.text     = element_text(size = 11)) +
    scale_x_continuous(limits = xlim, breaks = x_breaks, labels = x_labels) +
    coord_cartesian(ylim = ylim)

  ggsave(outfile, p, width = 6, height = 4, dpi = 300)
  return(g$sd)
}

interactions <- list(
  list(var_x        = "aspect_sin",
       var_group    = "moderate_mems",
       vals_group   = c(-1, 0, 1),
       labels_group = c("-1", "0", "+1"),
       xlabel       = "Aspect (west → east component)",
       units        = "radians",
       xlim         = c(-0.7, 0.5),
       x_breaks     = round(seq(-0.6, 0.4, 0.2), 1),
       x_labels     = waiver(),
       ylim         = c(0, 0.4),
       file         = "plots/interaction_aspect_sin.png"),
  list(var_x        = "chm_stdev",
       var_group    = "broad_mems",
       vals_group   = c(-1, 0, 1),
       labels_group = c("-1", "0", "+1"),
       xlabel       = "Vegetation complexity\n(SD of height, m)",
       units        = "m",
       xlim         = c(0.0, 0.37),
       x_breaks     = seq(0.0, 0.35, 0.05),
       x_labels     = waiver(),
       ylim         = c(0, 0.5),
       file         = "plots/interaction_chm_stdev.png"),
  list(var_x        = "dtm_mean",
       var_group    = "broad_mems",
       vals_group   = c(-1, 0, 1),
       labels_group = c("-1", "0", "+1"),
       xlabel       = "Elevation (m)",
       units        = "m",
       xlim         = c(0.60, 1.75),
       x_breaks     = seq(0.75, 1.75, 0.25),
       x_labels     = waiver(),
       ylim         = NULL,
       file         = "plots/interaction_dtm_mean.png")
)

for (i in interactions) {
  sd_val <- plot_interaction(final_model, i$var_x, i$var_group, i$vals_group, i$labels_group,
                              model_data, final_indices, scaling_params,
                              i$xlabel, i$file,
                              xlim     = i$xlim,
                              x_breaks = i$x_breaks,
                              x_labels = i$x_labels,
                              ylim     = i$ylim)
  get_or_interaction(final_model, i$var_x, i$var_group, i$vals_group, i$labels_group,
                     sd_val, i$xlabel, i$units)
}

# Single predictor plot for marsh_mean
plot_single <- function(model, var_x, data, scaling_params, xlabel, outfile) {
  g      <- get_emm_unscaled(model, var_x, data, final_indices, scaling_params)
  emm_df <- g$emm
  p <- ggplot(emm_df, aes_string(x = var_x, y = "prob")) +
    geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "black") +
    geom_line(size = 1.2, color = "black") +
    labs(x = xlabel, y = "Predicted probability of nesting") +
    theme_classic(base_size = 14) +
    scale_x_continuous(limits = c(NA, 40)) +
    scale_y_continuous(limits = c(NA, 0.15), breaks = seq(0, 0.15, 0.05))
  ggsave(outfile, p, width = 6, height = 4, dpi = 300)
  get_or(model, var_x, g$sd, xlabel)
}

plot_single(final_model, "marsh_mean", model_data, scaling_params,
            "Distance to marsh (m)", "plots/predicted_marsh_mean.png")

# Save rdata
save(list = c(
  "datum", "dat", "xy_coords", "final_thresh", "final_indices",
  "final_dbmem", "scale_vars", "scaling_params", "rda_full",
  "rda_selected", "model_data", "final_model", "broad_mems",
  "fine_mems", "moderate_mems", "broad_mem_indices",
  "moderate_mem_indices", "fine_mem_indices",
  "final_coords", "moran_values",
  "mem_numbers", "selected_mem_names", "sig_mems",
  "mem_composites",
  "plot_mem", "plot_composite", "plot_hab",
  "get_emm_unscaled", "get_or", "get_or_interaction",
  "plot_interaction", "plot_single"
),
file = "gbnerr_visualization_objects.rdata")
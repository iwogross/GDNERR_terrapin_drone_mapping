## CODE TO CREATE INDIVIDUAL AND COMPOSITE MEM PLOTS AND SKREE PLOT

# Clear the environment
rm(list = ls())

## Set working directory
#setwd("/Users/iwo/GDNERR_terrapin_drone_mapping")

# Load data
load("gbnerr_mapping_analysis_20261103.rdata")

# Load packages
library(ggplot2)
library(emmeans)
library(gridExtra)


# Extract Moran's I for each MEM
D <- as.matrix(dist(final_coords))
W <- ifelse(D > 0 & D <= final_thresh, 1 - (D / (4 * final_thresh))^2, 0)
Z <- as.matrix(final_dbmem)
moran_values <- nrow(W) / sum(W) * colSums(Z * (W %*% Z)) / colSums(Z^2)
mem_numbers  <- 1:length(moran_values)
sig_mems     <- selected_mem_nums


## Used vs. Available comparison boxplots

# Link-scale (logit) z-scores for MEM composites — same convention used
# throughout (composite maps, interaction plots): centered, symmetric,
# not the skewed response-scale fitted probabilities
broad_link    <- predict(broad_glm,    type = "link")
moderate_link <- predict(moderate_glm, type = "link")
fine_link     <- predict(fine_glm,     type = "link")

broad_z    <- as.numeric(scale(broad_link))
moderate_z <- as.numeric(scale(moderate_link))
fine_z     <- as.numeric(scale(fine_link))

## Create unscaled model_data object for visuals
model_data_unscaled <- model_data

# Habitat variables only — broad/moderate/fine MEMs handled separately below
scale_vars_habitat <- setdiff(scale_vars, c("broad_mems", "moderate_mems", "fine_mems"))

for (var in scale_vars_habitat) {
  model_data_unscaled[[paste0(var, "_unscaled")]] <- 
    model_data[[var]] * scaling_params[[var]]$scale + scaling_params[[var]]$center
}

model_data_unscaled$broad_mems_unscaled    <- broad_z
model_data_unscaled$moderate_mems_unscaled <- moderate_z
model_data_unscaled$fine_mems_unscaled     <- fine_z

# Plots

plot_data_unscaled <- model_data_unscaled
plot_data_unscaled$site_type <- factor(plot_data_unscaled$actran,
                                       levels = c(0, 1),
                                       labels = c("Available", "Used"))

var_labels <- c(
  broad_mems_unscaled    = "Broad-scale MEM score\n(logit, z-score)",
  moderate_mems_unscaled = "Moderate-scale MEM score\n(logit, z-score)",
  fine_mems_unscaled     = "Fine-scale MEM score\n(logit, z-score)",
  chm_stdev_unscaled     = "Vegetation complexity\n(SD of height, m)",
  dtm_mean_unscaled      = "Elevation (m)",
  marsh_mean_unscaled    = "Distance to marsh (m)",
  slope_mean_unscaled    = "Slope (degrees)",
  aspect_sin_unscaled    = "Aspect (west -> east)",
  aspect_cos_unscaled    = "Aspect (south -> north)"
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

pdf("plots/used_vs_available_comparison_grid_unscaled.pdf", width = 12, height = 14)
grid.arrange(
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
)
dev.off()

message("Saved: used_vs_available_comparison_grid_unscaled.pdf")


## Skree plot

sig_MEM <- as.numeric(sub("MEM", "", selected_mem_names))

point_shapes <- ifelse(sig_MEM %in% broad_mem_indices,    1,
                ifelse(sig_MEM %in% moderate_mem_indices,  5,
                                                            3))

pdf("plots/skree_plot.pdf", width = 5, height = 5)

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

# Remove maps from previous runs so only currently selected MEMs remain
file.remove(list.files("plots", pattern = "^MEM\\d+_plot\\.pdf$", full.names = TRUE))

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
                          midpoint = 0, name = "MEM score") +
    coord_equal()
}

for (mem in sig_mems) {
  pdf_filename <- paste0("plots/MEM", mem, "_plot.pdf")
  pdf(pdf_filename, width = 6, height = 4, bg = "transparent")
  print(plot_mem(mem, final_coords, final_dbmem, model_data_unscaled))
  dev.off()
  message("Saved ", pdf_filename)
}


## Composite (broad, moderate, fine) MEM maps

mem_composites <- data.frame(
  x          = final_coords[, 1],
  y          = final_coords[, 2],
  broad_z    = broad_z,
  moderate_z = moderate_z,
  fine_z     = fine_z,
  used       = model_data_unscaled$actran
)

plot_composite <- function(df, column_name) {
  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    geom_point(aes(color = .data[[column_name]]), size = 0.4) +
    scale_color_gradient2(low = "#1E88E5", mid = "white", high = "#D81B60",
                          midpoint = 0, limits = c(-3, 3), oob = scales::squish,
                          name = "MEM score\n(z)") +
    geom_point(data = subset(df, used == 1),
               shape = 21, fill = NA, color = "black", size = 2, stroke = 0.1) +
    coord_equal()
}

for (mem_type in c("broad", "moderate", "fine")) {
  filename <- paste0("plots/Composite_MEM_", mem_type, ".pdf")
  pdf(filename, width = 6, height = 4, bg = "transparent")
  print(plot_composite(mem_composites, paste0(mem_type, "_z")))
  dev.off()
  message("Saved ", filename)
}




## Habitat variable maps

plot_hab <- function(var) {
  df <- data.frame(
    x     = model_data_unscaled$x,
    y     = model_data_unscaled$y,
    value = model_data_unscaled[, var],
    used  = model_data_unscaled$actran
  )

  # Clip color scale to the 2nd-98th percentile so a small number of extreme
  # points don't compress the color range for the rest of the data
  clip_range <- quantile(df$value, probs = c(0.02, 0.98), na.rm = TRUE)

  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    geom_point(aes(color = value), size = 0.4) +
    geom_point(data = subset(df, used == 1),
               shape = 21, fill = NA, color = "black", size = 2, stroke = 0.1) +
    scale_color_viridis_c(name = var_labels[var], option = "viridis",
                          limits = clip_range, oob = scales::squish) +
    coord_equal()
}

habs <- c("dtm_mean_unscaled", "chm_stdev_unscaled", "aspect_sin_unscaled", "marsh_mean_unscaled", "aspect_cos_unscaled", "slope_mean_unscaled")

for (hab in habs) {
  pdf_filename <- paste0("plots/hab_", hab, "_plot_map.pdf")
  pdf(pdf_filename, width = 6, height = 4, bg = "transparent")
  print(plot_hab(hab))
  dev.off()
  message("Saved ", pdf_filename)
}


## Predicted nesting probability plots

# Unified emmeans back-transform function
get_emm_unscaled <- function(model, var_x, data, scaling_params,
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
get_or <- function(model, var, sd, label, units = "") {
  contrast_vals <- setNames(list(c(0, 1)), var)
  emm_pair <- as.data.frame(contrast(emmeans(model, reformulate(var), at = contrast_vals),
                                     "revpairwise", type = "link"))
  OR       <- exp(emm_pair$estimate)
  CI_lower <- exp(emm_pair$estimate - 1.96 * emm_pair$SE)
  CI_upper <- exp(emm_pair$estimate + 1.96 * emm_pair$SE)
  sig      <- ifelse(CI_lower > 1 | CI_upper < 1, "*", "ns")

  cat(sprintf(
    "%s: %.2f %s (1 SD) -> OR = %.2f, 95%% CI [%.2f, %.2f] (%s)\n",
    label, sd, units, OR, CI_lower, CI_upper, sig
  ))

  invisible(data.frame(label, OR, CI_lower, CI_upper, sig))
}

get_or_interaction <- function(model, var_x, var_group, vals_group, labels_group,
                                scaling_params, label_x, units_x, scale_name) {

  sd_x <- scaling_params[[var_x]]$scale
  at_list <- setNames(list(c(0, 1), vals_group), c(var_x, var_group))
  emm <- emmeans(model, reformulate(c(var_x, var_group)), at = at_list, type = "link")
  contrasts <- as.data.frame(contrast(emm, "revpairwise", by = var_group))

  cat(sprintf("%s x %s (%s):\n", label_x, var_group, scale_name))

  results <- lapply(seq_along(vals_group), function(i) {
    row      <- contrasts[contrasts[[var_group]] == vals_group[i], ]
    OR       <- exp(row$estimate)
    CI_lower <- exp(row$estimate - 1.96 * row$SE)
    CI_upper <- exp(row$estimate + 1.96 * row$SE)
    sig      <- ifelse(CI_lower > 1 | CI_upper < 1, "*", "ns")

    cat(sprintf(
      "  %s: %.2f %s (1 SD) -> OR = %.2f, 95%% CI [%.2f, %.2f] (%s)\n",
      labels_group[i], sd_x, units_x, OR, CI_lower, CI_upper, sig
    ))

    data.frame(level = labels_group[i], OR, CI_lower, CI_upper, sig)
  })

  invisible(do.call(rbind, results))
}



# Interaction plot function
plot_interaction <- function(model, var_x, var_group, vals_group, labels_group,
                             data, scaling_params,
                             xlabel, outfile, xlim = NULL, x_breaks = waiver(),
                             x_labels = waiver(), ylim = NULL, legend_title = "MEM score") {
  g      <- get_emm_unscaled(model, var_x, data, scaling_params,
                              var_group, vals_group)
  emm_df <- g$emm
  emm_df$group_label <- factor(emm_df[[var_group]], levels = vals_group, labels = labels_group)

  line_colors <- c("#1E88E5", "black", "#D81B60")
  fill_colors <- c("#1E88E5", "black", "#D81B60")

  mu_x     <- scaling_params[[var_x]]$center
  sd_x     <- scaling_params[[var_x]]$scale
  rug_data <- data[data$actran == 1, ]
  rug_data$x_orig <- rug_data[[var_x]] * sd_x + mu_x

  p <- ggplot(emm_df, aes(x = .data[[var_x]], y = prob,
                          color = group_label, fill = group_label)) +
    geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_rug(data        = rug_data,
             aes(x       = x_orig),
             inherit.aes = FALSE,
             sides       = "b",
             length      = unit(0.03, "npc"),
             alpha       = 0.5,
             color       = "black") +
    scale_color_manual(values = line_colors, name = legend_title) +
    scale_fill_manual( values = fill_colors, name = legend_title) +
    labs(x = xlabel, y = "Predicted probability of nesting") +
    theme_classic(base_size = 14) +
    theme(legend.position = "right",
          legend.title    = element_text(size = 12),
          legend.text     = element_text(size = 11)) +
    scale_x_continuous(breaks = x_breaks, labels = x_labels) +
    coord_cartesian(xlim = xlim, ylim = ylim)

  ggsave(outfile, p, width = 6, height = 4, dpi = 300)
  return(g$sd)
}



## Interaction plots + OR text, matched to final_model:
## broad_mems:aspect_cos, broad_mems:slope_mean, moderate_mems:dtm_mean,
## moderate_mems:aspect_cos, moderate_mems:marsh_mean

broad_range    <- range(selected_scales[km_labels == "broad"])
moderate_range <- range(selected_scales[km_labels == "moderate"])
fine_range     <- range(selected_scales[km_labels == "fine"])

# Moderator levels: 10th, 50th, 90th percentiles of the raw composite
mem_levels <- function(var_group) {
  raw <- model_data[[var_group]] * scaling_params[[var_group]]$scale +
    scaling_params[[var_group]]$center
  as.numeric(quantile(raw, c(0.10, 0.50, 0.90)))
}

broad_lab    <- paste(round(broad_range[1]),    "to", round(broad_range[2]),    "m")
moderate_lab <- paste(round(moderate_range[1]), "to", round(moderate_range[2]), "m")
level_labels <- c("Low", "Median", "High")

interactions <- list(
  list(var_x = "aspect_cos", var_group = "broad_mems",
       xlabel = "Aspect (south -> north component)", units = "",
       scale_name = "broad-scale", scale_range = broad_lab,
       legend_title = "Broad-scale\nMEM score",
       xlim = NULL,
       file = "plots/interaction_broad_aspect_cos.pdf"),
  list(var_x = "slope_mean", var_group = "broad_mems",
       xlabel = "Slope (degrees)", units = "degrees",
       scale_name = "broad-scale", scale_range = broad_lab,
       legend_title = "Broad-scale\nMEM score",
       xlim = NULL,
       file = "plots/interaction_broad_slope_mean.pdf"),
  list(var_x = "dtm_mean", var_group = "moderate_mems",
       xlabel = "Elevation (m)", units = "m",
       scale_name = "moderate-scale", scale_range = moderate_lab,
       legend_title = "Moderate-scale\nMEM score",
       xlim = NULL,
       file = "plots/interaction_moderate_dtm_mean.pdf"),
  list(var_x = "aspect_cos", var_group = "moderate_mems",
       xlabel = "Aspect (south -> north component)", units = "",
       scale_name = "moderate-scale", scale_range = moderate_lab,
       legend_title = "Moderate-scale\nMEM score",
       xlim = NULL,
       file = "plots/interaction_moderate_aspect_cos.pdf"),
  list(var_x = "marsh_mean", var_group = "moderate_mems",
       xlabel = "Distance to marsh (m)", units = "m",
       scale_name = "moderate-scale", scale_range = moderate_lab,
       legend_title = "Moderate-scale\nMEM score",
       xlim = NULL,
       file = "plots/interaction_moderate_marsh_mean.pdf")
)

for (i in interactions) {
  
  vals_raw    <- mem_levels(i$var_group)
  vals_scaled <- (vals_raw - scaling_params[[i$var_group]]$center) /
    scaling_params[[i$var_group]]$scale
  
  cat(sprintf("%s levels (raw fitted probability): %s\n",
              i$var_group, paste(round(vals_raw, 3), collapse = ", ")))
  
  sd_val <- plot_interaction(model          = final_model,
                             var_x          = i$var_x,
                             var_group      = i$var_group,
                             vals_group     = vals_scaled,
                             labels_group   = level_labels,
                             data           = model_data,
                             scaling_params = scaling_params,
                             xlabel         = i$xlabel,
                             outfile        = i$file,
                             xlim           = i$xlim,
                             legend_title   = i$legend_title)
  
  get_or_interaction(final_model, i$var_x, i$var_group,
                     vals_group     = vals_scaled,
                     labels_group   = level_labels,
                     scaling_params = scaling_params,
                     label_x        = i$xlabel,
                     units_x        = i$units,
                     scale_name     = i$scale_name)
}

# Single predictor plots (interacting partners held at their means)
plot_single <- function(model, var_x, data, scaling_params, xlabel, outfile,
                        xlim = NULL, ylim = NULL, y_breaks = waiver(), units = "") {
  g      <- get_emm_unscaled(model, var_x, data, scaling_params)
  emm_df <- g$emm
  
  mu_x     <- scaling_params[[var_x]]$center
  sd_x     <- scaling_params[[var_x]]$scale
  rug_data <- data[data$actran == 1, ]
  rug_data$x_orig <- rug_data[[var_x]] * sd_x + mu_x
  
  p <- ggplot(emm_df, aes(x = .data[[var_x]], y = prob)) +
    geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "black") +
    geom_line(linewidth = 1.2, color = "black") +
    geom_rug(data        = rug_data,
             aes(x       = x_orig),
             inherit.aes = FALSE,
             sides       = "b",
             length      = unit(0.03, "npc"),
             alpha       = 0.5,
             color       = "black") +
    labs(x = xlabel, y = "Predicted probability of nesting") +
    theme_classic(base_size = 14) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(xlim = xlim, ylim = ylim)
  ggsave(outfile, p, width = 6, height = 4)
  get_or(model, var_x, g$sd, xlabel, units)
}
plot_single_mem <- function(model, var_x, data, xlabel, outfile,
                            xlim = NULL, ylim = NULL, y_breaks = waiver()) {
  grid_x <- seq(min(data[[var_x]]), max(data[[var_x]]), length.out = 100)
  emm_df <- as.data.frame(emmeans(model, reformulate(var_x), type = "response",
                                  at = setNames(list(grid_x), var_x)))
  
  rug_data <- data[data$actran == 1, ]
  
  p <- ggplot(emm_df, aes(x = .data[[var_x]], y = prob)) +
    geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "black") +
    geom_line(linewidth = 1.2, color = "black") +
    geom_rug(data        = rug_data,
             aes(x       = .data[[var_x]]),
             inherit.aes = FALSE,
             sides       = "b",
             length      = unit(0.03, "npc"),
             alpha       = 0.5,
             color       = "black") +
    labs(x = xlabel, y = "Predicted probability of nesting") +
    theme_classic(base_size = 14) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(xlim = xlim, ylim = ylim)
  ggsave(outfile, p, width = 6, height = 4)
  
  get_or(model, var_x, sd = 1, label = xlabel)  # var_x already in SD units
}

plot_single(final_model, "dtm_mean", model_data, scaling_params,
            "Elevation (m)", "plots/predicted_dtm_mean.pdf",
            units = "m")
plot_single_mem(final_model, "broad_mems", model_data,
                "Broad-scale MEM score\n(z, fitted probability)",
                "plots/predicted_broad_mems.pdf")
plot_single_mem(final_model, "moderate_mems", model_data,
                "Moderate-scale MEM score\n(z, fitted probability)",
                "plots/predicted_moderate_mems.pdf")
plot_single_mem(final_model, "fine_mems", model_data,
                "Fine-scale MEM score\n(z, fitted probability)",
                "plots/predicted_fine_mems.pdf")


# Save
source_rdata <- "gbnerr_mapping_analysis_20261103.rdata"

save(list = c(
  "datum", "dat", "xy_coords", "final_thresh", "final_indices",
  "final_dbmem", "scale_vars", "scaling_params", "rda_full",
  "rda_selected", "model_data", "model_data_unscaled",
  "final_model", "main_model",
  "broad_glm", "moderate_glm", "fine_glm",
  "broad_mems", "fine_mems", "moderate_mems",
  "broad_link", "moderate_link", "fine_link",
  "broad_z", "moderate_z", "fine_z",
  "broad_mem_indices", "moderate_mem_indices", "fine_mem_indices",
  "final_coords", "moran_values", "mem_numbers",
  "selected_mem_names", "selected_mem_nums", "selected_scales", "km_labels",
  "sig_mems", "mem_composites",
  "broad_range", "moderate_range", "fine_range",
  "var_labels", "interactions", "mem_levels",
  "plot_mem", "plot_composite", "plot_hab", "plot_single", "plot_single_mem",
  "get_emm_unscaled", "get_or", "get_or_interaction", "plot_interaction",
  "run_info", "session_info", "source_rdata"
),
file = "gbnerr_visualization_objects_20261103.rdata")
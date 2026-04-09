## CODE TO CREATE INDIVIDUAL AND COMPOSITE MEM PLOTS AND SKREE PLOT

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/Library/Mobile Documents/com~apple~CloudDocs/Desktop/NestSiteChoice_Manu/map_manu_code")

# Load data
load("gbnerr_mapping_analysis_2023_only.rdata")
#load("gbnerr_visualization_objects.rdata")

# Load packages
library(ggplot2)
library(emmeans)
library(gridExtra)

## Created unscaled model_data object for visuals
model_data_unscaled <- model_data

for (var in scale_vars) {
  model_data_unscaled[[paste0(var, "_unscaled")]] <- 
    model_data[[var]] * scaling_params[[var]]$scale + scaling_params[[var]]$center
}

# Extract Moran's I
moran_values <- attr(final_dbmem, "values")
mem_numbers <- 1:length(moran_values)

# Vector of significant MEM names and numbers
selected_mem_names <- c("MEM6","MEM9","MEM4","MEM63","MEM148","MEM27","MEM151","MEM1",
                        "MEM17","MEM54","MEM182","MEM123","MEM172","MEM74","MEM23",
                        "MEM198","MEM85","MEM102","MEM155","MEM203","MEM225","MEM208","MEM14")
sig_mems <- as.numeric(sub("MEM", "", selected_mem_names))
sig_mems <- sort(sig_mems)





## Used vs. Available comparison boxplots

# Create unscaled dataset for plotting
plot_data_unscaled <- model_data_unscaled

# Add a readable label for actran
plot_data_unscaled$site_type <- factor(plot_data_unscaled$actran, 
                                       levels = c(0, 1),
                                       labels = c("Available", "Used"))

# Create custom variable labels with units
var_labels <- c(
  broad_mems_unscaled = "Broad-scale spatial\nstructure",
  moderate_mems_unscaled = "Moderate-scale spatial\nstructure", 
  fine_mems_unscaled = "Fine-scale spatial\nstructure",
  chm_mean_unscaled = "Vegetation height (m)",
  chm_stdev_unscaled = "Vegetation complexity\n(SD of height, m)",
  dtm_mean_unscaled = "Elevation (m)",
  marsh_mean_unscaled = "Distance to marsh (m)",
  slope_mean_unscaled = "Slope (degrees)",
  aspect_sin_unscaled = "Aspect (west → east)",
  aspect_cos_unscaled = "Aspect (south → north)"
)

# Create individual plots
plot_list <- list()
vars_to_plot <- c("broad_mems_unscaled", "moderate_mems_unscaled", "fine_mems_unscaled", 
                  "chm_mean_unscaled", "chm_stdev_unscaled", "dtm_mean_unscaled", "marsh_mean_unscaled",
                  "slope_mean_unscaled", "aspect_sin_unscaled", "aspect_cos_unscaled")

for(var in vars_to_plot) {
  p <- ggplot(plot_data_unscaled, aes(x = site_type, y = .data[[var]], fill = site_type)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.15, size = 0.8) +
    scale_fill_manual(values = c("Available" = "gray70", "Used" = "white")) +
    labs(x = "", y = var_labels[var]) +
    theme_classic(base_size = 20) +
    theme(legend.position = "none",
          axis.title.y = element_text(size = 15),
          plot.margin = margin(5, 5, 5, 5))
  plot_list[[var]] <- p
}

# Combine into grid (4x3 with 10 plots, last 2 cells empty)
invisible(combined_plot <- grid.arrange(
  plot_list$broad_mems_unscaled,
  plot_list$moderate_mems_unscaled,
  plot_list$fine_mems_unscaled,
  plot_list$chm_mean_unscaled,
  plot_list$chm_stdev_unscaled,
  plot_list$dtm_mean_unscaled,
  plot_list$marsh_mean_unscaled,
  plot_list$slope_mean_unscaled,
  plot_list$aspect_sin_unscaled,
  plot_list$aspect_cos_unscaled,
  ncol = 3, nrow = 4
))

ggsave("plots/used_vs_available_comparison_grid_unscaled.png", combined_plot,
       width = 12, height = 14, dpi = 300)
message("Saved: used_vs_available_comparison_grid_unscaled.png")






## Skree plot code
# Extract the numbers (strip the "MEM")
sig_MEM <- as.numeric(sub("MEM", "", selected_mem_names))

png("plots/skree_plot.png", width = 5, height = 5, units = "in", res = 300)

# Plot Moran's I per MEM
plot(mem_numbers, moran_values,
     type = "p", pch = 1, cex = 0.8,
     xlab = "MEM number", ylab = "Moran's I")

# Highlight significant MEMs
points(sig_MEM, moran_values[sig_MEM],
       pch = 19, col = "red", cex = 1.2)

# Can't get the labels present correctly, so I left them out
#text(sig_MEM, moran_values[sig_MEM],
#     labels = sig_MEM, pos = 4, cex = 0.7, col = "red")

dev.off()






## Individual MEM maps

plot_mem <- function(mem_index, coords, mem_matrix, data) {
  df <- data.frame(
    x = coords[,1],
    y = coords[,2],
    value = mem_matrix[, mem_index],
    used = data$actran
  )
  
  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    # Base MEM points
    geom_point(aes(color = value), size = 0.4) +
    # Overlay nest sites (black dots)
    geom_point(data = subset(df, used == 1),
        shape = 21,          
        fill = NA,      
        color = "black",     
        size = 2,          
        stroke = 0.1
    ) +         
    scale_color_gradient2(
      low = "#1E88E5", mid = "white", high = "#D81B60",
      midpoint = 0,
      name = "MEM loading"
    ) +
    coord_equal()
}

# Loop through and save each MEM plot
for (mem in sig_mems) {
  png_filename <- paste0("plots/MEM", mem, "_plot.png")
  png(png_filename, width = 6, height = 4, units = "in", res = 300, bg = "transparent")
  print(plot_mem(mem, final_coords, final_dbmem, model_data_unscaled))
  dev.off()
  message("Saved ", png_filename)
}






## Composite (broad, medium, fine) MEM maps

# Combine into one data frame
mem_composites <- data.frame(
  x = final_coords[,1],
  y = final_coords[,2],
  broad = broad_mems,
  moderate = moderate_mems,
  fine = fine_mems,
  used = model_data_unscaled$actran
)

# Composite plotting function
plot_composite <- function(df, column_name, title) {
  ggplot(df, aes(x = x, y = y)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    geom_point(aes(color = .data[[column_name]]), size = 0.4) +
    scale_color_gradient2(
      low = "#1E88E5", mid = "white", high = "#D81B60",
      midpoint = 0,
      name = "MEM loading"
    ) +
    # Overlay hollow circles for used nest sites
    geom_point(
      data = subset(df, used == 1),
      shape = 21, fill = NA, color = "black",
      size = 2,
      stroke = 0.1
    ) +
    coord_equal()
}

# Define plot settings
composite_list <- list(
  broad = "Broad-scale MEM",
  moderate = "Moderate-scale MEM",
  fine = "Fine-scale MEM"
)

# Loop through and save plots
for (mem_type in names(composite_list)) {
  title <- composite_list[[mem_type]]
  filename <- paste0("plots/Composite_MEM_", mem_type, ".png")
  png(filename, width = 6, height = 4, units = "in", res = 300, bg = "transparent")
  print(plot_composite(mem_composites, mem_type, title))
  message("Saved ", filename)
  dev.off()
}






## Habitat variable maps

## Plot individual mems
library(ggplot2)
plot_hab <- function(var) {
  df <- data.frame(
    x = model_data_unscaled[,3],
    y = model_data_unscaled[,4],
    value = model_data_unscaled[, var],
    used = model_data_unscaled$actran
  )
  ggplot(df, aes(x = x, y = y))+
    theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA)) +
    # Base MEM points
    geom_point(aes(color = value), size = 0.4) +
    # Overlay nest sites (black dots)
    geom_point(data = subset(df, used == 1),
        shape = 21,          
        fill = NA,      
        color = "black",     
        size = 2,          
        stroke = 0.1
    ) +         
    scale_color_gradient2(
      low = "#004D40", mid = "white", high = "#07FF13",
      midpoint = 0,
      name = var
    ) +
    coord_equal()
}

habs <- c("aspect_cos_unscaled", "marsh_mean_unscaled", "chm_stdev_unscaled", "aspect_sin_unscaled")

# Loop through and save each plot
for (hab in habs) {
  png_filename <- paste0("plots/hab_", hab, "_plot_map.png")
  png(png_filename, width = 6, height = 4, units = "in", res = 300, bg = "transparent")
  print(plot_hab(hab))
  dev.off()
  message("Saved ", png_filename)
}





## Predicted nesting probability plots (single-predictor and interactions)

# Helper functions using saved scaling_params

plot_emm <- function(df, xvar, yvar = "prob", lcl = "asymp.LCL", ucl = "asymp.UCL",
                     color = "black", fill = "gray80", xlabel = "", ylabel = "",
                     savefile = NULL, width = 6, height = 4) {
  p <- ggplot(df, aes_string(x = xvar, y = yvar)) +
    geom_line(size = 1.2, color = color) +
    geom_ribbon(aes_string(ymin = lcl, ymax = ucl), alpha = 0.2, fill = fill) +
    labs(x = xlabel, y = ylabel) +
    theme_classic(base_size = 14)
  if (!is.null(savefile)) ggsave(savefile, p, width = width, height = height, dpi = 300)
  p
}

# Unified function: handles both single predictors and interactions
get_emm_unscaled <- function(model, var_x, data, indices, scaling_params, 
                             var_group = NULL, vals_group = NULL, n = 100) {
  # Back-transform x variable
  mu_x <- scaling_params[[var_x]]$center
  sd_x <- scaling_params[[var_x]]$scale
  
  grid_x <- seq(min(data[[var_x]]), max(data[[var_x]]), length.out = n)
  
  # Build emmeans call
  if (is.null(var_group)) {
    # Single predictor
    emm <- as.data.frame(emmeans(model, reformulate(var_x), type = "response",
                                 at = setNames(list(grid_x), var_x)))
  } else {
    # Interaction
    emm <- as.data.frame(emmeans(model, reformulate(c(var_x, var_group)), 
                                 type = "response",
                                 at = setNames(list(grid_x, vals_group), 
                                              c(var_x, var_group))))
  }
  
  # Back-transform x to original scale
  emm[[var_x]] <- emm[[var_x]] * sd_x + mu_x
  
  list(emm = emm, mu = mu_x, sd = sd_x)
}

# OR and CI calculation
get_or <- function(model, var, sd, label) {
  contrast_vals <- setNames(list(c(0, 1)), var)
  emm_pair <- as.data.frame(contrast(emmeans(model, reformulate(var), at = contrast_vals),
                                    "revpairwise", type = "link"))
  OR <- exp(emm_pair$estimate)
  CI_lower <- exp(emm_pair$estimate - 1.96 * emm_pair$SE)
  CI_upper <- exp(emm_pair$estimate + 1.96 * emm_pair$SE)

  cat(sprintf(
    "A %.2f-unit (1 SD) increase in %s corresponds to %.1f%% %s odds of nesting (OR = %.2f; 95%% CI = %.2f to %.2f).\n",
    sd, label, abs((OR - 1) * 100), ifelse(OR >= 1, "higher", "lower"), OR, CI_lower, CI_upper
  ))
  invisible(data.frame(OR, CI_lower, CI_upper))
}


# Single-predictor plots
vars <- list(
  list(name = "marsh_mean", label = "Distance from the marsh edge", 
       xlabel = "Distance to marsh (m)", file = "plots/predicted_marsh_distance.png"),
  list(name = "chm_stdev", label = "Vegetation complexity", 
       xlabel = "Vegetation complexity (SD of height, m)", file = "plots/predicted_chm_stdev.png"),
  list(name = "aspect_sin", label = "Aspect (east-west)", 
       xlabel = "Aspect (west → east component)", file = "plots/predicted_aspect_sin.png"),
  list(name = "fine_mems", label = "Fine-scale spatial autocorrelation", 
       xlabel = "Fine-scale spatial autocorrelation loadings", file = "plots/predicted_fine_mems.png"),
  list(name = "moderate_mems", label = "Moderage-scale spatial autocorrelation", 
       xlabel = "Moderate-scale spatial autocorrelation loadings", file = "plots/predicted_moderate_mems.png")
)

for (v in vars) {
  g <- get_emm_unscaled(final_model, v$name, model_data, final_indices, scaling_params)
  plot_emm(g$emm, v$name, color = "black", fill = "black",
           xlabel = v$xlabel, ylabel = "Predicted probability of nesting",
           savefile = v$file)
  get_or(final_model, v$name, g$sd, v$label)
}

# Interaction plots
plot_interaction <- function(model, var_x, var_group, vals_group, labels_group,
                             data, indices, scaling_params,
                             xlabel, outfile) {
  g <- get_emm_unscaled(model, var_x, data, indices, scaling_params,
                        var_group, vals_group)
  emm_df <- g$emm
  emm_df$group_label <- factor(emm_df[[var_group]], levels = vals_group, labels = labels_group)
  line_colors <- c("#1E88E5", "black", "#D81B60")
  fill_colors <- c("#1E88E5", "black", "#D81B60")
  p <- ggplot(emm_df, aes_string(x = var_x, y = "prob", color = "group_label", fill = "group_label")) +
    geom_line(size = 1.2) +
    geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, color = NA) +
    scale_color_manual(values = line_colors, name = "Spatial eigenvector\nloadings") +
    scale_fill_manual(values = fill_colors, name = "Spatial eigenvector\nloadings") +
    labs(x = xlabel, y = "Predicted probability of nesting") +
    theme_classic(base_size = 14) +
    theme(legend.position = "right", legend.title = element_text(size = 12),
          legend.text = element_text(size = 11))
  ggsave(outfile, p, width = 6, height = 4, dpi = 300)
  return(g$sd)
}

# Example
interactions <- list(
  list(var_x = "aspect_cos", var_group = "broad_mems", vals_group = c(-1, 0, 1),
       labels_group = c("-1", "0", "+1"),
       xlabel = "Aspect (south → north component)",
       file = "plots/interaction_aspect_cos.png")
)

for (i in interactions) {
  plot_interaction(final_model, i$var_x, i$var_group, i$vals_group, i$labels_group,
                   model_data, final_indices, scaling_params,
                   i$xlabel, i$file)
}

# Save rdata
save(list = c(
  # Original loaded data
  "datum", "dat", "xy_coords", "final_thresh", "final_indices",
  "final_dbmem", "scale_vars", "scaling_params", "rda_full",
  "rda_selected", "model_data", "final_model", "broad_mems",
  "fine_mems", "moderate_mems", "broad_mem_indices",
  "moderate_mem_indices", "fine_mem_indices",
  # MEM objects
  "final_coords", "moran_values",
  "mem_numbers", "selected_mem_names", "sig_mems",
  "mem_composites",
  # Functions
  "plot_mem", "plot_composite", "plot_hab", "plot_emm",
  "get_emm_unscaled", "get_or", "plot_interaction"
),
file = "gbnerr_visualization_objects.rdata")
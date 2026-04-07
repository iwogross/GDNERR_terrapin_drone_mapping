# Clear the environment
rm(list = ls())

# Set working directory
setwd("~/Dropbox/NestSiteChoice_Manu/map_manu_code")

load("gbnerr_mapping_analysis_2023_only.rdata")

# Load necessary packages
library(adespatial)
library(sp)
library(FNN)
library(vegan)

# Import data
datum <- read.csv("gbnerr_all_250920.csv")

# Extract relevant columns
cols2include <- c("nestID", "year", "actran", "depredated", "x", "y", 
                  "chm_mean", "chm_stdev", "dtm_mean", "shore_mean", 
                  "marsh_mean", "aspect_mean", "slope_mean")

dat <- datum[, cols2include]

# Remove rows with missing microhabitat data and all data from 2024
dat <- dat[complete.cases(dat[, 7:13]), ]
dat <- dat[(dat$actran == 1 & dat$year == 2023) | dat$actran == 0, ]

# Reformat data
dat$actran <- as.numeric(dat$actran)
dat$depredated <- as.factor(dat$depredated)
dat$x <- as.numeric(dat$x)
dat$y <- as.numeric(dat$y)
dat$chm_mean <- as.numeric(dat$chm_mean)
dat$chm_stdev <- as.numeric(dat$chm_stdev)
dat$dtm_mean <- as.numeric(dat$dtm_mean)
dat$shore_mean <- as.numeric(dat$shore_mean)
dat$marsh_mean <- as.numeric(dat$marsh_mean)
dat$aspect_mean <- as.numeric(dat$aspect_mean)
dat$slope_mean <- as.numeric(dat$slope_mean)

##print(paste("Total points after cleaning:", nrow(dat)))
##print(paste("Used locations (2023):", sum(dat$actran == 1)))
##print(paste("Available locations:", sum(dat$actran == 0)))

# Stratified subsample from existing random points
used_indices <- which(dat$actran == 1)
available_indices <- which(dat$actran == 0)

# Define grid resolution
grid_size <- 15  # meters
x_range <- range(dat$x)
y_range <- range(dat$y)

# Create stratified sample
available_data <- dat[available_indices, ]

x_breaks <- seq(x_range[1], x_range[2], by = grid_size)
y_breaks <- seq(y_range[1], y_range[2], by = grid_size)

available_data$grid_x <- cut(available_data$x, breaks = x_breaks, labels = FALSE)
available_data$grid_y <- cut(available_data$y, breaks = y_breaks, labels = FALSE)
available_data$grid_id <- paste(available_data$grid_x, available_data$grid_y, sep = "_")
available_data$original_index <- available_indices

# Sample points per grid cell
set.seed(123)
points_per_cell <- 2
stratified_available <- c()

unique_grids <- unique(available_data$grid_id)
unique_grids <- unique_grids[!is.na(unique_grids)]

for(grid in unique_grids) {
  grid_points <- available_data$original_index[available_data$grid_id == grid]
  n_sample <- min(points_per_cell, length(grid_points))
  stratified_available <- c(stratified_available, sample(grid_points, n_sample))
}

final_indices <- c(used_indices, stratified_available)

##print(paste("Final sample size:", length(final_indices)))
##print(paste("Final ratio (used:available):", 
##           round(length(used_indices)/length(stratified_available), 2)))

# Calculate MEMs on final dataset
xy_coords <- cbind(dat$x, dat$y)
final_coords <- xy_coords[final_indices, ]
final_dist_matrix <- dist(final_coords)
final_thresh <- give.thresh(final_dist_matrix)
final_dbmem <- dbmem(final_coords, thresh = final_thresh, MEM.autocor = "positive")

##print(paste("Calculated", ncol(final_dbmem), "MEMs for", nrow(final_dbmem), "points"))

# Forward selection of MEMs
final_response <- dat$actran[final_indices]
rda_full <- rda(final_response ~ ., data = as.data.frame(final_dbmem))
rda_selected <- ordistep(rda(final_response ~ 1, data = as.data.frame(final_dbmem)), 
                        scope = formula(rda_full),
                        direction = "forward",
                        pstep = 1000,
                        Pin = 0.05)

# Extract selected MEMs and calculate scales
selected_mem_names <- labels(terms(rda_selected))
selected_mem_nums <- as.numeric(gsub("MEM", "", selected_mem_names))

eigenvals <- attr(final_dbmem, "values")
coords_dist <- as.matrix(dist(final_coords))
min_dist <- final_thresh
max_dist <- max(coords_dist)
mean_nearest_neighbor <- mean(apply(coords_dist, 1, function(x) min(x[x > 0])))

eigenval_ranks <- rank(-eigenvals)
scales <- max_dist - (eigenval_ranks - 1) * (max_dist - round(min_dist)) / (length(eigenvals) - 1)
selected_scales <- scales[selected_mem_nums]

##print(paste("Selected", length(selected_mem_names), "significant MEMs"))

# Create balanced scale groups using quantiles
scale_quantiles <- quantile(selected_scales, probs = c(0, 1/3, 2/3, 1))

broad_mem_indices <- selected_mem_nums[selected_scales >= scale_quantiles[3]]
moderate_mem_indices <- selected_mem_nums[selected_scales >= scale_quantiles[2] & 
                                         selected_scales < scale_quantiles[3]]
fine_mem_indices <- selected_mem_nums[selected_scales < scale_quantiles[2]]

##print(paste("Broad scale (>", round(scale_quantiles[3]), "m):", length(broad_mem_indices)))
##print(paste("Moderate scale (", round(scale_quantiles[2]), "-", round(scale_quantiles[3]), "m):", length(moderate_mem_indices)))
##print(paste("Fine scale (<", round(scale_quantiles[2]), "m):", length(fine_mem_indices)))

## Calculate MEM averages
##broad_mems <- rowMeans(final_dbmem[, broad_mem_indices, drop = FALSE])
##moderate_mems <- rowMeans(final_dbmem[, moderate_mem_indices, drop = FALSE])
##fine_mems <- rowMeans(final_dbmem[, fine_mem_indices, drop = FALSE])

# Calculate sum of loadings each MEM scale category
broad_mems <- rowSums(final_dbmem[, broad_mem_indices, drop = FALSE])
moderate_mems <- rowSums(final_dbmem[, moderate_mem_indices, drop = FALSE])
fine_mems <- rowSums(final_dbmem[, fine_mem_indices, drop = FALSE])

# Create model dataset
model_data <- data.frame(
  nestID = dat$nestID[final_indices],
  actran = dat$actran[final_indices],
  x = dat$x[final_indices],
  y = dat$y[final_indices],
  broad_mems = broad_mems,
  moderate_mems = moderate_mems,
  fine_mems = fine_mems,
  chm_mean = dat$chm_mean[final_indices],
  chm_stdev = dat$chm_stdev[final_indices],
  dtm_mean = dat$dtm_mean[final_indices],
  marsh_mean = dat$marsh_mean[final_indices],
  aspect_mean = dat$aspect_mean[final_indices],
  slope_mean = dat$slope_mean[final_indices]
)

# Convert aspect to sine/cosine components
model_data$aspect_sin <- sin(model_data$aspect_mean * pi/180)
model_data$aspect_cos <- cos(model_data$aspect_mean * pi/180)

# Scale all predictors

library(adespatial)

# Store scaling parameters before scaling
scale_vars <- c("broad_mems", "moderate_mems", "fine_mems", "chm_mean", "chm_stdev", 
                "dtm_mean", "marsh_mean", "aspect_sin", "aspect_cos", "slope_mean")

# Save the center and scale attributes
scaling_params <- list()
for (var in scale_vars) {
  scaling_params[[var]] <- list(
    center = attr(scale(model_data[[var]]), "scaled:center"),
    scale = attr(scale(model_data[[var]]), "scaled:scale")
  )
}

# Scale
model_data[scale_vars] <- lapply(model_data[scale_vars], scale)

# Full model with all scale × habitat interactions
full_model <- glm(actran ~ 
                 broad_mems + moderate_mems + fine_mems + chm_mean + chm_stdev +
                 dtm_mean + marsh_mean + aspect_sin + aspect_cos + slope_mean +
                 broad_mems:(chm_mean + chm_stdev + dtm_mean + aspect_sin + aspect_cos + slope_mean + marsh_mean) +
                 moderate_mems:(chm_mean + chm_stdev + dtm_mean + aspect_sin + aspect_cos + slope_mean + marsh_mean) +
                 fine_mems:(chm_mean + chm_stdev + dtm_mean + aspect_sin + aspect_cos + slope_mean + marsh_mean),
                 data = model_data, family = binomial)

# Backward stepwise selection
final_model <- step(full_model, direction = "backward", trace = 0)

# Results
summary(final_model)

# Check correlations between predictors in final model  
# Most < |0.2|, chm_mean ~ chm_stdev == |0.76|
cor_matrix <- cor(model_data[, c("broad_mems", "moderate_mems", "fine_mems", "chm_mean", "chm_stdev", 
                                "dtm_mean", "marsh_mean", "aspect_sin", "aspect_cos")])
print(round(cor_matrix, 3))

# Check for variance inflation
library(car)
main_model <- glm(actran ~ broad_mems + moderate_mems + fine_mems + chm_mean +
                  chm_stdev + dtm_mean + marsh_mean + aspect_cos + aspect_sin,
                  data = model_data, family = binomial)

vif(main_model)

save(list = c("datum", "dat", "final_thresh", "final_indices", "final_dbmem", "scale_vars", "scaling_params",
              "rda_full", "rda_selected", "model_data", "final_model", "broad_mems", "fine_mems", "moderate_mems", 
              "broad_mem_indices","moderate_mem_indices","fine_mem_indices"),
     file = "gbnerr_mapping_analysis_2023_only.rdata")
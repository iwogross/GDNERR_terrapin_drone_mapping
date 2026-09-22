# Code to prep spatial and environmental data for binomial glm

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/GDNERR_terrapin_drone_mapping")

# Load data
#load("gbnerr_mapping_analysis_20260921.rdata")

# Load necessary packages
library(adespatial)
library(car)
library(sp)
library(vegan)

# Import data
datum <- read.csv("all_buffs_260506.csv")

# Extract relevant columns
cols2include <- c("nestID", "year", "actran", "depredated", "x", "y",
                  "chm_mean", "chm_stdev", "dtm_mean",
                  "marsh_mean", "aspect_mean", "slope_mean")

dat <- datum[, cols2include]

# Remove rows with missing microhabitat data and all data from 2022
dat <- dat[complete.cases(dat[, 7:12]), ]
dat <- dat[(dat$actran == 1 & dat$year == 2023) | dat$actran == 0, ]

# Reformat data
dat$actran <- as.numeric(dat$actran)
dat$depredated <- as.factor(dat$depredated)
dat$x <- as.numeric(dat$x)
dat$y <- as.numeric(dat$y)
dat$chm_mean <- as.numeric(dat$chm_mean)
dat$chm_stdev <- as.numeric(dat$chm_stdev)
dat$dtm_mean <- as.numeric(dat$dtm_mean)
dat$marsh_mean <- as.numeric(dat$marsh_mean)
dat$aspect_mean <- as.numeric(dat$aspect_mean)
dat$slope_mean <- as.numeric(dat$slope_mean)

print(paste("Total points after cleaning:", nrow(dat)))
print(paste("Used locations (2023):", sum(dat$actran == 1)))
print(paste("Available locations:", sum(dat$actran == 0)))

# Stratified subsample from existing random points
used_indices <- which(dat$actran == 1)
available_indices <- which(dat$actran == 0)
final_indices <- c(used_indices, available_indices)

# Calculate MEMs on final dataset
xy_coords <- cbind(dat$x, dat$y)
final_coords <- xy_coords[final_indices, ]
final_dist_matrix <- dist(final_coords)
final_thresh <- give.thresh(final_dist_matrix)
final_dbmem <- dbmem(final_coords, thresh = final_thresh, MEM.autocor = "positive")

# Forward selection of MEMs
final_response <- dat$actran[final_indices]
rda_full <- rda(final_response ~ ., data = as.data.frame(final_dbmem))
set.seed(42)
rda_selected <- ordistep(rda(final_response ~ 1, data = as.data.frame(final_dbmem)), 
                        scope = formula(rda_full),
                        direction = "forward",
                        pstep = 1000,
                        Pin = 0.05)

# Extract selected MEMs and calculate scales (meter-equivalent grain size)
selected_mem_names <- labels(terms(rda_selected))
selected_mem_nums <- as.numeric(gsub("MEM", "", selected_mem_names))

eigenvals <- attr(final_dbmem, "values")
coords_dist <- as.matrix(dist(final_coords))
min_dist <- final_thresh
max_dist <- max(coords_dist)

eigenval_ranks <- rank(-eigenvals)
scales <- max_dist - (eigenval_ranks - 1) * (max_dist - round(min_dist)) / (length(eigenvals) - 1)
selected_scales <- scales[selected_mem_nums]

# Create mem groups using k-means clustering on scale
set.seed(42)
km <- kmeans(selected_scales, centers = 3, nstart = 25)

# Order cluster labels by mean scale so they map to fine/moderate/broad consistently
km_order <- order(tapply(selected_scales, km$cluster, mean))
km_labels <- factor(km$cluster, levels = km_order, labels = c("fine", "moderate", "broad"))

fine_mem_indices     <- selected_mem_nums[km_labels == "fine"]
moderate_mem_indices <- selected_mem_nums[km_labels == "moderate"]
broad_mem_indices    <- selected_mem_nums[km_labels == "broad"]

# Meter-equivalent grain size ranges for each mem group
broad_range    <- range(selected_scales[km_labels == "broad"])
moderate_range <- range(selected_scales[km_labels == "moderate"])
fine_range     <- range(selected_scales[km_labels == "fine"])

print(paste("Broad scale (", round(broad_range[1]), "-", round(broad_range[2]), "m):", length(broad_mem_indices)))
print(paste("Moderate scale (", round(moderate_range[1]), "-", round(moderate_range[2]), "m):", length(moderate_mem_indices)))
print(paste("Fine scale (", round(fine_range[1]), "-", round(fine_range[2]), "m):", length(fine_mem_indices)))

# Fit scale-specific logistic regressions and extract spatial predictions
broad_df    <- as.data.frame(final_dbmem[, broad_mem_indices,    drop = FALSE])
moderate_df <- as.data.frame(final_dbmem[, moderate_mem_indices, drop = FALSE])
fine_df     <- as.data.frame(final_dbmem[, fine_mem_indices,     drop = FALSE])

broad_glm    <- glm(final_response ~ ., data = broad_df,    family = binomial)
moderate_glm <- glm(final_response ~ ., data = moderate_df, family = binomial)
fine_glm     <- glm(final_response ~ ., data = fine_df,     family = binomial)

broad_mems    <- fitted(broad_glm)
moderate_mems <- fitted(moderate_glm)
fine_mems     <- fitted(fine_glm)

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
                 broad_mems + moderate_mems + fine_mems + chm_stdev + # chm_mean removed from final model due to high correlation with chm_stdev
                 dtm_mean + marsh_mean + aspect_sin + aspect_cos + slope_mean +
                 broad_mems:(chm_stdev + dtm_mean + aspect_sin + aspect_cos + slope_mean + marsh_mean) + # chm_mean removed
                 moderate_mems:(chm_stdev + dtm_mean + aspect_sin + aspect_cos + slope_mean + marsh_mean) + # chm_mean removed
                 fine_mems:(chm_stdev + dtm_mean + aspect_sin + aspect_cos + slope_mean + marsh_mean), # chm_mean removed
                 data = model_data, family = binomial)

# Backward stepwise selection
final_model <- step(full_model, direction = "backward", trace = 0)

# Results
summary(final_model)

# Check correlations between predictors in final model
cor_matrix <- cor(model_data[, c("broad_mems", "moderate_mems", "fine_mems",
                                  "dtm_mean", "marsh_mean", "aspect_cos", "slope_mean")])
print(round(cor_matrix, 3))

main_model <- glm(actran ~ broad_mems + moderate_mems + fine_mems +
                   dtm_mean + marsh_mean + aspect_cos + slope_mean +
                   broad_mems:slope_mean + moderate_mems:aspect_cos + moderate_mems:marsh_mean,
                   data = model_data, family = binomial)

vif(main_model)

save(list = c("datum", "dat", "xy_coords", "final_thresh", "final_coords", "final_indices", "final_dbmem", "scale_vars", "scaling_params",
              "rda_full", "rda_selected", "selected_mem_names", "selected_mem_nums", "selected_scales", "km", "km_labels",
              "model_data", "final_model", "main_model", "broad_mems", "fine_mems", "moderate_mems",
              "broad_mem_indices", "moderate_mem_indices", "fine_mem_indices", "broad_glm", "moderate_glm", "fine_glm"),
     file = "gbnerr_mapping_analysis_20260921.rdata")
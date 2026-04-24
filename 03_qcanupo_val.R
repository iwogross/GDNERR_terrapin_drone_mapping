## Code to validate qCANUPO machine learning habitat classifying algorithm

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/Library/Mobile Documents/com~apple~CloudDocs/Desktop/NestSiteChoice_Manu/map_manu_code")

# Read in training dataset

dattrain <- read.table("full_canupo_train_map_1_5.txt", header = TRUE)
dattrain <- dattrain[, c(1,2,3,7)]
trainlabs <- c("x", "y", "z", "act")
colnames(dattrain) <- trainlabs
dattest <- read.table("full_canupo_test_map_1_5.txt", header = TRUE)
dattest <- dattest[, c(1,2,3,7,8)]
testlabs <- c("x", "y", "z", "obs", "conf")
colnames(dattest) <- testlabs

dattrain$coord_key <- paste(dattrain$x, dattrain$y, dattrain$z, sep="_")
dattest$coord_key <- paste(dattest$x, dattest$y, dattest$z, sep="_")


## Identify whether duplicate dattrain points are identical and be merged with dattest without conflict
## Count occurrences of each coordinate combination in the larger dataset (dattest)
#coord_counts <- table(dattrain$coord_key)
#
## Get only the coordinates that appear more than once
#repeated_coords <- names(coord_counts[coord_counts > 1])
#
## Subset dattest to show only rows with repeated coordinates
#repeated_rows <- dattrain[dattrain$coord_key %in% repeated_coords, ]
#
## Sort by coordinate key to group them together
#repeated_rows <- repeated_rows[order(repeated_rows$coord_key), ]
#
#
## Count how many repeated coords have identical vs conflicting act values
#identical_count <- 0
#conflict_count <- 0
#
#for (coord in repeated_coords) {
#  subset_data <- repeated_rows[repeated_rows$coord_key == coord, ]
#  if (length(unique(subset_data$act)) == 1) {
#    identical_count <- identical_count + 1
#  } else {
#    conflict_count <- conflict_count + 1
#  }
#}
#
#cat("Repeated coordinates with identical act values:", identical_count, "\n")
#cat("Repeated coordinates with conflicting act values:", conflict_count, "\n")

# Remove duplicate coordinates from dattrain
dattrain_dedup <- dattrain[!duplicated(dattrain$coord_key), ]

# Merge deduplicated training dataset with test dataset on coordinate key
dat <- merge(dattrain_dedup, dattest, by = c("coord_key", "x", "y", "z"))

## Remove the temporary coord_key column
dat$coord_key <- NULL


# Now calculate metrics
dat$correct <- (dat$obs == dat$act)

tp_sand <- sum(dat$obs == 1 & dat$act == 1)
tp_veg <- sum(dat$obs == 2 & dat$act == 2)
fp_veg <- sum(dat$obs == 2 & dat$act == 1)
fn_veg <- sum(dat$obs == 1 & dat$act == 2)

# Calculate metrics
accuracy <- sum(dat$correct) / nrow(dat) * 100

precision_sand <- tp_sand / (tp_sand + fn_veg) * 100
recall_sand <- tp_sand / (tp_sand + fp_veg) * 100
f1_sand <- 2 * (precision_sand * recall_sand) / (precision_sand + recall_sand)

precision_veg <- tp_veg / (tp_veg + fp_veg) * 100
recall_veg <- tp_veg / (tp_veg + fn_veg) * 100
f1_veg <- 2 * (precision_veg * recall_veg) / (precision_veg + recall_veg)

# Print results
cat("\nOverall Accuracy:", round(accuracy, 2), "%\n")
cat("\nSAND:\n")
cat("  Precision:", round(precision_sand, 2), "%\n")
cat("  Recall:", round(recall_sand, 2), "%\n")
cat("  F1:", round(f1_sand, 2), "\n")
cat("\nVEGETATION:\n")
cat("  Precision:", round(precision_veg, 2), "%\n")
cat("  Recall:", round(recall_veg, 2), "%\n")
cat("  F1:", round(f1_veg, 2), "\n")

### Results PRE data-processing (low-confidence point removal, outlier removal, etc.)
### SAND:
###   Precision: 97.29 %
###   Recall: 69.86 % # Lots of sand points at base of vegetation were counted as (low-confidence) vegetation
###   F1: 81.32 
### 
### VEGETATION:
###   Precision: 71.18 % # High type 1 error rate at base of veg (should be reduced after cleaning)
###   Recall: 97.45 % 
###   F1: 82.27 
### > 
### > # Confusion matrix
###     Reference
### Test      1      2
###    1 177304   4944
###    2  76512 188956

# Confusion matrix
table(Test = dat$obs, Reference = dat$act)

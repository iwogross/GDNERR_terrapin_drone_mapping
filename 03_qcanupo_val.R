## Code to validate qCANUPO machine learning habitat classifying algorithm

# Clear the environment
rm(list = ls())

# Set working directory
setwd("/Users/iwo/Library/Mobile Documents/com~apple~CloudDocs/Desktop/NestSiteChoice_Manu/map_manu_code")

# Read in training and test datasets
dattrain <- read.table("full_canupo_train_map_1_5.txt", header = TRUE)
dattrain <- dattrain[, c(1, 2, 3, 7)]
colnames(dattrain) <- c("x", "y", "z", "act")

dattest <- read.table("full_canupo_test_map_1_5.txt", header = TRUE)
dattest <- dattest[, c(1, 2, 3, 7, 8)]
colnames(dattest) <- c("x", "y", "z", "obs", "conf")

# Create coordinate keys for merging
dattrain$coord_key <- paste(dattrain$x, dattrain$y, dattrain$z, sep = "_")
dattest$coord_key  <- paste(dattest$x,  dattest$y,  dattest$z,  sep = "_")

# Remove duplicate coordinates from training dataset and merge with test dataset
dattrain_dedup <- dattrain[!duplicated(dattrain$coord_key), ]
dat <- merge(dattrain_dedup, dattest, by = c("coord_key", "x", "y", "z"))
dat$coord_key <- NULL

# Calculate classification metrics
dat$correct <- (dat$obs == dat$act)

tp_sand <- sum(dat$obs == 1 & dat$act == 1)
tp_veg  <- sum(dat$obs == 2 & dat$act == 2)
fp_veg  <- sum(dat$obs == 2 & dat$act == 1)
fn_veg  <- sum(dat$obs == 1 & dat$act == 2)

accuracy       <- sum(dat$correct) / nrow(dat) * 100
precision_sand <- tp_sand / (tp_sand + fn_veg) * 100
recall_sand    <- tp_sand / (tp_sand + fp_veg) * 100
f1_sand        <- 2 * (precision_sand * recall_sand) / (precision_sand + recall_sand)
precision_veg  <- tp_veg / (tp_veg + fp_veg) * 100
recall_veg     <- tp_veg / (tp_veg + fn_veg) * 100
f1_veg         <- 2 * (precision_veg * recall_veg) / (precision_veg + recall_veg)

# Print results
cat("\nOverall Accuracy:", round(accuracy, 2), "%\n")
cat("\nSAND:\n")
cat("  Precision:", round(precision_sand, 2), "%\n")
cat("  Recall:",    round(recall_sand, 2),    "%\n")
cat("  F1:",        round(f1_sand, 2),        "\n")
cat("\nVEGETATION:\n")
cat("  Precision:", round(precision_veg, 2), "%\n")
cat("  Recall:",    round(recall_veg, 2),    "%\n")
cat("  F1:",        round(f1_veg, 2),        "\n")

# Confusion matrix
table(Test = dat$obs, Reference = dat$act)
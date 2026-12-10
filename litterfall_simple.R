# ==============================================================================
# Litterfall prediction - simple version
# Put Total_annual_litterfall_SI.xlsx in the same folder, then run top to bottom.
# ==============================================================================
rm(list = ls())   # start clean: removes old objects left from earlier runs
library(tidyverse)
library(readxl)
library(rpart)
library(ranger)
library(gbm)

set.seed(42)
dir.create("figs", showWarnings = FALSE)

# ==============================================================================
# PHASE 1: CLEANING [abdo]
# ==============================================================================
# Columns A:T only (U:W are empty). The file contains the text "NA" and some
# "#VALUE!" errors, both turned into real NA values here.
DATA_FILE <- "Total_annual_litterfall_SI.xlsx"
if (!file.exists(DATA_FILE)) {
  message("File not found in ", getwd(), " - please select the Excel file.")
  DATA_FILE <- file.choose()          # opens a window to pick the file
}
raw <- read_excel(DATA_FILE, range = cell_cols("A:T"),
                  na = c("", "NA", "#VALUE!"), guess_max = 2000)
cat("Columns read from Excel:", ncol(raw), "(should be 20)\n")
stopifnot(ncol(raw) == 20)

df <- raw %>%
  set_names(c("id", "site", "lat", "lon", "altitude", "mat", "map", "age",
              "dbh", "height", "density", "leaf", "branch", "repro", "total",
              "forest_type", "interval", "trap_size", "source", "origin")) %>%
  filter(!is.na(id)) %>%                        # drop blank rows
  select(-source, -interval, -trap_size) %>%
  distinct(across(-id), .keep_all = TRUE) %>%   # remove duplicate rows
  filter(!is.na(total)) %>%                     # need the target
  mutate(site = as.character(site),
         forest_type = factor(forest_type),
         origin = factor(origin),
         # BUG in the original file: the Reproduction column is the formula
         # =R+S (trap size + source), which gives 0.5, 1 or #VALUE!.
         # Real value = total - leaf - branch (never negative in this data).
         repro = total - leaf - branch)

write_csv(df, "forest_litterfall_clean.csv")   # cleaned file for the team

# leaf/branch/repro add up to total, so using them to predict total would
# leak the answer. Keep them out of the models.
df <- select(df, -leaf, -branch, -repro)
cat("Clean data:", nrow(df), "rows,", length(unique(df$site)), "sites\n")

# ==============================================================================
# PHASE 2: NEW FEATURES + PLOTS [yasmeen]
# ==============================================================================
df <- df %>%
  mutate(mat_x_alt   = mat * altitude / 1000,   # temperature x altitude
         mat_x_map   = mat * map / 1000,        # temperature x rainfall
         log_density = log(density)) %>%
  # dbh, height and density are missing in about half the rows, age in 22%.
  # Flag where they were missing so the models can use that information.
  mutate(across(c(age, dbh, height, density),
                ~ as.integer(is.na(.x)), .names = "{.col}_missing"))

p1 <- ggplot(df, aes(mat, total, colour = forest_type)) + geom_point(size = 2.5) +
  labs(title = "Litterfall vs temperature", x = "MAT (C)", y = "Total (Mg/ha/yr)")
ggsave("figs/total_vs_mat.png", p1, width = 6, height = 4)

p2 <- ggplot(df, aes(map, total, colour = forest_type)) + geom_point(size = 2.5) +
  labs(title = "Litterfall vs rainfall", x = "MAP (mm)", y = "Total (Mg/ha/yr)")
ggsave("figs/total_vs_map.png", p2, width = 6, height = 4)

p3 <- ggplot(df, aes(forest_type, total, fill = origin)) + geom_boxplot() +
  labs(title = "Litterfall by forest type", x = NULL, y = "Total (Mg/ha/yr)")
ggsave("figs/boxplot_forest_type.png", p3, width = 6, height = 4)

# ==============================================================================
# PHASE 3: TRAIN/TEST SPLIT + 2 LAB MODELS [moaaz]
# ==============================================================================
# Split by SITE, not by row: some sites have many rows (same forest, different
# years), and mixing them across train and test would make results look too good.
# Only these columns are used as predictors (nothing else can sneak in)
features   <- c("lat", "lon", "altitude", "mat", "map", "age", "dbh", "height",
                "density", "forest_type", "origin",
                "mat_x_alt", "mat_x_map", "log_density",
                "age_missing", "dbh_missing", "height_missing", "density_missing")
test_sites <- sample(unique(df$site), ceiling(0.2 * length(unique(df$site))))
test  <- df[df$site %in% test_sites, ]
train <- df[!df$site %in% test_sites, ]
# (safety: drop test rows whose category never appears in training)
test  <- test[test$origin %in% train$origin &
                test$forest_type %in% train$forest_type, ]

# fill missing numbers with the TRAIN median
for (v in features[sapply(df[features], is.numeric)]) {
  m <- median(train[[v]], na.rm = TRUE)
  train[[v]][is.na(train[[v]])] <- m
  test[[v]][is.na(test[[v]])]   <- m
}
train <- train[, c("total", features)]
test  <- test[,  c("total", features)]

rmse <- function(obs, pred) sqrt(mean((obs - pred)^2))
mae  <- function(obs, pred) mean(abs(obs - pred))
r2   <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)

# Model 1: linear regression
lm_fit  <- lm(total ~ ., data = train)
lm_pred <- suppressWarnings(predict(lm_fit, test))

# Model 2: decision tree
tree_fit  <- rpart(total ~ ., data = train, control = rpart.control(minsplit = 6))
tree_pred <- predict(tree_fit, test)

# ==============================================================================
# PHASE 4: 2 AI-ASSISTED MODELS + ABLATION [tarek]
# ==============================================================================
# Model 3: random forest
rf_fit  <- ranger(total ~ ., data = train, num.trees = 500, seed = 42)
rf_pred <- predict(rf_fit, test)$predictions

# Model 4: gradient boosting
gbm_fit  <- gbm(total ~ ., data = train, distribution = "gaussian",
                n.trees = 300, interaction.depth = 2, shrinkage = 0.05,
                n.minobsinnode = 3, verbose = FALSE)
gbm_pred <- predict(gbm_fit, test, n.trees = 300)

# 4-model results table
preds <- list("Linear Regression" = lm_pred, "Decision Tree" = tree_pred,
              "Random Forest" = rf_pred, "Gradient Boosting" = gbm_pred)

results <- tibble(
  model = names(preds),
  RMSE  = sapply(preds, rmse, obs = test$total),
  MAE   = sapply(preds, mae,  obs = test$total),
  R2    = sapply(preds, r2,   obs = test$total)
) %>% arrange(RMSE)
print(results)
write_csv(results, "results_table.csv")

# Ablation: drop one feature at a time, refit random forest, see how RMSE changes
base_rmse <- rmse(test$total, rf_pred)

ablation <- map_dfr(features, function(f) {
  keep <- setdiff(names(train), f)
  fit  <- ranger(total ~ ., data = train[keep], num.trees = 500, seed = 42)
  tibble(dropped = f,
         RMSE = rmse(test$total, predict(fit, test[keep])$predictions)) %>%
    mutate(change = RMSE - base_rmse)    # positive = model got worse
}) %>% arrange(desc(change))
print(ablation)
write_csv(ablation, "ablation_table.csv")

# ==============================================================================
# PHASE 5: FINAL PLOTS [seif]
# ==============================================================================
p_models <- ggplot(results, aes(reorder(model, RMSE), RMSE, fill = model)) +
  geom_col(show.legend = FALSE) +
  labs(title = "Model comparison (lower is better)", x = NULL, y = "RMSE")
ggsave("figs/model_comparison.png", p_models, width = 6, height = 4)

pred_df <- map_dfr(names(preds), ~ tibble(model = .x, obs = test$total, pred = preds[[.x]]))
p_obs <- ggplot(pred_df, aes(obs, pred)) +
  geom_abline(linetype = 2) + geom_point(colour = "darkorange", size = 2) +
  facet_wrap(~ model) +
  labs(title = "Observed vs predicted (test set)", x = "Observed", y = "Predicted")
ggsave("figs/observed_vs_predicted.png", p_obs, width = 7, height = 6)

p_abl <- ggplot(ablation, aes(reorder(dropped, change), change)) +
  geom_col(fill = "steelblue") + coord_flip() +
  labs(title = "Ablation: RMSE change when a feature is dropped",
       x = NULL, y = "Change in RMSE (positive = worse without it)")
ggsave("figs/ablation.png", p_abl, width = 6, height = 5)

cat("Done. See figs/, results_table.csv and ablation_table.csv\n")
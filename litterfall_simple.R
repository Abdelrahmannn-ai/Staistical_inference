rm(list = ls())  
library(rpart)
library(ranger)
library(gbm)
library(tidyverse)
library(readxl)


file <- "Total_annual_litterfall_SI.xlsx"
if (!file.exists(file)) file <- file.choose() 
raw <- read_excel(file, range = cell_cols("A:T"), guess_max = 2000,
                  na = c("", "NA", "#VALUE!"))
glimpse(raw)
df <- raw %>%
  set_names(c("id", "site", "lat", "lon", "altitude", "mat", "map", "age",
              "dbh", "height", "density", "leaf", "branch", "repro", "total",
              "forest_type", "interval", "trap_size", "source", "origin")) %>%
  select(-source, -interval, -trap_size) %>%   # not need these
  filter(!is.na(id))
df <- df %>%
  mutate(site = as.character(site),
         forest_type = factor(str_squish(forest_type)),
         origin = factor(str_squish(origin)))
n_before <- nrow(df)
df <- distinct(df, across(-id), .keep_all = TRUE)
dup <- n_before - nrow(df)

df <- df %>% mutate(repro = pmax(total - leaf - branch, 0))


no_total <- sum(is.na(df$total))
df <- filter(df, !is.na(total))


na_report <- tibble(column = names(df),
                    n_NA = colSums(is.na(df)),
                    pct_NA = round(100 * colMeans(is.na(df)), 1)) %>%
  arrange(desc(n_NA))
print(na_report)

write_csv(df, "forest_litterfall_clean.csv")
saveRDS(df, "forest_litterfall_clean.rds")
write_csv(na_report, "missingness_report.csv")

note <- c(
  "WHAT ABDO DID",
  paste("Rows read:", nrow(raw)),
  paste("Duplicate rows thrown:", dup),
  paste("Rows with no total thrown:", no_total),
  "Columns thrown: source, interval, trap_size (not predictors)",
  "Repro column fixed: total - leaf - branch (Excel formula was broken)",
  "Missing stay NA. Fill later in model, train data only.",
  paste("Final:", nrow(df), "rows,", ncol(df), "columns")
)
writeLines(note, "cleaning_note.txt")
cat(note, sep = "\n")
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
features   <- c("lat", "lon", "altitude", "mat", "map", "age", "dbh", "height",
                "density", "forest_type", "origin",
                "mat_x_alt", "mat_x_map", "log_density",
                "age_missing", "dbh_missing", "height_missing", "density_missing")
test_sites <- sample(unique(df$site), ceiling(0.2 * length(unique(df$site))))
test  <- df[df$site %in% test_sites, ]
train <- df[!df$site %in% test_sites, ]
test  <- test[test$origin %in% train$origin &test$forest_type %in% train$forest_type, ]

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
# Model 3: random forest
rf_fit  <- ranger(total ~ ., data = train, num.trees = 500, seed = 42)
rf_pred <- predict(rf_fit, test)$predictions

# Model 4: gradient boosting
gbm_fit  <- gbm(total ~ ., data = train, distribution = "gaussian",
                n.trees = 300, interaction.depth = 2, shrinkage = 0.05,n.minobsinnode = 3, verbose = FALSE)
gbm_pred <- predict(gbm_fit, test, n.trees = 300)

# Models results table
preds <- list("Linear Regression" = lm_pred, "Decision Tree" = tree_pred,
              "Random Forest" = rf_pred, "Gradient Boosting" = gbm_pred)

results <- tibble(
  model = names(preds),RMSE  = sapply(preds, rmse, obs = test$total),
  MAE   = sapply(preds, mae,  obs = test$total),R2    = sapply(preds, r2,   obs = test$total)) %>% arrange(RMSE)
print(results)
write_csv(results, "results_table.csv")

# Ablation table
base_rmse <- rmse(test$total, rf_pred)
ablation <- map_dfr(features, function(f) {
  keep <- setdiff(names(train), f)
  fit  <- ranger(total ~ ., data = train[keep], num.trees = 500, seed = 42)
  tibble(dropped = f,RMSE = rmse(test$total, predict(fit, test[keep])$predictions)) %>%
    mutate(change = RMSE - base_rmse)   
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
# ============================================================
# LITTERFALL PROJECT - full script (clean -> plots -> models)
# Run with Source (Ctrl+Shift+Enter). Do not run line by line.
# ============================================================
rm(list = ls())
library(readxl)
library(tidyverse)
library(rpart)
library(ranger)
library(gbm)

input_file <- "Total_annual_litterfall_SI.xlsx"   # <- change this
if (!file.exists(input_file)) input_file <- file.choose()

dir.create("clean_data", showWarnings = FALSE)
dir.create("figs", showWarnings = FALSE)
set.seed(42)

# ---------- 1. LOAD ----------
dat <- as.data.frame(read_excel(input_file, col_types = "text"))
names(dat) <- c("id", "site", "latitude", "longitude", "altitude", "mat", "map",
                "age", "dbh", "height", "density", "leaf", "branch", "repro",
                "total", "forest_type", "interval", "trap_size", "source",
                "stand_origin")
cat("Loaded:", nrow(dat), "rows,", ncol(dat), "columns\n")

# ---------- 2. CLEAN ----------
cleaning_log <- data.frame(what = character(), detail = character())
note <- function(what, detail) cleaning_log[nrow(cleaning_log) + 1, ] <<- c(what, detail)

# spaces and error text -> NA
dat[] <- lapply(dat, function(x) {
  x <- trimws(x)
  x[tolower(x) %in% c("", "na", "n/a", "-", "?", "#value!", "#n/a")] <- NA
  x
})
note("missing values", "'#VALUE!' and blanks set to NA")

# text -> numbers
dat$trap_size[which(dat$trap_size == "0.6-1")] <- "0.8"
note("trap_size", "range 0.6-1 changed to 0.8")
num <- c("id", "site", "latitude", "longitude", "altitude", "mat", "map", "age",
         "dbh", "height", "density", "leaf", "branch", "repro", "total", "trap_size")
dat[num] <- lapply(dat[num], as.numeric)
dat$start_year   <- as.numeric(substr(dat$interval, 1, 4))
dat$forest_type  <- factor(dat$forest_type)
dat$stand_origin <- factor(dat$stand_origin)
note("interval", "mixed text changed to number start_year")

# repro copy of trap_size = bad data
copied <- !is.na(dat$repro) & !is.na(dat$trap_size) & dat$repro == dat$trap_size
dat$repro[copied] <- NA
note("repro", paste(sum(copied), "values same as trap_size set to NA"))

# bad rows
dup <- duplicated(dat[, names(dat) != "id"])
note("rows removed", paste(sum(dup), "duplicate rows"))
dat <- dat[!dup, ]
bad <- is.na(dat$total) | dat$total <= 0
note("rows removed", paste(sum(bad), "rows with bad total"))
dat <- dat[!bad, ]

# bad columns
drop <- c("id", "interval", "source", "leaf", "branch", "repro")
note("columns removed", "id, interval, source (93% empty), leaf/branch/repro (part of total = leak)")
dat <- dat[, !(names(dat) %in% drop)]
miss <- colMeans(is.na(dat))
too_many <- names(miss)[miss > 0.60]
if (length(too_many) > 0) {
  note("columns removed", paste(too_many, "- over 60% missing"))
  dat <- dat[, !(names(dat) %in% too_many)]
}

# fill holes with median of forest type, mark them with _was_missing
for (col in c("age", "dbh", "height", "density", "trap_size", "start_year")) {
  if (!col %in% names(dat) || !anyNA(dat[[col]])) next
  dat[[paste0(col, "_was_missing")]] <- as.integer(is.na(dat[[col]]))
  med <- ave(dat[[col]], dat$forest_type, FUN = function(x) median(x, na.rm = TRUE))
  med[is.na(med)] <- median(dat[[col]], na.rm = TRUE)
  note("imputed", paste(sum(is.na(dat[[col]])), "values in", col))
  dat[[col]][is.na(dat[[col]])] <- med[is.na(dat[[col]])]
}

# new features
dat <- dat %>%
  mutate(mat_x_alt    = mat * altitude / 1000,
         mat_x_map    = mat * map / 1000,
         log_density  = log(density))

rownames(dat) <- NULL
saveRDS(dat, "clean_data/litterfall_clean.rds")
write.csv(dat, "clean_data/litterfall_clean.csv", row.names = FALSE)
write.csv(cleaning_log, "clean_data/cleaning_log.csv", row.names = FALSE)
cat("Clean:", nrow(dat), "rows,", ncol(dat), "columns. Missing left:", sum(is.na(dat)), "\n")

# ---------- 3. PLOTS ----------
vars <- c(mat = "MAT (C)", map = "MAP (mm)", altitude = "Altitude (m)",
          age = "Age (years)", dbh = "DBH (cm)", height = "Height (m)",
          density = "Density (trees/ha)")
for (v in names(vars)) {
  flag <- paste0(v, "_was_missing")
  keep <- if (flag %in% names(dat)) dat[[flag]] == 0 else rep(TRUE, nrow(dat))  # real points only
  png(paste0("figs/total_vs_", v, ".png"), 1800, 1200, res = 300)
  plot(dat[[v]][keep], dat$total[keep], col = "blue", pch = 19,
       main = paste("Litterfall vs", vars[[v]]), xlab = vars[[v]], ylab = "Total (Mg/ha/yr)")
  dev.off()
}

png("figs/boxplot_forest_type.png", 1800, 1200, res = 300)
boxplot(total ~ forest_type, data = dat, col = "lightblue",
        main = "Litterfall by Forest Type", xlab = "Forest Type", ylab = "Total (Mg/ha/yr)")
dev.off()

png("figs/boxplot_origin.png", 1800, 1200, res = 300)
boxplot(total ~ stand_origin, data = dat, col = "lightgreen",
        main = "Litterfall by Stand Origin", xlab = "Stand Origin", ylab = "Total (Mg/ha/yr)")
dev.off()

# ---------- 4. CORRELATION ----------
num_data <- dat[, setdiff(names(dat)[sapply(dat, is.numeric)], "site")]
num_data <- num_data[, sapply(num_data, function(x) sd(x) > 0)]
cor_matrix <- cor(num_data, use = "pairwise.complete.obs")
print(round(cor_matrix, 2))
write.csv(round(cor_matrix, 3), "clean_data/correlation_matrix.csv")
print(sort(round(cor_matrix[, "total"], 2), decreasing = TRUE))

# ---------- 5. TRAIN / TEST SPLIT (by site) ----------
# same site never in both train and test
features   <- setdiff(names(dat), c("total", "site"))
test_sites <- sample(unique(dat$site), ceiling(0.2 * length(unique(dat$site))))
test  <- dat[dat$site %in% test_sites, ]
train <- dat[!dat$site %in% test_sites, ]
test  <- test[test$stand_origin %in% train$stand_origin &
                test$forest_type  %in% train$forest_type, ]
train <- droplevels(train[, c("total", features)])
test  <- test[, c("total", features)]
for (v in names(train)[sapply(train, is.factor)])
  test[[v]] <- factor(test[[v]], levels = levels(train[[v]]))
cat("Train:", nrow(train), "rows. Test:", nrow(test), "rows.\n")

rmse <- function(obs, pred) sqrt(mean((obs - pred)^2))
mae  <- function(obs, pred) mean(abs(obs - pred))
r2   <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)

# ---------- 6. MODELS ----------
lm_pred   <- suppressWarnings(predict(lm(total ~ ., data = train), test))
tree_pred <- predict(rpart(total ~ ., data = train, control = rpart.control(minsplit = 6)), test)
rf_pred   <- predict(ranger(total ~ ., data = train, num.trees = 500, seed = 42), test)$predictions
gbm_fit   <- gbm(total ~ ., data = train, distribution = "gaussian", n.trees = 300,
                 interaction.depth = 2, shrinkage = 0.05, n.minobsinnode = 5, verbose = FALSE)
gbm_pred  <- predict(gbm_fit, test, n.trees = 300)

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

# ---------- 7. ABLATION (drop one feature, refit random forest) ----------
base_rmse <- rmse(test$total, rf_pred)
ablation <- map_dfr(features, function(f) {
  keep <- setdiff(names(train), f)
  fit  <- ranger(total ~ ., data = train[keep], num.trees = 500, seed = 42)
  tibble(dropped = f,
         RMSE    = rmse(test$total, predict(fit, test[keep])$predictions)) %>%
    mutate(change = RMSE - base_rmse)
}) %>% arrange(desc(change))
print(ablation)
write_csv(ablation, "ablation_table.csv")

# ---------- 8. FINAL PLOTS ----------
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

cat("Done. See figs/, clean_data/, results_table.csv, ablation_table.csv\n")
# =============================================================================
# Subgroup analysis: Top-1 Accuracy by Risk Level (Low vs High)
# =============================================================================
# This script performs a three-level meta-analysis separately for Low-risk
# and High-risk groups, then tests for subgroup differences using a mixed-effects
# model with subgroup as moderator.
# Data: Top-1 Accuracy studies with Risk Level == "Low risk" or "High risk".
# Output: Subgroup summary table, subgroup difference test results.

# -------------------- Step 0: Setup --------------------
# Set working directory to the location of this script (if using RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
}
# If not using RStudio, please manually setwd() to the folder containing this script and data.

# Define relative paths
data_file <- "extraction_data.xlsx"   # Rename your Excel file to this, or modify here
output_dir <- "results"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- Step 1: Load required packages --------------------
library(readxl)
library(dplyr)
library(metafor)

# -------------------- Step 2: Read and filter data --------------------
df <- read_excel(data_file, sheet = "Sheet1")

# Keep only Top-1 Accuracy with explicit Low risk or High risk
df_top1 <- df %>%
  filter(`Accuracy Rate Type` == "Top-1 Accuracy",
         `Risk Level` %in% c("Low risk", "High risk"))

# Convert events and total to numeric (some columns may be character)
df_top1 <- df_top1 %>%
  mutate(
    events = as.numeric(Events),
    total = as.numeric(Total)
  )

# Handle extreme cases (events = 0 or events = total) with continuity correction (+0.5)
df_top1 <- df_top1 %>%
  mutate(
    events_c = ifelse(events == 0 | events == total, events + 0.5, events),
    total_c = ifelse(events == 0 | events == total, total + 1, total)
  ) %>%
  mutate(
    p = events_c / total_c,
    logit = log(p / (1 - p)),
    var_logit = 1 / events_c + 1 / (total_c - events_c)
  )

# Create study ID and effect ID (for three-level model)
df_top1 <- df_top1 %>%
  mutate(study_id = Study,
         effect_id = paste(Study, Model, sep = "_"))

# -------------------- Step 3: Define three-level fitting function --------------------
fit_3level <- function(data) {
  rma.mv(yi = logit, V = var_logit,
         random = ~ 1 | study_id / effect_id,
         data = data, method = "REML")
}

# -------------------- Step 4: Fit models by risk group and extract results --------------------
risk_groups <- split(df_top1, df_top1$`Risk Level`)
results <- list()

for (grp in names(risk_groups)) {
  dat <- risk_groups[[grp]]
  res <- fit_3level(dat)
  
  # Predict pooled proportion (back-transform)
  pred <- predict(res, transf = plogis)
  
  # Compute I² decomposition (between-study vs within-study)
  W <- diag(1 / dat$var_logit)
  X <- model.matrix(res)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  total_var <- sum(res$sigma2) + (res$k - res$p) / sum(diag(P))
  I2_between <- (res$sigma2[1] / total_var) * 100
  I2_within <- (res$sigma2[2] / total_var) * 100
  
  results[[grp]] <- data.frame(
    Subgroup = grp,
    N_studies = n_distinct(dat$study_id),
    N_effects = res$k,
    Accuracy = pred$pred,
    CI.lb = pred$ci.lb,
    CI.ub = pred$ci.ub,
    I2_between = I2_between,
    I2_within = I2_within
  )
}

final_table <- do.call(rbind, results)
rownames(final_table) <- NULL
print(final_table)

# -------------------- Step 5: Test for subgroup differences --------------------
# Combine data with subgroup label
combined <- df_top1 %>%
  mutate(subgroup = `Risk Level`)

# Fit mixed-effects model with subgroup as moderator
res_full <- rma.mv(yi = logit, V = var_logit,
                   mods = ~ subgroup - 1,
                   random = ~ 1 | study_id / effect_id,
                   data = combined, method = "REML")

QM <- res_full$QM
QM_df <- res_full$QMdf
QM_p <- res_full$QMp

cat("\n==================== Subgroup difference test ====================\n")
cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")

# -------------------- Step 6: Save results --------------------
# Save subgroup table
write.csv(final_table, file.path(output_dir, "top1_accuracy_by_risk_subgroup.csv"), row.names = FALSE)

# Save subgroup difference test result (text)
sink(file.path(output_dir, "subgroup_difference_test_risk.txt"))
cat("Test for subgroup differences (QM test):\n")
cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")
sink()

cat("\nAnalysis complete! Results saved to:", output_dir, "\n")
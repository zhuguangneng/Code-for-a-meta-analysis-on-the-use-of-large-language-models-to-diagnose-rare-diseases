# =============================================================================
# Subgroup analysis of Top-1 Accuracy by Disease Domain
# =============================================================================
# This script performs subgroup meta-analysis for Top-1 accuracy,
# grouping studies by Disease Domain (merging rare domains with <2 studies
# into "Others"), and tests for subgroup differences using a three-level model.
# Output directory: ./results (relative to script location)

# -------------------- Step 0: Setup --------------------
# Set working directory to the location of this script (if using RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
}
# If not using RStudio, please manually setwd() to the folder containing this script and data.

# Define relative paths
data_file <- "extraction_rate.xlsx"   # Rename your Excel file to this
output_dir <- "results"               # All outputs will go here

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- Step 1: Load required packages --------------------
library(readxl)
library(dplyr)
library(metafor)

# -------------------- Step 2: Read data --------------------
df <- read_excel(data_file, sheet = "Sheet1")

# -------------------- Step 3: Filter Top-1 Accuracy --------------------
df_top1 <- df %>%
  filter(`Accuracy Rate Type` == "Top-1 Accuracy") %>%
  mutate(
    events = as.numeric(Events),
    total = as.numeric(Total)
  ) %>%
  filter(!is.na(events), !is.na(total), total > 0)

# Continuity correction (add 0.5 when events == 0 or events == total)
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

# Create study ID and effect ID
df_top1 <- df_top1 %>%
  mutate(study_id = Study,
         effect_id = paste(Study, Model, sep = "_"))

# -------------------- Step 4: Merge rare Disease Domain categories --------------------
# Count number of studies per domain (distinct study_id)
domain_counts <- df_top1 %>%
  group_by(`Disease Domain`) %>%
  summarise(n_studies = n_distinct(study_id), .groups = "drop")

# Threshold: keep domains with >=2 studies, others become "Others"
threshold <- 2
domains_to_keep <- domain_counts %>%
  filter(n_studies >= threshold) %>%
  pull(`Disease Domain`)

df_top1 <- df_top1 %>%
  mutate(
    Domain_clean = ifelse(`Disease Domain` %in% domains_to_keep,
                          `Disease Domain`, "Others")
  )

# -------------------- Step 5: Define fitting function (adaptive model selection) --------------------
fit_subgroup <- function(data) {
  n_studies <- n_distinct(data$study_id)
  if (n_studies >= 2) {
    # Three-level model (between-study + between-effect)
    rma.mv(yi = logit, V = var_logit,
           random = ~ 1 | study_id / effect_id,
           data = data, method = "REML")
  } else {
    # Only one study: use ordinary random-effects model (only between-effect heterogeneity)
    rma.uni(yi = logit, vi = var_logit, data = data, method = "REML")
  }
}

# -------------------- Step 6: Fit subgroup models by Disease Domain --------------------
domains <- unique(df_top1$Domain_clean)
results <- list()

for (d in domains) {
  dat <- df_top1 %>% filter(Domain_clean == d)
  if (nrow(dat) < 2) next  # skip if fewer than 2 effect sizes (should not happen)

  res <- fit_subgroup(dat)
  pred <- predict(res, transf = plogis)

  # Compute I² decomposition (only for three-level model; for single-study model compute overall I²)
  if (inherits(res, "rma.mv")) {
    W <- diag(1 / dat$var_logit)
    X <- model.matrix(res)
    P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
    total_var <- sum(res$sigma2) + (res$k - res$p) / sum(diag(P))
    I2_between <- (res$sigma2[1] / total_var) * 100
    I2_within <- (res$sigma2[2] / total_var) * 100
  } else {
    # Ordinary random-effects model: I2_between is not applicable; I2_within is overall I²
    I2_between <- NA
    I2_within <- res$I2   # rma.uni provides I² directly
  }

  results[[d]] <- data.frame(
    Subgroup = d,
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

# -------------------- Step 7: Test for subgroup differences (QM test) --------------------
# Note: subgroups are based on Domain_clean (merged categories)
combined <- df_top1 %>%
  mutate(subgroup = Domain_clean)

# Use three-level model with subgroup as moderator (works even if some subgroups have only 1 study,
# but variance estimates for those subgroups may be less reliable; nevertheless it gives overall QM test)
res_full <- rma.mv(yi = logit, V = var_logit,
                   mods = ~ subgroup - 1,
                   random = ~ 1 | study_id / effect_id,
                   data = combined, method = "REML")

QM <- res_full$QM
QM_df <- res_full$QMdf
QM_p <- res_full$QMp

cat("\n==================== Test for subgroup differences ====================\n")
cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")

# -------------------- Step 8: Save results --------------------
write.csv(final_table, file.path(output_dir, "Top1_Accuracy_by_Domain_Subgroup.csv"), row.names = FALSE)

sink(file.path(output_dir, "Subgroup_difference_test.txt"))
cat("Test for subgroup differences (QM test):\n")
cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")
sink()

cat("\nAnalysis complete! Results saved to:", output_dir, "\n")
# =============================================================================
# Top-1 Subgroup Analysis by Risk Level (Pollution Risk)
# =============================================================================
# This script performs a three-level meta-analysis for Top-1 accuracy data,
# stratified by Risk Level (e.g., Low risk vs High risk).
# It includes:
#   - Subgroup-specific pooled ORs (with CR2 robust variance estimation)
#   - Subgroup difference test (QM test)
#   - Subgroup forest plot
# Output directory: ./results (relative to script location)
# =============================================================================

# -------------------- Step 0: Setup --------------------
# Set working directory to the location of this script (if using RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
}
# If not using RStudio, please manually setwd() to the folder containing this script and data.

# Define relative paths
data_file <- "comparison.xlsx"   # Rename your Excel file to this
output_dir <- "results"          # All outputs will go here

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- Step 1: Load required packages --------------------
library(readxl)
library(dplyr)
library(tidyr)
library(metafor)
library(clubSandwich)
library(ggplot2)

# -------------------- Step 2: Read and filter Top-1 data --------------------
df <- read_excel(data_file, sheet = "Sheet1")

# Rename columns for convenience (adjust column names as needed)
df <- df %>%
  rename(
    Study = Study,
    Model = Model,
    llm_total = llm_total,
    llm_events = llm_events,
    human_total = human_total,
    human_events = human_events,
    AccType = `Accuracy Rate Type`,
    Risk_Level = `Risk Level`   # Adjust if column name differs
  )

# Keep only Top-1 Accuracy
dat_top1 <- df %>%
  filter(AccType == "Top-1 Accuracy") %>%
  filter(!is.na(Risk_Level))   # Remove rows with missing risk level

cat("========================================\n")
cat("Top-1 data summary:\n")
cat("  Total comparisons:", nrow(dat_top1), "\n")
cat("  Unique studies:", n_distinct(dat_top1$Study), "\n")
cat("  Risk levels present:", paste(unique(dat_top1$Risk_Level), collapse = ", "), "\n")
cat("========================================\n\n")

# Check if sufficient data
if (nrow(dat_top1) < 3) {
  stop("Insufficient data for meta-analysis (need at least 3 comparisons).")
}

# -------------------- Step 3: Define function to calculate logOR and variance --------------------
calc_or <- function(llm_events, llm_total, human_events, human_total) {
  a <- llm_events + 0.5
  b <- llm_total - llm_events + 0.5
  c <- human_events + 0.5
  d <- human_total - human_events + 0.5
  OR <- (a * d) / (b * c)
  logOR <- log(OR)
  var_logOR <- 1/a + 1/b + 1/c + 1/d
  se_logOR <- sqrt(var_logOR)
  return(data.frame(logOR = logOR, var_logOR = var_logOR, se_logOR = se_logOR, OR = OR))
}

# -------------------- Step 4: Calculate OR for each comparison --------------------
or_data <- dat_top1 %>%
  rowwise() %>%
  mutate(or_result = list(calc_or(llm_events, llm_total, human_events, human_total))) %>%
  unnest(or_result) %>%
  mutate(comparison_id = paste(Study, Model, sep = "_"))

# Save data with OR
write.csv(or_data, file.path(output_dir, "top1_subgroup_data.csv"), row.names = FALSE)

# -------------------- Step 5: Subgroup analysis by Risk Level --------------------
# Get unique risk levels
risk_levels <- unique(or_data$Risk_Level)
risk_levels <- risk_levels[!is.na(risk_levels)]  # Remove NAs

if (length(risk_levels) < 2) {
  cat("Only one risk level found. Cannot perform subgroup difference test.\n")
  cat("Risk level:", risk_levels, "\n")
} else {
  cat("Performing subgroup analysis for:", paste(risk_levels, collapse = " vs "), "\n\n")
}

# -------------------- 5.1 Subgroup-specific models --------------------
subgroup_results <- list()

for (rl in risk_levels) {
  cat("\n--- Subgroup:", rl, "---\n")
  
  dat_sub <- or_data %>% filter(Risk_Level == rl)
  
  if (nrow(dat_sub) < 3 || n_distinct(dat_sub$Study) < 2) {
    cat("  Insufficient data for subgroup", rl, "(n =", nrow(dat_sub), "comparisons,", 
        n_distinct(dat_sub$Study), "studies). Skipping.\n")
    next
  }
  
  # Fit three-level model
  res_sub <- rma.mv(
    yi = logOR,
    V = var_logOR,
    random = ~ 1 | Study / comparison_id,
    data = dat_sub,
    method = "REML"
  )
  
  # Robust variance estimation (CR2)
  robust_sub <- coef_test(res_sub, vcov = "CR2", cluster = dat_sub$Study)
  
  # Pooled OR
  pooled_logOR_sub <- robust_sub$beta
  pooled_OR_sub <- exp(pooled_logOR_sub)
  pooled_CI_sub <- exp(pooled_logOR_sub + c(-1, 1) * 1.96 * robust_sub$SE)
  
  # Store results
  subgroup_results[[rl]] <- list(
    model = res_sub,
    robust = robust_sub,
    n_studies = n_distinct(dat_sub$Study),
    n_comparisons = nrow(dat_sub),
    pooled_OR = pooled_OR_sub,
    CI_lower = pooled_CI_sub[1],
    CI_upper = pooled_CI_sub[2],
    data = dat_sub
  )
  
  cat("  Studies:", n_distinct(dat_sub$Study), 
      ", Comparisons:", nrow(dat_sub), "\n")
  cat("  Pooled OR:", round(pooled_OR_sub, 3),
      " (95% CI:", round(pooled_CI_sub[1], 3), "-", round(pooled_CI_sub[2], 3), ")\n")
}

# -------------------- 5.2 Subgroup difference test (QM test) --------------------
# Fit a full model with Risk_Level as a moderator
or_data$Risk_Level <- factor(or_data$Risk_Level)

# Only include subgroups that were successfully fitted
valid_subgroups <- names(subgroup_results)
if (length(valid_subgroups) >= 2) {
  dat_full <- or_data %>% filter(Risk_Level %in% valid_subgroups)
  dat_full$Risk_Level <- droplevels(dat_full$Risk_Level)
  
  res_full <- rma.mv(
    yi = logOR,
    V = var_logOR,
    mods = ~ Risk_Level - 1,   # Separate intercept for each subgroup
    random = ~ 1 | Study / comparison_id,
    data = dat_full,
    method = "REML"
  )
  
  # Wald-type test for subgroup differences
  QM <- res_full$QM
  QM_df <- res_full$QMdf
  QM_p <- res_full$QMp
  
  cat("\n========================================\n")
  cat("Subgroup difference test (QM test):\n")
  cat("  QM =", round(QM, 2), 
      ", df =", QM_df[1], 
      ", p =", format.pval(QM_p, digits = 4), "\n")
  cat("========================================\n")
  
} else {
  cat("\nNot enough subgroups to perform QM test.\n")
  QM <- NA; QM_df <- NA; QM_p <- NA
}

# -------------------- Step 6: Save subgroup results --------------------
# Create summary table
subgroup_summary <- data.frame(
  Risk_Level = character(),
  Studies = integer(),
  Comparisons = integer(),
  Pooled_OR = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  stringsAsFactors = FALSE
)

for (rl in names(subgroup_results)) {
  res <- subgroup_results[[rl]]
  subgroup_summary <- rbind(subgroup_summary, data.frame(
    Risk_Level = rl,
    Studies = res$n_studies,
    Comparisons = res$n_comparisons,
    Pooled_OR = round(res$pooled_OR, 3),
    CI_lower = round(res$CI_lower, 3),
    CI_upper = round(res$CI_upper, 3)
  ))
}

# Save summary
write.csv(subgroup_summary, file.path(output_dir, "top1_subgroup_summary.csv"), row.names = FALSE)

# Save subgroup difference test result
sink(file.path(output_dir, "top1_subgroup_difference_test.txt"))
cat("==================== Subgroup Difference Test (Top-1) ====================\n")
cat("Risk levels compared:", paste(valid_subgroups, collapse = " vs "), "\n")
if (!is.na(QM)) {
  cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")
} else {
  cat("QM test not applicable (fewer than 2 subgroups with sufficient data).\n")
}
sink()

cat("\nSubgroup summary saved to:", file.path(output_dir, "top1_subgroup_summary.csv"), "\n")

# -------------------- Step 7: Subgroup forest plot (ggplot2) --------------------
if (nrow(subgroup_summary) >= 1) {
  # Create plot data
  plot_data <- subgroup_summary %>%
    mutate(
      label = paste0(Risk_Level, "\nn = ", Comparisons, " comps, ", Studies, " studies"),
      label = factor(label, levels = label)
    )
  
  p <- ggplot(plot_data, aes(x = Pooled_OR, y = label)) +
    geom_point(size = 4, color = "steelblue") +
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), 
                   height = 0.2, color = "steelblue", linewidth = 1) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", alpha = 0.7) +
    scale_x_continuous(trans = "log", 
                       breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10),
                       labels = scales::number_format(accuracy = 0.1)) +
    labs(
      x = "Pooled Odds Ratio (95% CI)",
      y = NULL,
      title = "Subgroup Analysis by Risk Level (Top-1 Accuracy)",
      subtitle = paste("QM test for subgroup differences:", 
                       ifelse(!is.na(QM_p), 
                              paste0("p = ", format.pval(QM_p, digits = 3)), 
                              "Not applicable"))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 11, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10)
    )
  
  ggsave(file.path(output_dir, "top1_subgroup_forest.png"),
         plot = p, width = 8, height = max(4, 0.5 * nrow(plot_data) + 2), dpi = 600)
  
  cat("Subgroup forest plot saved to:", file.path(output_dir, "top1_subgroup_forest.png"), "\n")
}

# -------------------- Step 8: Save detailed model results for each subgroup --------------------
for (rl in names(subgroup_results)) {
  res <- subgroup_results[[rl]]
  
  sink(file.path(output_dir, paste0("top1_subgroup_", gsub(" ", "_", rl), "_details.txt")))
  cat("==================== Subgroup:", rl, "====================\n")
  cat("Number of studies:", res$n_studies, "\n")
  cat("Number of comparisons:", res$n_comparisons, "\n\n")
  print(summary(res$model))
  cat("\n--- Robust variance estimation (CR2) ---\n")
  print(res$robust)
  cat("\nPooled OR:", round(res$pooled_OR, 3),
      " (95% CI:", round(res$CI_lower, 3), "-", round(res$CI_upper, 3), ")\n")
  sink()
}

cat("\n========================================\n")
cat("All subgroup analyses complete!\n")
cat("Results saved in:", output_dir, "\n")
cat("========================================\n")
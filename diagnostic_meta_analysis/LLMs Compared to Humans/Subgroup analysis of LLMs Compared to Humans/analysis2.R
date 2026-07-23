# =============================================================================
# Subgroup analysis by physician expertise background (Track C)
# =============================================================================
# Groups: Experts (Experts in the field of disease + Specialist physicians
#         in the field of disease) vs Non-experts (Specialists in
#         non-disease-related fields)
#
# Output directory: ./results/subgroup_doctor_background (relative)
# Date: 2026-03-06 (modified)
# Modifications: forest plot values display 3 decimals (digits = 3),
#                xlim and ilab.xpos adjusted to avoid overlap.
#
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
output_dir <- "results/subgroup_doctor_background"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- Step 1: Load required packages --------------------
library(readxl)
library(dplyr)
library(tidyr)
library(metafor)
library(clubSandwich)

# -------------------- Step 2: Read data --------------------
df <- read_excel(data_file, sheet = "Sheet1")

# Rename columns for convenience
df <- df %>%
  rename(
    Study = Study,
    Disease_Domain = `Disease Domain`,
    Model = Model,
    llm_total = llm_total,
    llm_events = llm_events,
    human_total = human_total,
    human_events = human_events,
    AccType = `Accuracy Rate Type`,
    Human_prof = `Human medical professionals`   # Column for physician background
  )

# Keep only Top-1 accuracy data
df_top1 <- df %>% filter(AccType == "Top-1 Accuracy")

# -------------------- Step 3: Define function to compute OR (with continuity correction) --------------------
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

# Compute logOR for all Top-1 data
or_data <- df_top1 %>%
  rowwise() %>%
  mutate(or_result = list(calc_or(llm_events, llm_total, human_events, human_total))) %>%
  unnest(or_result) %>%
  mutate(comparison_id = paste(Study, Model, sep = "_"))

# -------------------- Step 4: Create grouping by physician background --------------------
# Combine "Experts in the field of disease" and "Specialist physicians in the field of disease" into "Experts"
# "Specialists in non-disease-related fields" as "Non-experts"
or_data <- or_data %>%
  mutate(
    expert_group = case_when(
      Human_prof %in% c("Experts in the field of disease", "Specialist physicians in the field of disease") ~ "Experts",
      Human_prof == "Specialists in non-disease-related fields" ~ "Non-experts",
      TRUE ~ "Other"   # Check if any other values exist
    )
  )

# Check classification
table(or_data$expert_group, useNA = "ifany")

# Extract two groups
expert_data <- or_data %>% filter(expert_group == "Experts")
nonexpert_data <- or_data %>% filter(expert_group == "Non-experts")

cat("Experts group: ", nrow(expert_data), " comparisons, ",
    n_distinct(expert_data$Study), " studies\n")
cat("Non-experts group: ", nrow(nonexpert_data), " comparisons, ",
    n_distinct(nonexpert_data$Study), " studies\n")

# -------------------- Step 5: Fit three-level models separately --------------------
fit_threelevel <- function(data, group_name) {
  if (nrow(data) < 3 || n_distinct(data$Study) < 2) {
    cat(group_name, "insufficient data to fit model\n")
    return(NULL)
  }
  res <- rma.mv(
    yi = logOR,
    V = var_logOR,
    random = ~ 1 | Study / comparison_id,
    data = data,
    method = "REML",
    slab = paste(Study, Model, sep = ": ")
  )
  return(res)
}

res_expert <- fit_threelevel(expert_data, "Experts")
res_nonexpert <- fit_threelevel(nonexpert_data, "Non-experts")

# -------------------- Step 6: Test for subgroup differences --------------------
combined_data <- bind_rows(
  expert_data %>% mutate(subgroup = "Experts"),
  nonexpert_data %>% mutate(subgroup = "Non-experts")
)

res_full <- rma.mv(
  yi = logOR,
  V = var_logOR,
  mods = ~ subgroup - 1,
  random = ~ 1 | Study / comparison_id,
  data = combined_data,
  method = "REML"
)

QM <- res_full$QM
QM_df <- res_full$QMdf
QM_p <- res_full$QMp

cat("\n===== Test for subgroup differences =====\n")
cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")

# -------------------- Step 7: Create combined forest plot (two panels) --------------------
png(file.path(output_dir, "subgroup_forest.png"),
    width = 12, height = 14, units = "in", res = 300)

# Set 2-row, 1-column layout with adjusted margins
par(mfrow = c(2, 1), mar = c(4, 4, 3, 2), oma = c(3, 2, 2, 2))

# Function to plot forest with custom layout
plot_forest <- function(res, data, group_name, xlim = c(-16, 10)) {
  # Shorten labels if needed
  slab_full <- paste(data$Study, data$Model, sep = ": ")
  slab_short <- ifelse(nchar(slab_full) > 30,
                       paste0(strtrim(slab_full, 27), "..."),
                       slab_full)

  # y-axis range with room for footer text
  ylim <- c(-6, nrow(data) + 3)

  forest(res,
         xlim = xlim,
         ylim = ylim,
         at = log(c(0.1, 0.2, 0.5, 1, 2, 5, 10)),
         atransf = exp,
         slab = slab_short,
         ilab = cbind(paste0(data$llm_events, "/", data$llm_total),
                      paste0(data$human_events, "/", data$human_total)),
         ilab.xpos = c(-8, -7),   # shifted left for better spacing
         ilab.pos = 2,
         xlab = "Odds Ratio (95% CI)",
         header = c("Study / Model", "OR [95% CI]"),
         showweights = TRUE,
         refline = 1,
         mlab = paste0("RE Model (", group_name, ")"),
         cex = 0.8,
         digits = 3)   # display 3 decimals

  # Add column headers
  text(x = c(-10, -7), y = nrow(data) + 2,
       labels = c("LLM Events/Total", "Human Events/Total"),
       cex = 0.8, font = 2)

  # Extract p-value for overall effect
  p_combined <- coef(summary(res))["intrcpt", "pval"]
  p_combined_fmt <- ifelse(p_combined < 0.0001,
                           format(p_combined, scientific = TRUE, digits = 3),
                           round(p_combined, 4))

  # Heterogeneity statistics
  Qp <- format.pval(res$QEp, digits = 3)

  # Compute total I²
  W <- diag(1 / data$var_logOR)
  X <- model.matrix(res)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  total_var <- sum(res$sigma2) + (res$k - res$p) / sum(diag(P))
  I2_total <- (sum(res$sigma2) / total_var) * 100

  # Line 1: Heterogeneity (y = -2.0)
  text(x = xlim[1], y = -2.0,
       labels = paste0("Heterogeneity: Q = ", round(res$QE, 2),
                       ", df = ", res$k - res$p,
                       ", p = ", Qp,
                       "; I² = ", round(I2_total, 1), "%"),
       pos = 4, cex = 0.8)

  # Line 2: Overall effect p-value (y = -3.0)
  text(x = xlim[1], y = -3.0,
       labels = paste0("Test for overall effect: p = ", p_combined_fmt),
       pos = 4, cex = 0.8)
}

# Plot first panel (Experts)
plot_forest(res_expert, expert_data, "Experts (Domain-Matched)")

# Plot second panel (Non-experts)
plot_forest(res_nonexpert, nonexpert_data, "Non-experts (Domain-Mismatched)")

# Add overall title
mtext("Subgroup Analysis by Physician Expertise", outer = TRUE, line = 1, cex = 1.2, font = 2)

# Add test for subgroup differences at the very bottom left
mtext(paste0("Test for subgroup differences: QM = ", round(QM, 2),
             ", df = ", QM_df[1], ", p = ", format.pval(QM_p, digits = 4)),
      outer = TRUE, side = 1, line = 0, adj = 0, cex = 1)

dev.off()

# -------------------- Step 8: Save model summaries --------------------
sink(file.path(output_dir, "subgroup_summary.txt"))
cat("==================== Experts subgroup ====================\n")
print(summary(res_expert))
pred_expert <- predict(res_expert, transf = exp)
cat("\nPooled OR:", round(pred_expert$pred, 3),
    " (95% CI:", round(pred_expert$ci.lb, 3), "-", round(pred_expert$ci.ub, 3), ")\n\n")

cat("==================== Non-experts subgroup ====================\n")
print(summary(res_nonexpert))
pred_nonexpert <- predict(res_nonexpert, transf = exp)
cat("\nPooled OR:", round(pred_nonexpert$pred, 3),
    " (95% CI:", round(pred_nonexpert$ci.lb, 3), "-", round(pred_nonexpert$ci.ub, 3), ")\n\n")

cat("==================== Test for subgroup differences ====================\n")
cat("QM =", round(QM, 2), ", df =", QM_df[1], ", p =", format.pval(QM_p, digits = 4), "\n")
sink()

cat("\nSubgroup analysis complete! Results saved in:", output_dir, "\n")
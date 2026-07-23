# =============================================================================
# RAG vs General Models Meta-Analysis (Full Version)
# =============================================================================
# Purpose:
#   1. Compute overall pooled effect (all data, regardless of risk)
#   2. Subgroup analysis by contamination risk (Low vs High)
#   3. Test subgroup differences and decide whether to pool all data
#   4. Publication bias assessment (Egger's test + funnel plot)
#   5. Leave-one-out sensitivity analysis
#   6. Comprehensive output (text report, CSV tables, forest plot, funnel plot)
# Input : rag_data.xlsx (columns: Study, Model, Llm_events, RAG llm_events,
#         Total, Risk Level, Accuracy Rate Type)
# Output: Full meta-analysis results in "results/" folder
# Date  : 2026-07-23
# =============================================================================

# -------------------- Setup --------------------
# Automatically set working directory to script location (RStudio only)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
}
# If not using RStudio, please set working directory manually to the script folder.

# Create output directory
if (!dir.exists("results")) dir.create("results")

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(metafor)
library(ggplot2)

# -------------------- 1. Read data --------------------
cat("\n==================== 1. Reading data ====================\n")

# Assume data file is named "rag_data.xlsx" in the same folder
dat_raw <- read_excel("rag_data.xlsx", sheet = "Sheet1")
glimpse(dat_raw)

# Keep only Top-1 Accuracy
dat <- dat_raw %>% filter(`Accuracy Rate Type` == "Top-1 Accuracy")

# Rename columns for convenience
dat <- dat %>%
  rename(
    Study = Study,
    Model = Model,
    gen_events = `Llm_events`,
    rag_events = `RAG llm_events`,
    total = Total,
    Risk = `Risk Level`
  )

# Create study_id and comparison_id
dat <- dat %>%
  mutate(
    study_id = Study,
    comparison_id = paste(Study, Model, sep = "_")
  )

cat("Total number of comparisons:", nrow(dat), "\n")
cat("Number of studies:", length(unique(dat$study_id)), "\n")
cat("Risk level distribution:\n")
print(table(dat$Risk, useNA = "ifany"))

# -------------------- 2. Compute effect sizes (with continuity correction) --------------------
cat("\n==================== 2. Computing effect sizes ====================\n")

dat <- dat %>%
  mutate(
    a = rag_events + 0.5,
    b = total - rag_events + 0.5,
    c = gen_events + 0.5,
    d = total - gen_events + 0.5,
    OR = (a * d) / (b * c),
    logOR = log(OR),
    var_logOR = 1/a + 1/b + 1/c + 1/d,
    se_logOR = sqrt(var_logOR),
    ci.lb_logOR = logOR - 1.96 * se_logOR,
    ci.ub_logOR = logOR + 1.96 * se_logOR,
    OR_ci.lb = exp(ci.lb_logOR),
    OR_ci.ub = exp(ci.ub_logOR)
  )

cat("OR range:", range(dat$OR), "\n")
cat("logOR range:", range(dat$logOR), "\n")

# -------------------- 3. Overall pooled model (all data, no risk distinction) --------------------
cat("\n==================== 3. Overall pooled model ====================\n")

res_overall <- rma.mv(
  yi = logOR,
  V = var_logOR,
  random = ~ 1 | study_id / comparison_id,
  data = dat,
  method = "REML"
)

pred_overall <- predict(res_overall, transf = exp)

cat("=== Overall pooled result ===\n")
cat("Pooled OR:", round(pred_overall$pred, 3),
    " (95% CI:", round(pred_overall$ci.lb, 3), "-", round(pred_overall$ci.ub, 3), ")\n")
cat("Z value:", round(res_overall$zval, 2),
    ", p value:", format.pval(res_overall$pval, digits = 4), "\n")

# Heterogeneity
cat("\n=== Heterogeneity statistics ===\n")
cat("Q statistic:", round(res_overall$QE, 2),
    ", df =", res_overall$k - res_overall$p,
    ", p =", format.pval(res_overall$QEp, digits = 4), "\n")

# I² decomposition
W_all <- diag(1 / dat$var_logOR)
X_all <- model.matrix(res_overall)
P_all <- W_all - W_all %*% X_all %*% solve(t(X_all) %*% W_all %*% X_all) %*% t(X_all) %*% W_all
total_var_all <- sum(res_overall$sigma2) + (res_overall$k - res_overall$p) / sum(diag(P_all))

I2_overall_study <- res_overall$sigma2[1] / total_var_all * 100
I2_overall_comparison <- res_overall$sigma2[2] / total_var_all * 100
I2_overall_error <- 100 - I2_overall_study - I2_overall_comparison

cat("τ² (between-study):", round(res_overall$sigma2[1], 4), "\n")
cat("τ² (between-comparison):", round(res_overall$sigma2[2], 4), "\n")
cat("I² (between-study):", round(I2_overall_study, 1), "%\n")
cat("I² (between-comparison):", round(I2_overall_comparison, 1), "%\n")
cat("I² (sampling error):", round(I2_overall_error, 1), "%\n")

# -------------------- 4. Publication bias assessment --------------------
cat("\n==================== 4. Publication bias assessment ====================\n")

# Simple random-effects model for Egger's test
res_overall_rma <- rma(
  yi = logOR,
  vi = var_logOR,
  data = dat,
  method = "REML"
)

egger_test <- regtest(res_overall_rma, model = "rma")
cat("Egger's regression test:\n")
cat(" z =", round(egger_test$zval, 2),
    ", p =", format.pval(egger_test$pval, digits = 4), "\n")

# Manual weighted Egger regression (alternative)
lm_egger <- lm(logOR ~ se_logOR, data = dat, weights = 1 / var_logOR)
egger_intercept <- coef(summary(lm_egger))[1, ]
cat("\nManual Egger regression (weighted):\n")
cat("  intercept =", round(egger_intercept[1], 3),
    ", t =", round(egger_intercept[3], 2),
    ", p =", format.pval(egger_intercept[4], digits = 4), "\n")

# -------------------- 5. Subgroup analysis by risk --------------------
cat("\n==================== 5. Subgroup analysis by risk ====================\n")

dat$Risk <- factor(dat$Risk, levels = c("Low risk", "High risk"))
dat_low <- dat %>% filter(Risk == "Low risk")
dat_high <- dat %>% filter(Risk == "High risk")

cat("Low-risk group: studies =", length(unique(dat_low$study_id)),
    ", comparisons =", nrow(dat_low), "\n")
cat("High-risk group: studies =", length(unique(dat_high$study_id)),
    ", comparisons =", nrow(dat_high), "\n")

# 5.1 Low-risk subgroup
if (nrow(dat_low) >= 3 && length(unique(dat_low$study_id)) >= 2) {
  res_low <- rma.mv(
    yi = logOR,
    V = var_logOR,
    random = ~ 1 | study_id / comparison_id,
    data = dat_low,
    method = "REML"
  )
  pred_low <- predict(res_low, transf = exp)
  cat("Low-risk group: OR =", round(pred_low$pred, 3),
      " (95% CI:", round(pred_low$ci.lb, 3), "-", round(pred_low$ci.ub, 3), ")\n")
} else {
  stop("Insufficient data for low-risk subgroup.")
}

# 5.2 High-risk subgroup
if (nrow(dat_high) >= 3 && length(unique(dat_high$study_id)) >= 2) {
  res_high <- rma.mv(
    yi = logOR,
    V = var_logOR,
    random = ~ 1 | study_id / comparison_id,
    data = dat_high,
    method = "REML"
  )
  pred_high <- predict(res_high, transf = exp)
  cat("High-risk group: OR =", round(pred_high$pred, 3),
      " (95% CI:", round(pred_high$ci.lb, 3), "-", round(pred_high$ci.ub, 3), ")\n")
} else {
  stop("Insufficient data for high-risk subgroup.")
}

# 5.3 Test for subgroup differences
res_with_mod <- rma.mv(
  yi = logOR,
  V = var_logOR,
  mods = ~ Risk,
  random = ~ 1 | study_id / comparison_id,
  data = dat,
  method = "REML"
)
QM_stat <- res_with_mod$QM
QM_p <- res_with_mod$QMp
cat("\nSubgroup difference test: QM =", round(QM_stat, 2),
    ", df = 1, p =", format.pval(QM_p, digits = 4), "\n")

# -------------------- 6. Decision and output --------------------
cat("\n==================== 6. Decision ====================\n")

if (QM_p > 0.05) {
  cat(">>> Decision: No significant subgroup difference (p > 0.05). Pooling all data as main analysis.\n")
  res_main <- res_with_mod
  pred_main <- predict(res_main, transf = exp)
  # Heterogeneity for main model
  W_main <- diag(1 / dat$var_logOR)
  X_main <- model.matrix(res_main)
  P_main <- W_main - W_main %*% X_main %*% solve(t(X_main) %*% W_main %*% X_main) %*% t(X_main) %*% W_main
  total_var_main <- sum(res_main$sigma2) + (res_main$k - res_main$p) / sum(diag(P_main))
  I2_main_study <- res_main$sigma2[1] / total_var_main * 100
  I2_main_comparison <- res_main$sigma2[2] / total_var_main * 100
  merge_all <- TRUE
  use_model <- res_main
  use_pred <- pred_main
  use_label <- "Main (pooled with Risk moderator)"
} else {
  cat(">>> Decision: Significant subgroup difference (p <= 0.05). Pooling all data is not recommended.\n")
  cat(">>> Reporting stratified results; overall pooled estimate is exploratory only.\n")
  merge_all <- FALSE
  use_model <- res_overall
  use_pred <- pred_overall
  use_label <- "Overall (exploratory, all data)"
}

# -------------------- 7. Save full results --------------------
# 7.1 Main report
sink("results/rag_meta_summary.txt")
cat("==================== RAG vs General Model Meta-analysis ====================\n")
cat("Analysis date:", Sys.Date(), "\n\n")

cat("=== 1. Data overview ===\n")
cat("Total comparisons:", nrow(dat), "\n")
cat("Number of studies:", length(unique(dat$study_id)), "\n")
cat("Risk distribution:\n")
print(table(dat$Risk))
cat("\n=== 2. Overall pooled effect (all data, regardless of risk) ===\n")
cat("Pooled OR:", round(pred_overall$pred, 3),
    " (95% CI:", round(pred_overall$ci.lb, 3), "-", round(pred_overall$ci.ub, 3), ")\n")
cat("Z =", round(res_overall$zval, 2),
    ", p =", format.pval(res_overall$pval, digits = 4), "\n")
cat("Q =", round(res_overall$QE, 2),
    ", df =", res_overall$k - res_overall$p,
    ", p =", format.pval(res_overall$QEp, digits = 4), "\n")
cat("τ² (between-study):", round(res_overall$sigma2[1], 4), "\n")
cat("τ² (between-comparison):", round(res_overall$sigma2[2], 4), "\n")
cat("I² (between-study):", round(I2_overall_study, 1), "%\n")
cat("I² (between-comparison):", round(I2_overall_comparison, 1), "%\n")
cat("I² (sampling error):", round(I2_overall_error, 1), "%\n")

cat("\n=== 3. Publication bias test ===\n")
cat("Egger's regression: z =", round(egger_test$zval, 2),
    ", p =", format.pval(egger_test$pval, digits = 4), "\n")

cat("\n=== 4. Subgroup analysis (by contamination risk) ===\n")
cat("[Low-risk group]\n")
cat("  Studies:", length(unique(dat_low$study_id)), "\n")
cat("  Comparisons:", nrow(dat_low), "\n")
cat("  Pooled OR:", round(pred_low$pred, 3),
    " (95% CI:", round(pred_low$ci.lb, 3), "-", round(pred_low$ci.ub, 3), ")\n")
cat("  Overall effect p:", format.pval(res_low$pval, digits = 4), "\n")
cat("  Q =", round(res_low$QE, 2), ", df =", res_low$k - res_low$p,
    ", p =", format.pval(res_low$QEp, digits = 4), "\n")
cat("\n[High-risk group]\n")
cat("  Studies:", length(unique(dat_high$study_id)), "\n")
cat("  Comparisons:", nrow(dat_high), "\n")
cat("  Pooled OR:", round(pred_high$pred, 3),
    " (95% CI:", round(pred_high$ci.lb, 3), "-", round(pred_high$ci.ub, 3), ")\n")
cat("  Overall effect p:", format.pval(res_high$pval, digits = 4), "\n")
cat("  Q =", round(res_high$QE, 2), ", df =", res_high$k - res_high$p,
    ", p =", format.pval(res_high$QEp, digits = 4), "\n")

cat("\n=== 5. Subgroup difference test ===\n")
cat("QM =", round(QM_stat, 2), ", df = 1, p =", format.pval(QM_p, digits = 4), "\n")

cat("\n=== 6. Final decision ===\n")
if (merge_all) {
  cat("Decision: No significant subgroup difference; pooling all data as main analysis.\n")
  cat("Main analysis OR:", round(pred_main$pred, 3),
      " (95% CI:", round(pred_main$ci.lb, 3), "-", round(pred_main$ci.ub, 3), ")\n")
} else {
  cat("Decision: Significant subgroup difference; pooling all data is not recommended.\n")
  cat("Overall pooled OR (exploratory):", round(pred_overall$pred, 3),
      " (95% CI:", round(pred_overall$ci.lb, 3), "-", round(pred_overall$ci.ub, 3), ")\n")
}
sink()

# 7.2 Summary table
summary_table <- data.frame(
  Analysis = c("Overall (all data)",
               ifelse(merge_all, "Main (pooled)", "Not pooled (stratified)"),
               "Low risk", "High risk"),
  Studies = c(length(unique(dat$study_id)),
              ifelse(merge_all, length(unique(dat$study_id)), NA),
              length(unique(dat_low$study_id)),
              length(unique(dat_high$study_id))),
  Comparisons = c(nrow(dat),
                  ifelse(merge_all, nrow(dat), NA),
                  nrow(dat_low),
                  nrow(dat_high)),
  OR = round(c(pred_overall$pred,
               ifelse(merge_all, pred_main$pred, NA),
               pred_low$pred, pred_high$pred), 3),
  CI_lower = round(c(pred_overall$ci.lb,
                     ifelse(merge_all, pred_main$ci.lb, NA),
                     pred_low$ci.lb, pred_high$ci.lb), 3),
  CI_upper = round(c(pred_overall$ci.ub,
                     ifelse(merge_all, pred_main$ci.ub, NA),
                     pred_low$ci.ub, pred_high$ci.ub), 3),
  p_overall = round(c(res_overall$pval,
                      ifelse(merge_all, res_main$pval, NA),
                      res_low$pval, res_high$pval), 4),
  Q = round(c(res_overall$QE,
              ifelse(merge_all, res_main$QE, NA),
              res_low$QE, res_high$QE), 2),
  Q_p = format.pval(c(res_overall$QEp,
                      ifelse(merge_all, res_main$QEp, NA),
                      res_low$QEp, res_high$QEp), digits = 4),
  I2 = round(c(I2_overall_study,
               ifelse(merge_all, I2_main_study, NA),
               I2_overall_study, I2_overall_study), 1)
)
write.csv(summary_table, "results/rag_summary.csv", row.names = FALSE)

# -------------------- 8. Forest plot --------------------
cat("\n==================== 7. Generating forest plot ====================\n")

if (merge_all) {
  plot_model <- res_main
  plot_pred <- pred_main
  plot_title <- "RAG vs General Models (Main Analysis)"
  plot_file <- "results/forest_revman.png"
} else {
  plot_model <- res_overall
  plot_pred <- pred_overall
  plot_title <- "RAG vs General Models (Overall, Exploratory)"
  plot_file <- "results/forest_overall.png"
}

dat_plot <- dat %>%
  arrange(study_id, Model) %>%
  mutate(
    left_lab = paste0(study_id, ": ", Model),
    gen_text = sprintf("%d", round(gen_events, 0)),
    rag_text = sprintf("%d", round(rag_events, 0)),
    total_text = sprintf("%d", round(total, 0))
  )

right_x <- 13
xlim_right <- 15
mar_right <- 18

png(plot_file, width = 16,
    height = min(25, 0.3 * nrow(dat_plot) + 8),
    units = "in", res = 300)
par(mar = c(6, 16, 4, mar_right), mgp = c(2, 0.5, 0), cex = 0.8)

forest(plot_model,
       transf = exp,
       slab = dat_plot$left_lab,
       ilab = cbind(dat_plot$gen_events, dat_plot$rag_events, dat_plot$total),
       ilab.xpos = c(-5, -3, -1),
       ilab.pos = 2,
       xlab = "Odds Ratio (95% CI)",
       header = c("Study / Model", "OR [95% CI]"),
       refline = 1,
       xlim = c(-9, xlim_right),
       alim = c(0.1, 10),
       steps = 5,
       digits = 2,
       cex = 0.8,
       row = nrow(dat_plot):1,
       mlab = "",
       annotate = FALSE)

# Column headers
first_row_y <- nrow(dat_plot) + 1
text(x = c(-4.5, -2, -0.8), y = first_row_y + 0.5,
     labels = c("General", "RAG", "Total"),
     cex = 0.9, font = 2, pos = 2)
text(x = right_x, y = first_row_y + 0.5,
     labels = "OR [95% CI]", cex = 0.9, font = 2, pos = 2)

# OR values on the right
for (i in 1:nrow(dat_plot)) {
  row_i <- nrow(dat_plot) - i + 1
  text(x = right_x, y = row_i,
       labels = paste0(round(dat_plot$OR[i], 2), " [",
                       round(dat_plot$OR_ci.lb[i], 2), ", ",
                       round(dat_plot$OR_ci.ub[i], 2), "]"),
       pos = 2, cex = 0.7, font = 1)
}

# Pooled diamond
addpoly(plot_model, transf = exp, row = -1, cex = 0.8,
        mlab = paste0("RE Model: OR = ", round(plot_pred$pred, 2),
                      " [", round(plot_pred$ci.lb, 2), ", ",
                      round(plot_pred$ci.ub, 2), "]"))

# Bottom statistics
text(x = -9, y = -1.5, pos = 4, cex = 0.8,
     labels = paste0("Heterogeneity: I² = ",
                     round(I2_overall_study + I2_overall_comparison, 1),
                     "%; Q = ", round(plot_model$QE, 2),
                     ", df = ", plot_model$k - plot_model$p,
                     ", p ", ifelse(plot_model$QEp < 0.001, "< 0.001",
                                    paste0("= ", round(plot_model$QEp, 3)))))
text(x = -9, y = -1.9, pos = 4, cex = 0.8,
     labels = paste0("Test for overall effect: Z = ", round(plot_model$zval, 2),
                     ", p ", ifelse(plot_model$pval < 0.001, "< 0.001",
                                    paste0("= ", round(plot_model$pval, 3)))))

text(x = 0.2, y = -5, pos = 2, cex = 0.8, "Favours General")
text(x = 2.5, y = -5, pos = 4, cex = 0.8, "Favours RAG")
text(x = -4, y = -5, pos = 2, cex = 0.8, "Events", font = 2)
dev.off()

cat("Forest plot saved:", plot_file, "\n")

# -------------------- 9. Leave-one-out sensitivity analysis --------------------
cat("\n==================== 8. Leave-one-out sensitivity analysis ====================\n")

studies <- unique(dat$study_id)
leave1out <- data.frame(study_excluded = character(),
                        OR = numeric(), ci.lb = numeric(), ci.ub = numeric(),
                        stringsAsFactors = FALSE)

for (s in studies) {
  dat_loo <- dat %>% filter(study_id != s)
  if (length(unique(dat_loo$study_id)) >= 2) {
    res_loo <- try(rma.mv(yi = logOR, V = var_logOR,
                          random = ~ 1 | study_id / comparison_id,
                          data = dat_loo, method = "REML"))
    if (!inherits(res_loo, "try-error")) {
      pred_loo <- predict(res_loo, transf = exp)
      leave1out <- rbind(leave1out,
                         data.frame(study_excluded = s,
                                    OR = pred_loo$pred,
                                    ci.lb = pred_loo$ci.lb,
                                    ci.ub = pred_loo$ci.ub))
    }
  }
}
write.csv(leave1out, "results/leave_one_out.csv", row.names = FALSE)

# Leave-one-out forest plot
leave1out_plot <- leave1out %>%
  mutate(label = paste0("Excluding ", study_excluded, ": ",
                        round(OR, 2), " [", round(ci.lb, 2), ", ",
                        round(ci.ub, 2), "]")) %>%
  arrange(desc(OR))

main_row <- data.frame(
  study_excluded = "None (Overall)",
  OR = pred_overall$pred,
  ci.lb = pred_overall$ci.lb,
  ci.ub = pred_overall$ci.ub,
  label = paste0("Overall: ", round(pred_overall$pred, 2),
                 " [", round(pred_overall$ci.lb, 2), ", ",
                 round(pred_overall$ci.ub, 2), "]"),
  stringsAsFactors = FALSE
)

plot_data <- rbind(main_row, leave1out_plot)
plot_data$label <- factor(plot_data$label, levels = rev(plot_data$label))

p_loo <- ggplot(plot_data, aes(x = OR, y = label)) +
  geom_point(size = 3, color = "steelblue") +
  geom_errorbarh(aes(xmin = ci.lb, xmax = ci.ub), height = 0.2, color = "steelblue") +
  geom_vline(xintercept = pred_overall$pred, linetype = "dashed", color = "red", alpha = 0.7) +
  scale_x_continuous(trans = "log", breaks = c(0.25, 0.5, 1, 2, 4, 8),
                     labels = c("0.25", "0.5", "1", "2", "4", "8")) +
  labs(x = "Pooled OR (95% CI) after excluding study",
       y = NULL, title = "Leave-One-Out Sensitivity Analysis") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("results/leave_one_out_forest.png", plot = p_loo, width = 8, height = 5, dpi = 300)
cat("Leave-one-out forest plot saved: results/leave_one_out_forest.png\n")

# -------------------- 10. Funnel plot (Egger) --------------------
cat("\n==================== 9. Funnel plot ====================\n")
png("results/funnel_plot.png", width = 8, height = 6, units = "in", res = 300)
funnel(res_overall_rma,
       xlab = "Log Odds Ratio",
       ylab = "Standard Error",
       main = "Funnel Plot for RAG vs General Models",
       cex.main = 1.0, font.main = 2)
# Add Egger p-value
mtext(paste0("Egger's test: z = ", round(egger_test$zval, 2),
             ", p = ", format.pval(egger_test$pval, digits = 3)),
      side = 1, line = 3, adj = 0, cex = 0.8)
dev.off()
cat("Funnel plot saved: results/funnel_plot.png\n")

# -------------------- 11. Completion message --------------------
cat("\n==================== Analysis completed ====================\n")
cat("Generated files:\n")
cat(" - results/rag_meta_summary.txt (full report)\n")
cat(" - results/rag_summary.csv (summary table)\n")
cat(" - ", plot_file, " (forest plot)\n")
cat(" - results/funnel_plot.png (funnel plot)\n")
cat(" - results/leave_one_out.csv (leave-one-out data)\n")
cat(" - results/leave_one_out_forest.png (leave-one-out forest plot)\n")
cat("\nAll results saved in the 'results/' folder.\n")
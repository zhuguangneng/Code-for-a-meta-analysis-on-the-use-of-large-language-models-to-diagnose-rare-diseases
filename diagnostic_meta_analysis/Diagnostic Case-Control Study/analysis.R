# =============================================================================
# Diagnostic Meta-analysis of LLM-based studies
# =============================================================================

# -------------------- Step 0: Setup --------------------
# Set working directory to the location of this script (if using RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
}
# If not using RStudio, please manually setwd() to the folder containing this script and data.

# Create results directory if it doesn't exist
if (!dir.exists("results")) dir.create("results")

# -------------------- Step 1: Install and load required packages --------------------
packages_needed <- c("forestplot", "lme4", "metafor", "ggplot2", "dplyr", "tidyr",
                     "mada", "patchwork", "grid")
for (pkg in packages_needed) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}
# Note: 'mada' is used for Deeks' funnel plot and SROC.
#       'patchwork' is used for combining plots (though not heavily used here).

# -------------------- Step 2: Read and prepare data --------------------
# Read raw data (rename your original CSV to "data_extraction.csv")
df <- read.csv("data_extraction.csv", stringsAsFactors = FALSE)

# Inspect data
head(df)
str(df)

# Create unique observation ID (each row = one LLM-study combination)
df$obs_id <- paste(df$Study, df$Model, sep = "_")

# Compute sensitivity, specificity and their 95% CI (Clopper-Pearson method)
library(dplyr)
df <- df %>%
  mutate(
    Se = TP / (TP + FN),
    Sp = TN / (FP + TN),
    # When TP+FN=0 or FP+TN=0, Clopper-Pearson will fail; those cases are handled later.
    Se_ci_low = mapply(function(x, n) binom.test(x, n)$conf.int[1], TP, TP + FN),
    Se_ci_high = mapply(function(x, n) binom.test(x, n)$conf.int[2], TP, TP + FN),
    Sp_ci_low = mapply(function(x, n) binom.test(x, n)$conf.int[1], TN, FP + TN),
    Sp_ci_high = mapply(function(x, n) binom.test(x, n)$conf.int[2], TN, FP + TN)
  )

# Save descriptive results
write.csv(df, "results/exploratory_data.csv", row.names = FALSE)

# -------------------- Step 3: ROC-like scatter plot --------------------
png("results/ROC_scatter.png", width = 6, height = 6, units = "in", res = 300)
plot(1 - df$Sp, df$Se,
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "ROC-like scatter plot",
     pch = 19, col = as.numeric(factor(df$Study)))
abline(0, 1, lty = 2)
legend("bottomright", legend = unique(df$Study),
       col = 1:length(unique(df$Study)), pch = 19, cex = 0.6)
dev.off()

# -------------------- Step 4: Sensitivity GLMM --------------------
library(lme4)

# Data preparation: one row per observation
df_se <- df %>%
  mutate(disease_total = TP + FN) %>%
  filter(disease_total > 0)  # safety filter

# Fit model: random intercepts for Study and obs_id (LLM nested within study)
model_se <- glmer(
  cbind(TP, FN) ~ 1 + (1 | Study) + (1 | obs_id),
  data = df_se,
  family = binomial
)
summary(model_se)

# Extract fixed effects (logit scale)
fixef_se <- fixef(model_se)
se_fixef <- sqrt(diag(vcov(model_se)))

# Transform to probability scale (pooled sensitivity)
pooled_se <- plogis(fixef_se)
pooled_se_ci <- plogis(fixef_se + c(-1.96, 1.96) * se_fixef)

# Save results
sink("results/sensitivity_GLMM_results.txt")
cat("===== Sensitivity from multilevel GLMM =====\n")
print(summary(model_se))
cat("\nPooled sensitivity (95% CI):", round(pooled_se, 3),
    "(", round(pooled_se_ci[1], 3), "-", round(pooled_se_ci[2], 3), ")\n")
sink()

# -------------------- Step 5: Specificity GLMM --------------------
df_sp <- df %>%
  mutate(healthy_total = FP + TN) %>%
  filter(healthy_total > 0)

model_sp <- glmer(
  cbind(TN, FP) ~ 1 + (1 | Study) + (1 | obs_id),
  data = df_sp,
  family = binomial
)
summary(model_sp)

fixef_sp <- fixef(model_sp)
se_fixef_sp <- sqrt(diag(vcov(model_sp)))
pooled_sp <- plogis(fixef_sp)
pooled_sp_ci <- plogis(fixef_sp + c(-1.96, 1.96) * se_fixef_sp)

sink("results/specificity_GLMM_results.txt", append = FALSE)
cat("===== Specificity from multilevel GLMM =====\n")
print(summary(model_sp))
cat("\nPooled specificity (95% CI):", round(pooled_sp, 3),
    "(", round(pooled_sp_ci[1], 3), "-", round(pooled_sp_ci[2], 3), ")\n")
sink()

# -------------------- Step 6: Study-level correlation of random effects --------------------
ranef_se <- ranef(model_se)$Study
ranef_sp <- ranef(model_sp)$Study
common_studies <- intersect(rownames(ranef_se), rownames(ranef_sp))
if (length(common_studies) > 1) {
  cor_study <- cor(ranef_se[common_studies, 1], ranef_sp[common_studies, 1], method = "spearman")
} else {
  cor_study <- NA
}
sink("results/study_level_correlation.txt")
cat("Study-level Spearman correlation of random effects:", cor_study, "\n")
sink()

# -------------------- Step 7: Bivariate multilevel model (with 0.5 correction) --------------------
library(metafor)
library(tidyr)

# Add 0.5 correction
df_corr <- df %>%
  mutate(
    TP_c = TP + 0.5,
    FP_c = FP + 0.5,
    FN_c = FN + 0.5,
    TN_c = TN + 0.5,
    logit_Se = log(TP_c / FN_c),
    logit_Sp = log(TN_c / FP_c),
    var_logit_Se = 1 / TP_c + 1 / FN_c,
    var_logit_Sp = 1 / TN_c + 1 / FP_c
  ) %>%
  select(Study, obs_id, logit_Se, var_logit_Se, logit_Sp, var_logit_Sp)

# Convert to long format: one row per effect size (Se or Sp)
df_long <- df_corr %>%
  pivot_longer(
    cols = starts_with("logit_"),
    names_to = "outcome",
    values_to = "yi"
  ) %>%
  mutate(
    outcome = gsub("logit_", "", outcome),
    vi = ifelse(outcome == "Se", var_logit_Se, var_logit_Sp)
  ) %>%
  select(Study, obs_id, outcome, yi, vi)

# Add observation-outcome identifier
df_long$obs_outcome <- paste(df_long$obs_id, df_long$outcome, sep = "_")

# Build block-diagonal V matrix (within-observation covariance = 0)
V <- bldiag(lapply(split(df_long, df_long$obs_id), function(x) {
  diag(x$vi)
}))

# Fit bivariate multilevel model
# Random effects: (outcome | Study) and (outcome | obs_id), both unstructured
res_biv <- rma.mv(
  yi = yi,
  V = V,
  mods = ~ outcome - 1,
  random = list(~ outcome | Study, ~ outcome | obs_id),
  struct = c("UN", "UN"),
  data = df_long,
  control = list(optimizer = "optim", optmethod = "BFGS")
)
summary(res_biv)

# Extract pooled estimates (logit scale)
coef_logit <- coef(res_biv)
se_coef <- sqrt(diag(vcov(res_biv)))
pooled_Se_logit <- coef_logit[1]
pooled_Sp_logit <- coef_logit[2]
pooled_Se <- plogis(pooled_Se_logit)
pooled_Sp <- plogis(pooled_Sp_logit)
pooled_Se_ci <- plogis(pooled_Se_logit + c(-1.96, 1.96) * se_coef[1])
pooled_Sp_ci <- plogis(pooled_Sp_logit + c(-1.96, 1.96) * se_coef[2])

sink("results/bivariate_model_results.txt")
cat("===== Bivariate multilevel model (with 0.5 correction) =====\n")
print(summary(res_biv))
cat("\nPooled sensitivity (95% CI):", round(pooled_Se, 3),
    "(", round(pooled_Se_ci[1], 3), "-", round(pooled_Se_ci[2], 3), ")\n")
cat("Pooled specificity (95% CI):", round(pooled_Sp, 3),
    "(", round(pooled_Sp_ci[1], 3), "-", round(pooled_Sp_ci[2], 3), ")\n")
sink()

# -------------------- Step 8: Supplementary analyses --------------------
# Publication bias, heterogeneity, sensitivity, AUC, and forest plots

# 8.1 Deeks' funnel plot (using representative model per study, i.e., highest Youden index)
# Generate representative dataset
df_rep <- df %>%
  mutate(youden = Se + Sp - 1) %>%
  group_by(Study) %>%
  slice_max(youden, n = 1, with_ties = FALSE) %>%
  ungroup()

# Apply 0.5 correction to zero cells
rep_data <- df_rep %>%
  mutate(
    TP = ifelse(TP == 0, 0.5, TP),
    FP = ifelse(FP == 0, 0.5, FP),
    FN = ifelse(FN == 0, 0.5, FN),
    TN = ifelse(TN == 0, 0.5, TN)
  )

# Compute DOR and its standard error
rep_data <- rep_data %>%
  mutate(
    DOR = (TP * TN) / (FP * FN),
    logDOR = log(DOR),
    n1 = TP + FN,
    n2 = FP + TN,
    ESS = 4 / (1 / n1 + 1 / n2),
    inv_sqrt_ess = 1 / sqrt(ESS),
    var_logDOR = 1 / TP + 1 / FP + 1 / FN + 1 / TN,
    se_logDOR = sqrt(var_logDOR)
  )

# Weighted linear regression (weights = 1/var_logDOR)
fit <- lm(logDOR ~ inv_sqrt_ess, data = rep_data, weights = 1 / var_logDOR)
pval <- coef(summary(fit))[2, 4]  # slope p-value

# Plot and save
png("results/Deeks_funnel_plot.png", width = 6, height = 6, units = "in", res = 300)
plot(rep_data$inv_sqrt_ess, rep_data$logDOR,
     xlab = "1 / sqrt(Effective Sample Size)",
     ylab = "log(Diagnostic Odds Ratio)",
     main = "Deeks' Funnel Plot",
     pch = 19, col = "blue",
     xlim = c(0, max(rep_data$inv_sqrt_ess) * 1.1),
     ylim = c(min(rep_data$logDOR) - 1, max(rep_data$logDOR) + 1))
abline(fit, col = "red", lwd = 2)
legend("topright", legend = paste("Slope p =", round(pval, 4)), bty = "n")
dev.off()

sink("results/Deeks_test_results.txt")
cat("Manual Deeks' regression test p-value =", pval, "\n")
cat("Conclusion: if P > 0.05, no significant publication bias; however, interpret with caution due to small number of studies.\n")
sink()
cat("Deeks' funnel plot generated.\n")

# 8.2 Heterogeneity quantification
tau2_Se <- as.numeric(VarCorr(model_se)$Study)
tau2_Sp <- as.numeric(VarCorr(model_sp)$Study)

# Approximate I² (logit scale, total variance ≈ τ² + π²/3)
total_var_se <- tau2_Se + (pi^2) / 3
I2_Se <- tau2_Se / total_var_se * 100
total_var_sp <- tau2_Sp + (pi^2) / 3
I2_Sp <- tau2_Sp / total_var_sp * 100

# Likelihood ratio test for heterogeneity (compare with null model without study RE)
model_se_null <- glmer(cbind(TP, FN) ~ 1 + (1 | obs_id), data = df_se, family = binomial)
lrt_se <- anova(model_se_null, model_se)
chisq_het_se <- lrt_se$Chisq[2]
p_het_se <- lrt_se$`Pr(>Chisq)`[2]

model_sp_null <- glmer(cbind(TN, FP) ~ 1 + (1 | obs_id), data = df_sp, family = binomial)
lrt_sp <- anova(model_sp_null, model_sp)
chisq_het_sp <- lrt_sp$Chisq[2]
p_het_sp <- lrt_sp$`Pr(>Chisq)`[2]

sink("results/heterogeneity_measures.txt", append = FALSE)
cat("===== Heterogeneity measures =====\n")
cat("Sensitivity: between-study variance τ² =", round(tau2_Se, 4),
    ", approximate I² =", round(I2_Se, 1), "%\n")
cat("Heterogeneity test: LRT χ² =", round(chisq_het_se, 2), ", df = 1, p =", format.pval(p_het_se, digits = 3), "\n")
cat("Specificity: between-study variance τ² =", round(tau2_Sp, 4),
    ", approximate I² =", round(I2_Sp, 1), "%\n")
cat("Heterogeneity test: LRT χ² =", round(chisq_het_sp, 2), ", df = 1, p =", format.pval(p_het_sp, digits = 3), "\n")
cat("Note: I² is approximate, as traditional I² is not directly applicable for multilevel GLMM.\n")
sink()

# 8.3 Sensitivity analysis using representative model dataset
# GLMM on representative data
df_se_rep <- df_rep %>%
  mutate(disease_total = TP + FN) %>%
  filter(disease_total > 0)
model_se_rep <- glmer(cbind(TP, FN) ~ 1 + (1 | Study), data = df_se_rep, family = binomial)
fix_se_rep <- fixef(model_se_rep)
se_fix_rep <- sqrt(diag(vcov(model_se_rep)))
pooled_se_rep <- plogis(fix_se_rep)
pooled_se_ci_rep <- plogis(fix_se_rep + c(-1.96, 1.96) * se_fix_rep)

df_sp_rep <- df_rep %>%
  mutate(healthy_total = FP + TN) %>%
  filter(healthy_total > 0)
model_sp_rep <- glmer(cbind(TN, FP) ~ 1 + (1 | Study), data = df_sp_rep, family = binomial)
fix_sp_rep <- fixef(model_sp_rep)
se_fix_sp_rep <- sqrt(diag(vcov(model_sp_rep)))
pooled_sp_rep <- plogis(fix_sp_rep)
pooled_sp_ci_rep <- plogis(fix_sp_rep + c(-1.96, 1.96) * se_fix_sp_rep)

# Bivariate model on representative data (with 0.5 correction)
df_corr_rep <- df_rep %>%
  mutate(
    TP_c = TP + 0.5, FP_c = FP + 0.5,
    FN_c = FN + 0.5, TN_c = TN + 0.5,
    logit_Se = log(TP_c / FN_c),
    logit_Sp = log(TN_c / FP_c),
    var_logit_Se = 1 / TP_c + 1 / FN_c,
    var_logit_Sp = 1 / TN_c + 1 / FP_c
  )
df_long_rep <- df_corr_rep %>%
  pivot_longer(cols = starts_with("logit_"), names_to = "outcome", values_to = "yi") %>%
  mutate(outcome = gsub("logit_", "", outcome),
         vi = ifelse(outcome == "Se", var_logit_Se, var_logit_Sp))
V_rep <- bldiag(lapply(split(df_long_rep, df_long_rep$Study), function(x) diag(x$vi)))
res_biv_rep <- rma.mv(yi, V_rep, mods = ~ outcome - 1,
                      random = ~ outcome | Study, struct = "UN",
                      data = df_long_rep, method = "REML")
summary(res_biv_rep)
coef_biv_rep <- coef(res_biv_rep)
se_biv_rep <- sqrt(diag(vcov(res_biv_rep)))
pooled_Se_biv_rep <- plogis(coef_biv_rep[1])
pooled_Sp_biv_rep <- plogis(coef_biv_rep[2])
pooled_Se_ci_biv_rep <- plogis(coef_biv_rep[1] + c(-1.96, 1.96) * se_biv_rep[1])
pooled_Sp_ci_biv_rep <- plogis(coef_biv_rep[2] + c(-1.96, 1.96) * se_biv_rep[2])

sink("results/sensitivity_analysis_results.txt")
cat("===== Sensitivity analysis (one representative model per study) =====\n")
cat("\n[GLMM]\n")
cat("Pooled sensitivity (95% CI):", round(pooled_se_rep, 3),
    "(", round(pooled_se_ci_rep[1], 3), "-", round(pooled_se_ci_rep[2], 3), ")\n")
cat("Pooled specificity (95% CI):", round(pooled_sp_rep, 3),
    "(", round(pooled_sp_ci_rep[1], 3), "-", round(pooled_sp_ci_rep[2], 3), ")\n")
cat("\n[Bivariate model (with 0.5)]\n")
cat("Pooled sensitivity (95% CI):", round(pooled_Se_biv_rep, 3),
    "(", round(pooled_Se_ci_biv_rep[1], 3), "-", round(pooled_Se_ci_biv_rep[2], 3), ")\n")
cat("Pooled specificity (95% CI):", round(pooled_Sp_biv_rep, 3),
    "(", round(pooled_Sp_ci_biv_rep[1], 3), "-", round(pooled_Sp_ci_biv_rep[2], 3), ")\n")
sink()

# 8.4 Final forest plots (with overall estimate, sorted by obs_id, including test statistics)
# Ensure df is loaded (if not, read from exploratory data)
if (!exists("df")) {
  df <- read.csv("results/exploratory_data.csv", stringsAsFactors = FALSE)
}

# Sort by obs_id
df <- df[order(df$obs_id), ]

# Extract test statistics and heterogeneity from GLMM models (already fitted)
se_sum <- summary(model_se)
se_coef <- se_sum$coefficients[1, ]
z_se <- se_coef["z value"]
p_se <- se_coef["Pr(>|z|)"]

sp_sum <- summary(model_sp)
sp_coef <- sp_sum$coefficients[1, ]
z_sp <- sp_coef["z value"]
p_sp <- sp_coef["Pr(>|z|)"]

p_se_fmt <- ifelse(p_se < 0.001, "<0.001", sprintf("%.3f", p_se))
p_sp_fmt <- ifelse(p_sp < 0.001, "<0.001", sprintf("%.3f", p_sp))

# Re-extract tau² and I² (already computed, but may not be in environment)
tau2_Se <- as.numeric(VarCorr(model_se)$Study)
tau2_Sp <- as.numeric(VarCorr(model_sp)$Study)
I2_Se <- round(tau2_Se / (tau2_Se + pi^2 / 3) * 100, 1)
I2_Sp <- round(tau2_Sp / (tau2_Sp + pi^2 / 3) * 100, 1)

het_text_se <- paste0("Heterogeneity: LRT χ² = ", round(chisq_het_se, 2),
                      ", df = 1, p = ", format.pval(p_het_se, digits = 3),
                      "; I² = ", I2_Se, "%")
het_text_sp <- paste0("Heterogeneity: LRT χ² = ", round(chisq_het_sp, 2),
                      ", df = 1, p = ", format.pval(p_het_sp, digits = 3),
                      "; I² = ", I2_Sp, "%")

text_se <- paste0("Test for overall effect: z = ", round(z_se, 2),
                  ", p = ", p_se_fmt,
                  "; τ² = ", round(tau2_Se, 4))
text_sp <- paste0("Test for overall effect: z = ", round(z_sp, 2),
                  ", p = ", p_sp_fmt,
                  "; τ² = ", round(tau2_Sp, 4))

# Pooled estimates
pooled_se <- plogis(fixef(model_se))
pooled_se_ci <- plogis(fixef(model_se) + c(-1.96, 1.96) * sqrt(diag(vcov(model_se))))
pooled_sp <- plogis(fixef(model_sp))
pooled_sp_ci <- plogis(fixef(model_sp) + c(-1.96, 1.96) * sqrt(diag(vcov(model_sp))))

# Build label and data for forest plots
study_names <- c(df$obs_id, "Overall (GLMM)")

# Sensitivity
se_values <- c(df$Se, pooled_se)
se_ci_low <- c(df$Se_ci_low, pooled_se_ci[1])
se_ci_high <- c(df$Se_ci_high, pooled_se_ci[2])
se_fmt <- sprintf("%.3f", se_values)
ci_fmt <- sprintf("(%.3f-%.3f)", se_ci_low, se_ci_high)
labeltext_se <- cbind(
  Study = study_names,
  Sensitivity = se_fmt,
  "95% CI" = ci_fmt
)

# Specificity
sp_values <- c(df$Sp, pooled_sp)
sp_ci_low <- c(df$Sp_ci_low, pooled_sp_ci[1])
sp_ci_high <- c(df$Sp_ci_high, pooled_sp_ci[2])
sp_fmt <- sprintf("%.3f", sp_values)
ci_fmt_sp <- sprintf("(%.3f-%.3f)", sp_ci_low, sp_ci_high)
labeltext_sp <- cbind(
  Study = study_names,
  Specificity = sp_fmt,
  "95% CI" = ci_fmt_sp
)

is_summary <- c(rep(FALSE, nrow(df)), TRUE)

# Horizontal lines
line_before_summary <- nrow(df) + 1
hrzl_lines <- list(
  "1" = gpar(lwd = 1, col = "gray50")
)
hrzl_lines[[as.character(line_before_summary)]] <- gpar(lwd = 2, col = "black")

# Sensitivity forest plot
png("results/forest_sensitivity_final.png", width = 12, height = 10, units = "in", res = 300)
forestplot(
  labeltext = labeltext_se,
  mean = se_values,
  lower = se_ci_low,
  upper = se_ci_high,
  is.summary = is_summary,
  xlab = "Sensitivity",
  title = "Forest Plot of Sensitivity (with Pooled Estimate)",
  boxsize = 0.2,
  col = fpColors(box = "royalblue", line = "darkblue", summary = "red"),
  txt_gp = fpTxtGp(label = gpar(cex = 0.8), ticks = gpar(cex = 0.7), xlab = gpar(cex = 1)),
  xticks = seq(0, 1, 0.2),
  grid = TRUE,
  align = c("l", "r", "r"),
  colgap = unit(5, "mm"),
  hrzl_lines = hrzl_lines
)
grid.text(text_se, x = unit(0.02, "npc"), y = unit(0.02, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
grid.text(het_text_se, x = unit(0.02, "npc"), y = unit(0.05, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
dev.off()

# Specificity forest plot
png("results/forest_specificity_final.png", width = 12, height = 10, units = "in", res = 300)
forestplot(
  labeltext = labeltext_sp,
  mean = sp_values,
  lower = sp_ci_low,
  upper = sp_ci_high,
  is.summary = is_summary,
  xlab = "Specificity",
  title = "Forest Plot of Specificity (with Pooled Estimate)",
  boxsize = 0.2,
  col = fpColors(box = "darkgreen", line = "darkgreen", summary = "red"),
  txt_gp = fpTxtGp(label = gpar(cex = 0.8), ticks = gpar(cex = 0.7), xlab = gpar(cex = 1)),
  xticks = seq(0, 1, 0.2),
  grid = TRUE,
  align = c("l", "r", "r"),
  colgap = unit(5, "mm"),
  hrzl_lines = hrzl_lines
)
grid.text(text_sp, x = unit(0.02, "npc"), y = unit(0.02, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
grid.text(het_text_sp, x = unit(0.02, "npc"), y = unit(0.05, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
dev.off()
cat("Forest plots generated! Studies sorted by obs_id; overall effect and heterogeneity tests added at lower-left.\n")

# 8.5 Final summary table (including sensitivity analyses)
final_results <- data.frame(
  Analysis = c("Main (GLMM)", "Main (Bivariate)",
               "Sensitivity (GLMM)", "Sensitivity (Bivariate)"),
  Sensitivity = c(round(pooled_se, 3), round(pooled_Se, 3),
                  round(pooled_se_rep, 3), round(pooled_Se_biv_rep, 3)),
  Sens_CI = c(paste0("(", round(pooled_se_ci[1], 3), "-", round(pooled_se_ci[2], 3), ")"),
              paste0("(", round(pooled_Se_ci[1], 3), "-", round(pooled_Se_ci[2], 3), ")"),
              paste0("(", round(pooled_se_ci_rep[1], 3), "-", round(pooled_se_ci_rep[2], 3), ")"),
              paste0("(", round(pooled_Se_ci_biv_rep[1], 3), "-", round(pooled_Se_ci_biv_rep[2], 3), ")")),
  Specificity = c(round(pooled_sp, 3), round(pooled_Sp, 3),
                  round(pooled_sp_rep, 3), round(pooled_Sp_biv_rep, 3)),
  Spec_CI = c(paste0("(", round(pooled_sp_ci[1], 3), "-", round(pooled_sp_ci[2], 3), ")"),
              paste0("(", round(pooled_Sp_ci[1], 3), "-", round(pooled_Sp_ci[2], 3), ")"),
              paste0("(", round(pooled_sp_ci_rep[1], 3), "-", round(pooled_sp_ci_rep[2], 3), ")"),
              paste0("(", round(pooled_Sp_ci_biv_rep[1], 3), "-", round(pooled_Sp_ci_biv_rep[2], 3), ")"))
)
write.csv(final_results, "results/final_pooled_results_summary.csv", row.names = FALSE)

# 8.6 Comparison plot of pooled estimates (with CI labels)
library(ggplot2)
results_parsed <- final_results %>%
  mutate(
    Sens_low = as.numeric(sub(".*\\((\\d+\\.\\d+)-(\\d+\\.\\d+)\\).*", "\\1", Sens_CI)),
    Sens_high = as.numeric(sub(".*\\((\\d+\\.\\d+)-(\\d+\\.\\d+)\\).*", "\\2", Sens_CI)),
    Spec_low = as.numeric(sub(".*\\((\\d+\\.\\d+)-(\\d+\\.\\d+)\\).*", "\\1", Spec_CI)),
    Spec_high = as.numeric(sub(".*\\((\\d+\\.\\d+)-(\\d+\\.\\d+)\\).*", "\\2", Spec_CI))
  ) %>%
  mutate(
    y_label = paste0(Analysis, "\nSens: ", sprintf("%.3f", Sensitivity),
                     " (", sprintf("%.3f", Sens_low), "-", sprintf("%.3f", Sens_high), ")",
                     "\nSpec: ", sprintf("%.3f", Specificity),
                     " (", sprintf("%.3f", Spec_low), "-", sprintf("%.3f", Spec_high), ")")
  )

sens_data <- results_parsed %>%
  select(y_label, Estimate = Sensitivity, Lower = Sens_low, Upper = Sens_high) %>%
  mutate(Outcome = "Sensitivity")
spec_data <- results_parsed %>%
  select(y_label, Estimate = Specificity, Lower = Spec_low, Upper = Spec_high) %>%
  mutate(Outcome = "Specificity")
plot_data <- bind_rows(sens_data, spec_data)

method_order <- c("Main (GLMM)", "Main (Bivariate)", "Sensitivity (GLMM)", "Sensitivity (Bivariate)")
plot_data$y_label <- factor(plot_data$y_label,
                            levels = results_parsed$y_label[match(method_order, results_parsed$Analysis)])

p <- ggplot(plot_data, aes(x = Estimate, y = y_label, color = Outcome)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.2, position = position_dodge(width = 0.5)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = "Pooled Estimate (95% CI)", y = NULL,
       title = "Comparison of Pooled Estimates from Main and Sensitivity Analyses") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 9, lineheight = 0.8)) +
  scale_color_manual(values = c("Sensitivity" = "blue", "Specificity" = "darkgreen"))

ggsave("results/comparison_plot.png", p, width = 9, height = 5, dpi = 300)
cat("\nAll analyses completed! Comparison plot saved to results/ folder.\n")

# 8.7 SROC curve with AUC and 95% CI
# Use representative data with 0.5 correction
rep_data_mada <- df_rep %>%
  mutate(
    TP = TP + 0.5,
    FP = FP + 0.5,
    FN = FN + 0.5,
    TN = TN + 0.5
  )

fit_reitsma <- reitsma(rep_data_mada[, c("TP", "FN", "FP", "TN")],
                       method = "reml",
                       correction = 0)  # already corrected

auc_obj <- AUC(fit_reitsma)
auc_val <- NA
auc_ci_lb <- NA
auc_ci_ub <- NA
auc_ci_available <- FALSE
if (is.numeric(auc_obj) && length(auc_obj) == 1) {
  auc_val <- auc_obj
} else if (is.list(auc_obj)) {
  if (!is.null(auc_obj$AUC)) {
    auc_val <- auc_obj$AUC
    if (!is.null(auc_obj$ci.lb) && !is.null(auc_obj$ci.ub)) {
      auc_ci_lb <- auc_obj$ci.lb
      auc_ci_ub <- auc_obj$ci.ub
      auc_ci_available <- TRUE
    }
  }
}

sink("results/SROC_AUC_results.txt")
if (!is.na(auc_val)) {
  cat("SROC area under the curve (AUC) based on representative models =", round(auc_val, 4), "\n")
  if (auc_ci_available) {
    cat("AUC 95% CI:", round(auc_ci_lb, 4), "-", round(auc_ci_ub, 4), "\n")
  } else {
    cat("AUC 95% CI not available (model did not provide it).\n")
  }
} else {
  cat("Could not extract AUC value.\n")
}
sink()

png("results/SROC_curve.png", width = 6, height = 6, units = "in", res = 300)
plot(fit_reitsma,
     sroclwd = 2,
     confreg = TRUE,
     predreg = TRUE,
     main = "SROC Curve with AUC and 95% CI")
if (!is.na(auc_val)) {
  if (auc_ci_available) {
    legend_text <- paste0("AUC = ", round(auc_val, 3),
                          " (95% CI: ", round(auc_ci_lb, 3), "-", round(auc_ci_ub, 3), ")")
  } else {
    legend_text <- paste0("AUC = ", round(auc_val, 3))
  }
  legend("bottomright", legend = legend_text, bty = "n", cex = 0.9)
}
dev.off()
cat("SROC curve and AUC generated.\n")

# 8.8 Bivariate model forest plots (same format as GLMM)
if (!exists("pooled_Se") || !exists("pooled_Sp")) {
  # Recompute if not present
  coef_logit <- coef(res_biv)
  se_coef <- sqrt(diag(vcov(res_biv)))
  pooled_Se_logit <- coef_logit[1]
  pooled_Sp_logit <- coef_logit[2]
  pooled_Se <- plogis(pooled_Se_logit)
  pooled_Sp <- plogis(pooled_Sp_logit)
  pooled_Se_ci <- plogis(pooled_Se_logit + c(-1.96, 1.96) * se_coef[1])
  pooled_Sp_ci <- plogis(pooled_Sp_logit + c(-1.96, 1.96) * se_coef[2])
}

# Overall effect tests for bivariate model
z_se_biv <- coef_logit[1] / se_coef[1]
p_se_biv <- 2 * (1 - pnorm(abs(z_se_biv)))
z_sp_biv <- coef_logit[2] / se_coef[2]
p_sp_biv <- 2 * (1 - pnorm(abs(z_sp_biv)))

# Between-study variances
sigma2_study <- res_biv$sigma2[1:2]  # [1]=sensitivity, [2]=specificity
tau2_Se_biv <- sigma2_study[1]
tau2_Sp_biv <- sigma2_study[2]
I2_Se_biv <- tau2_Se_biv / (tau2_Se_biv + (pi^2) / 3) * 100
I2_Sp_biv <- tau2_Sp_biv / (tau2_Sp_biv + (pi^2) / 3) * 100

p_se_fmt_biv <- ifelse(p_se_biv < 0.001, "<0.001", sprintf("%.3f", p_se_biv))
p_sp_fmt_biv <- ifelse(p_sp_biv < 0.001, "<0.001", sprintf("%.3f", p_sp_biv))

text_se_biv <- paste0("Test for overall effect: z = ", round(z_se_biv, 2),
                      ", p = ", p_se_fmt_biv,
                      "; τ² = ", round(tau2_Se_biv, 4))
het_text_se_biv <- paste0("Heterogeneity: I² = ", round(I2_Se_biv, 1), "% (study-level)")
text_sp_biv <- paste0("Test for overall effect: z = ", round(z_sp_biv, 2),
                      ", p = ", p_sp_fmt_biv,
                      "; τ² = ", round(tau2_Sp_biv, 4))
het_text_sp_biv <- paste0("Heterogeneity: I² = ", round(I2_Sp_biv, 1), "% (study-level)")

# Use same df as in GLMM forest plot
if (!exists("df")) {
  df <- read.csv("results/exploratory_data.csv", stringsAsFactors = FALSE)
}
df <- df[order(df$obs_id), ]

study_names <- c(df$obs_id, "Overall (Bivariate Model)")

# Sensitivity
se_values <- c(df$Se, pooled_Se)
se_ci_low <- c(df$Se_ci_low, pooled_Se_ci[1])
se_ci_high <- c(df$Se_ci_high, pooled_Se_ci[2])
se_fmt <- sprintf("%.3f", se_values)
ci_fmt <- sprintf("(%.3f-%.3f)", se_ci_low, se_ci_high)
labeltext_se <- cbind(
  Study = study_names,
  Sensitivity = se_fmt,
  "95% CI" = ci_fmt
)

# Specificity
sp_values <- c(df$Sp, pooled_Sp)
sp_ci_low <- c(df$Sp_ci_low, pooled_Sp_ci[1])
sp_ci_high <- c(df$Sp_ci_high, pooled_Sp_ci[2])
sp_fmt <- sprintf("%.3f", sp_values)
ci_fmt_sp <- sprintf("(%.3f-%.3f)", sp_ci_low, sp_ci_high)
labeltext_sp <- cbind(
  Study = study_names,
  Specificity = sp_fmt,
  "95% CI" = ci_fmt_sp
)

is_summary <- c(rep(FALSE, nrow(df)), TRUE)
hrzl_lines <- list(
  "1" = gpar(lwd = 1, col = "gray50")
)
hrzl_lines[[as.character(nrow(df) + 1)]] <- gpar(lwd = 2, col = "black")

# Sensitivity forest (bivariate)
png("results/forest_sensitivity_bivariate.png", width = 12, height = 10, units = "in", res = 300)
forestplot(
  labeltext = labeltext_se,
  mean = se_values,
  lower = se_ci_low,
  upper = se_ci_high,
  is.summary = is_summary,
  xlab = "Sensitivity",
  title = "Forest Plot of Sensitivity (Bivariate Model with Pooled Estimate)",
  boxsize = 0.2,
  col = fpColors(box = "royalblue", line = "darkblue", summary = "red"),
  txt_gp = fpTxtGp(label = gpar(cex = 0.8), ticks = gpar(cex = 0.7), xlab = gpar(cex = 1)),
  xticks = seq(0, 1, 0.2),
  grid = TRUE,
  align = c("l", "r", "r"),
  colgap = unit(5, "mm"),
  hrzl_lines = hrzl_lines
)
grid.text(text_se_biv, x = unit(0.02, "npc"), y = unit(0.02, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
grid.text(het_text_se_biv, x = unit(0.02, "npc"), y = unit(0.05, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
dev.off()

# Specificity forest (bivariate)
png("results/forest_specificity_bivariate.png", width = 12, height = 10, units = "in", res = 300)
forestplot(
  labeltext = labeltext_sp,
  mean = sp_values,
  lower = sp_ci_low,
  upper = sp_ci_high,
  is.summary = is_summary,
  xlab = "Specificity",
  title = "Forest Plot of Specificity (Bivariate Model with Pooled Estimate)",
  boxsize = 0.2,
  col = fpColors(box = "darkgreen", line = "darkgreen", summary = "red"),
  txt_gp = fpTxtGp(label = gpar(cex = 0.8), ticks = gpar(cex = 0.7), xlab = gpar(cex = 1)),
  xticks = seq(0, 1, 0.2),
  grid = TRUE,
  align = c("l", "r", "r"),
  colgap = unit(5, "mm"),
  hrzl_lines = hrzl_lines
)
grid.text(text_sp_biv, x = unit(0.02, "npc"), y = unit(0.02, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
grid.text(het_text_sp_biv, x = unit(0.02, "npc"), y = unit(0.05, "npc"),
          just = c("left", "bottom"), gp = gpar(cex = 0.9, fontface = "italic"))
dev.off()
cat("\nBivariate forest plots generated (sensitivity and specificity).\n")

# 8.9 Sensitivity analysis: excluding high-risk study Zhang 2024
cat("\n===== Start sensitivity analysis (excluding Zhang 2024) =====\n")
df_no_zhang <- df %>% filter(Study != "Zhang 2024")
cat("After excluding Zhang 2024, remaining observations:", nrow(df_no_zhang), "\n")
cat("Remaining studies:", n_distinct(df_no_zhang$Study), "\n")

df_no_zhang$obs_id <- paste(df_no_zhang$Study, df_no_zhang$Model, sep = "_")

# GLMM sensitivity
df_se_no <- df_no_zhang %>%
  mutate(disease_total = TP + FN) %>%
  filter(disease_total > 0)
model_se_no <- glmer(
  cbind(TP, FN) ~ 1 + (1 | Study) + (1 | obs_id),
  data = df_se_no,
  family = binomial
)

df_sp_no <- df_no_zhang %>%
  mutate(healthy_total = FP + TN) %>%
  filter(healthy_total > 0)
model_sp_no <- glmer(
  cbind(TN, FP) ~ 1 + (1 | Study) + (1 | obs_id),
  data = df_sp_no,
  family = binomial
)

fix_se_no <- fixef(model_se_no)
se_fix_se_no <- sqrt(diag(vcov(model_se_no)))
pooled_se_no <- plogis(fix_se_no)
pooled_se_ci_no <- plogis(fix_se_no + c(-1.96, 1.96) * se_fix_se_no)

fix_sp_no <- fixef(model_sp_no)
se_fix_sp_no <- sqrt(diag(vcov(model_sp_no)))
pooled_sp_no <- plogis(fix_sp_no)
pooled_sp_ci_no <- plogis(fix_sp_no + c(-1.96, 1.96) * se_fix_sp_no)

# Bivariate model without Zhang 2024
df_corr_no <- df_no_zhang %>%
  mutate(
    TP_c = TP + 0.5, FP_c = FP + 0.5,
    FN_c = FN + 0.5, TN_c = TN + 0.5,
    logit_Se = log(TP_c / FN_c),
    logit_Sp = log(TN_c / FP_c),
    var_logit_Se = 1 / TP_c + 1 / FN_c,
    var_logit_Sp = 1 / TN_c + 1 / FP_c
  ) %>%
  select(Study, obs_id, logit_Se, var_logit_Se, logit_Sp, var_logit_Sp)

df_long_no <- df_corr_no %>%
  pivot_longer(cols = starts_with("logit_"), names_to = "outcome", values_to = "yi") %>%
  mutate(
    outcome = gsub("logit_", "", outcome),
    vi = ifelse(outcome == "Se", var_logit_Se, var_logit_Sp)
  ) %>%
  select(Study, obs_id, outcome, yi, vi)

df_long_no$obs_outcome <- paste(df_long_no$obs_id, df_long_no$outcome, sep = "_")
V_no <- bldiag(lapply(split(df_long_no, df_long_no$obs_id), function(x) {
  diag(x$vi)
}))

res_biv_no <- rma.mv(
  yi = yi,
  V = V_no,
  mods = ~ outcome - 1,
  random = list(~ outcome | Study, ~ outcome | obs_id),
  struct = c("UN", "UN"),
  data = df_long_no,
  control = list(optimizer = "optim", optmethod = "BFGS")
)

coef_no <- coef(res_biv_no)
se_coef_no <- sqrt(diag(vcov(res_biv_no)))
pooled_Se_biv_no <- plogis(coef_no[1])
pooled_Sp_biv_no <- plogis(coef_no[2])
pooled_Se_ci_biv_no <- plogis(coef_no[1] + c(-1.96, 1.96) * se_coef_no[1])
pooled_Sp_ci_biv_no <- plogis(coef_no[2] + c(-1.96, 1.96) * se_coef_no[2])

sink("results/sensitivity_excluding_Zhang2024.txt")
cat("==================== Sensitivity analysis: excluding Zhang 2024 ====================\n\n")
cat("[GLMM results]\n")
cat("Pooled sensitivity after exclusion (95% CI):",
    round(pooled_se_no, 3),
    "(", round(pooled_se_ci_no[1], 3), "-", round(pooled_se_ci_no[2], 3), ")\n")
cat("Pooled specificity after exclusion (95% CI):",
    round(pooled_sp_no, 3),
    "(", round(pooled_sp_ci_no[1], 3), "-", round(pooled_sp_ci_no[2], 3), ")\n\n")
cat("[Bivariate model results (with 0.5 correction)]\n")
cat("Pooled sensitivity after exclusion (95% CI):",
    round(pooled_Se_biv_no, 3),
    "(", round(pooled_Se_ci_biv_no[1], 3), "-", round(pooled_Se_ci_biv_no[2], 3), ")\n")
cat("Pooled specificity after exclusion (95% CI):",
    round(pooled_Sp_biv_no, 3),
    "(", round(pooled_Sp_ci_biv_no[1], 3), "-", round(pooled_Sp_ci_biv_no[2], 3), ")\n\n")
cat("==================== Comparison with main analysis (including Zhang 2024) ====================\n")
if (exists("pooled_se") && exists("pooled_sp")) {
  cat("Main analysis GLMM sensitivity:", round(pooled_se, 3),
      " (", round(pooled_se_ci[1], 3), "-", round(pooled_se_ci[2], 3), ")\n")
  cat("Main analysis GLMM specificity:", round(pooled_sp, 3),
      " (", round(pooled_sp_ci[1], 3), "-", round(pooled_sp_ci[2], 3), ")\n")
  cat("\nAfter exclusion GLMM sensitivity:", round(pooled_se_no, 3),
      " (", round(pooled_se_ci_no[1], 3), "-", round(pooled_se_ci_no[2], 3), ")\n")
  cat("After exclusion GLMM specificity:", round(pooled_sp_no, 3),
      " (", round(pooled_sp_ci_no[1], 3), "-", round(pooled_sp_ci_no[2], 3), ")\n")
  cat("\nConclusion: if the pooled estimates and CIs overlap substantially, Zhang 2024 has little impact on overall conclusions.\n")
} else {
  cat("Main analysis objects (pooled_se/pooled_sp) not found; please manually compare with previous results.\n")
}
sink()
cat("\nSensitivity analysis (excluding Zhang 2024) completed! Results saved in results/sensitivity_excluding_Zhang2024.txt\n")

# End of script
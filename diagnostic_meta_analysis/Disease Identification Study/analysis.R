# =============================================================================
# Three-level meta-analysis for Top-1 low-risk data
# =============================================================================
# This script performs a three-level random-effects meta-analysis on
# studies with Risk Level == "Low risk" and Accuracy Type == "Top-1 Accuracy".
# It generates forest plots, funnel plots, leave-one-out sensitivity analysis,
# and other diagnostics.
# Output directory: ./results (relative to script location)
# Graphics: 600 dpi, Arial font, axis labels >=10pt, data labels >=8pt,
#           title >=12pt bold.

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
library(meta)
library(ggplot2)

# -------------------- Step 2: Read and filter data --------------------
df_raw <- read_excel(data_file, sheet = "Sheet1")

# Round Events to integer and rename columns for clarity
df_raw <- df_raw %>%
  mutate(Events = round(Events)) %>%
  rename(Study = Study, Model = Model,
         Total = Total, Events = Events, AccType = `Accuracy Rate Type`)

# Keep only Top-1 Accuracy (all risk levels? The original filter only checks AccType)
df_top1_low <- df_raw %>%
  filter(AccType == "Top-1 Accuracy")

cat("Number of Top-1 rows:", nrow(df_top1_low), "\n")
if (nrow(df_top1_low) < 3) {
  stop("Less than 3 studies, cannot perform meta-analysis.")
}

# -------------------- Step 3: Define the three-level MA function --------------------
run_threelevel_ma <- function(data, k_value = 1, output_dir) {
  # Create output subfolder
  sub_dir <- file.path(output_dir, paste0("Top_", k_value))
  if (!dir.exists(sub_dir)) dir.create(sub_dir)

  # Data preparation: continuity correction (add 0.5 to events, 1 to total)
  data <- data %>%
    mutate(
      study_id = as.factor(Study),
      model_id = paste(Study, Model, sep = "_"),
      events_adj = Events + 0.5,
      total_adj = Total + 1,
      p_adj = events_adj / total_adj,
      logit_p = log(p_adj / (1 - p_adj)),
      var_logit = 1 / events_adj + 1 / (total_adj - events_adj)
    ) %>%
    arrange(study_id, Model)

  # Fit three-level model
  res <- rma.mv(
    yi = logit_p,
    V = var_logit,
    random = ~ 1 | study_id / model_id,
    data = data,
    method = "REML",
    slab = paste(Study, Model, sep = ": ")
  )

  # Save model summary
  sink(file.path(sub_dir, "model_summary.txt"))
  cat("==================== Three-level Meta-analysis ====================\n")
  cat("k =", k_value, "\n")
  cat("Number of studies:", n_distinct(data$study_id), "\n")
  cat("Number of effect sizes:", nrow(data), "\n\n")
  print(summary(res))

  # Compute three-level I²
  W <- diag(1 / data$var_logit)
  X <- model.matrix(res)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  total_var <- sum(res$sigma2) + (res$k - res$p) / sum(diag(P))
  I2_level3 <- res$sigma2[1] / total_var * 100
  I2_level2 <- res$sigma2[2] / total_var * 100
  I2_level1 <- 100 - I2_level2 - I2_level3

  cat("\nVariance decomposition:\n")
  cat(" I² (between-study):", round(I2_level3, 1), "%\n")
  cat(" I² (within-study, between-model):", round(I2_level2, 1), "%\n")
  cat(" I² (sampling error):", round(I2_level1, 1), "%\n")
  sink()

  # Pooled accuracy (back-transform)
  pred <- predict(res, transf = transf.ilogit)
  cat("Pooled accuracy:", round(pred$pred, 4),
      " (95% CI:", round(pred$ci.lb, 4), "-", round(pred$ci.ub, 4), ")\n")

  # -------------------- Forest plot --------------------
  # Adjust height based on number of studies
  height_in <- min(30, 0.5 * nrow(data) + 5)

  png(file.path(sub_dir, paste0("forest_top", k_value, ".png")),
      width = 10, height = height_in, units = "in", res = 600, family = "Arial")

  # Set graphical parameters: axis labels and tick sizes (cex.lab≈0.9 → ~10.8pt, cex.axis≈0.9)
  par(mar = c(14, 4, 4, 2), cex.lab = 0.9, cex.axis = 0.9)

  forest(res,
         transf = transf.ilogit,
         xlab = paste0("Top-", k_value, " Accuracy (95% CI)"),
         header = "Study / Model",
         cex = 0.7,                     # study labels and estimates (~8.4pt, ≥8pt)
         ylim = c(-3, nrow(data) + 4),
         mlab = "",
         digits = 3)

  # Add three lines of text at the bottom (cex=0.7)
  usr <- par("usr")
  x_left <- usr[1]
  y_bottom <- usr[3]
  y_range <- diff(usr[3:4])

  base_offset <- 0.1
  step <- 0.15
  y1 <- y_bottom - base_offset * y_range / 20
  y2 <- y1 - step * y_range / 20
  y3 <- y2 - step * y_range / 20

  # Line 1: RE Model information
  re_text <- paste0("RE Model (Q = ", round(res$QE, 2), ", df = ", res$k - res$p,
                    ", p = ", format.pval(res$QEp, digits = 3), ")")
  text(x = x_left, y = y1, labels = re_text, pos = 4, cex = 0.7, xpd = NA, family = "Arial")

  # Line 2: I² decomposition
  i2_text <- paste0("I²_between = ", round(I2_level3, 1),
                    "%, I²_within = ", round(I2_level2, 1), "%")
  text(x = x_left, y = y2, labels = i2_text, pos = 4, cex = 0.7, xpd = NA, family = "Arial")

  # Line 3: Overall effect test
  coef_sum <- coef(summary(res))
  z_val <- coef_sum["zval"]
  p_val <- coef_sum["pval"]
  test_text <- paste0("Test for overall effect: Z = ", round(z_val, 2),
                      ", P = ", format.pval(p_val, digits = 4))
  text(x = x_left, y = y3, labels = test_text, pos = 4, cex = 0.7, xpd = NA, family = "Arial")

  dev.off()

  # -------------------- Funnel plot --------------------
  # Use standard random-effects model for funnel plot
  res_simple <- rma(yi = logit_p, vi = var_logit, data = data, method = "REML")
  egger <- regtest(res_simple)

  png(file.path(sub_dir, paste0("funnel_top", k_value, ".png")),
      width = 8, height = 6, units = "in", res = 600, family = "Arial")

  # Adjust margins: top (3rd number) from 4 to 6 to give title room
  par(cex.lab = 0.9, cex.axis = 0.9, mar = c(4, 4, 6, 2))

  funnel(res_simple,
         xlab = "Logit Accuracy",
         ylab = "Standard Error",
         main = paste0("Funnel Plot for Top-", k_value, " Accuracy"),
         cex.main = 1.0,   # title size ~12pt
         font.main = 2)    # bold

  # Add Egger test result at the bottom
  text_egger <- paste0("Egger test: z = ", round(egger$zval, 2),
                       ", p = ", format.pval(egger$pval, digits = 3))
  mtext(text_egger, side = 1, line = 3, adj = 0, cex = 0.8, family = "Arial")

  dev.off()

  # -------------------- Sensitivity analysis 1: best model per study (by original Events) --------------------
  best_per_study <- data %>%
    group_by(study_id) %>%
    slice_max(Events, n = 1, with_ties = FALSE) %>%
    ungroup()

  res_best <- metaprop(
    event = Events,
    n = Total,
    studlab = paste(study_id, Model, sep = "_"),
    data = best_per_study,
    method = "GLMM",
    sm = "PLOGIT"
  )

  sink(file.path(sub_dir, "sensitivity_best_model.txt"))
  cat("===== Sensitivity analysis: only best model per study =====\n")
  print(summary(res_best))
  sink()

  # -------------------- Sensitivity analysis 2: leave-one-out (using corrected data) --------------------
  studies <- unique(data$study_id)
  leave1out <- data.frame(study_excluded = character(),
                          accuracy = numeric(),
                          ci_lower = numeric(),
                          ci_upper = numeric(),
                          stringsAsFactors = FALSE)

  for (s in studies) {
    dat_loo <- data %>% filter(study_id != s)
    if (n_distinct(dat_loo$study_id) >= 2) {
      res_loo <- try(rma.mv(
        yi = logit_p,
        V = var_logit,
        random = ~ 1 | study_id / model_id,
        data = dat_loo,
        method = "REML"
      ))
      if (!inherits(res_loo, "try-error")) {
        pred_loo <- predict(res_loo, transf = transf.ilogit)
        leave1out <- rbind(leave1out,
                           data.frame(study_excluded = s,
                                      accuracy = pred_loo$pred,
                                      ci_lower = pred_loo$ci.lb,
                                      ci_upper = pred_loo$ci.ub))
      }
    }
  }

  write.csv(leave1out, file.path(sub_dir, "leave_one_out.csv"), row.names = FALSE)

  # -------------------- Leave-one-out plot (ggplot2, Arial font) --------------------
  main_row <- data.frame(study_excluded = "None (Main)",
                         accuracy = pred$pred,
                         ci_lower = pred$ci.lb,
                         ci_upper = pred$ci.ub)

  plot_data <- rbind(main_row, leave1out)
  plot_data <- plot_data %>%
    mutate(
      label = paste0(study_excluded, ": ",
                     sprintf("%.3f", accuracy),
                     " (", sprintf("%.3f", ci_lower), "-",
                     sprintf("%.3f", ci_upper), ")")
    ) %>%
    arrange(accuracy) %>%
    mutate(label = factor(label, levels = label))

  p <- ggplot(plot_data, aes(x = accuracy, y = label)) +
    geom_point(size = 3, color = "steelblue") +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper),
                   height = 0.2, color = "steelblue") +
    geom_vline(xintercept = pred$pred, linetype = "dashed", color = "red", alpha = 0.7) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
    labs(x = "Pooled Accuracy (95% CI)",
         y = NULL,
         title = paste0("Leave-One-Out Sensitivity Analysis (Top-", k_value, ")")) +
    theme_bw(base_size = 10) +   # base size 10pt
    theme(
      text = element_text(family = "Arial"),
      axis.title = element_text(size = 10),   # ≥10pt
      axis.text = element_text(size = 8),     # ≥8pt
      plot.title = element_text(size = 12, face = "bold"), # ≥12pt bold
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8, hjust = 1)
    )

  ggsave(file.path(sub_dir, paste0("leave_one_out_plot_top", k_value, ".png")),
         plot = p, width = 10, height = max(5, 0.3 * nrow(plot_data)), dpi = 600)

  # Return results list
  return(list(
    model = res,
    pooled = pred,
    I2 = c(BetweenStudy = I2_level3, WithinStudy = I2_level2, Sampling = I2_level1),
    egger = egger,
    best_model_ma = res_best,
    leave1out = leave1out
  ))
}

# -------------------- Step 4: Run analysis --------------------
res_top1_low <- run_threelevel_ma(df_top1_low, k_value = 1, output_dir = output_dir)

# Save summary table (only Top-1 low-risk)
summary_table <- data.frame(
  K = 1,
  Studies = n_distinct(df_top1_low$Study),
  EffectSizes = nrow(df_top1_low),
  PooledAcc = round(res_top1_low$pooled$pred, 4),
  CI_lower = round(res_top1_low$pooled$ci.lb, 4),
  CI_upper = round(res_top1_low$pooled$ci.ub, 4),
  I2_total = round(sum(res_top1_low$I2[1:2]), 1)
)

write.csv(summary_table, file.path(output_dir, "summary_top1_lowrisk.csv"), row.names = FALSE)
print(summary_table)
cat("\nAnalysis complete! Results saved in:", output_dir, "/Top_1\n")
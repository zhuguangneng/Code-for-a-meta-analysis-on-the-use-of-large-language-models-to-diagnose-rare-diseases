# =============================================================================
# Track C: Meta-analysis of LLM vs Human Healthcare Professionals
# =============================================================================
# This script performs:
#   - Top-1: Three-level meta-analysis with a customized forest plot
#   - Top-3/5/10: Descriptive summaries (forest plots for individual ORs)
#   - Leave-one-out sensitivity analysis (forest plot)
# Output directory: ./results (relative to script location)
# Graphics: 300 dpi for forest plots, 300 dpi for funnel plots.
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
library(meta)
library(ggplot2)

# -------------------- Step 2: Read data --------------------
df <- read_excel(data_file, sheet = "Sheet1")
head(df)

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
    AccType = `Accuracy Rate Type`
  )

# -------------------- Step 3: Define function to calculate logOR and variance (with continuity correction) --------------------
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

# -------------------- Step 4: Extract data by k value --------------------
dat_top1 <- df %>% filter(AccType == "Top-1 Accuracy")
dat_top3 <- df %>% filter(AccType == "Top-3 Accuracy")
dat_top5 <- df %>% filter(AccType == "Top-5 Accuracy")
dat_top10 <- df %>% filter(AccType == "Top-10 Accuracy")

cat("Top-1: ", nrow(dat_top1), " comparisons\n")
cat("Top-3: ", nrow(dat_top3), " comparisons\n")
cat("Top-5: ", nrow(dat_top5), " comparisons\n")
cat("Top-10: ", nrow(dat_top10), " comparisons\n")

# -------------------- Step 5: Top-1: Three-level meta-analysis --------------------
if (nrow(dat_top1) >= 3 && n_distinct(dat_top1$Study) >= 2) {
  or_data <- dat_top1 %>%
    rowwise() %>%
    mutate(or_result = list(calc_or(llm_events, llm_total, human_events, human_total))) %>%
    unnest(or_result) %>%
    mutate(comparison_id = paste(Study, Model, sep = "_"))

  write.csv(or_data, file.path(output_dir, "top1_data_with_OR.csv"), row.names = FALSE)

  # Three-level model
  res <- rma.mv(
    yi = logOR,
    V = var_logOR,
    random = ~ 1 | Study / comparison_id,
    data = or_data,
    method = "REML",
    slab = paste(Study, Model, sep = ": ")
  )

  # Robust variance estimation (CR2)
  robust_res <- coef_test(res, vcov = "CR2", cluster = or_data$Study)
  pooled_logOR <- robust_res$beta
  pooled_OR <- exp(pooled_logOR)
  pooled_CI <- exp(pooled_logOR + c(-1, 1) * 1.96 * robust_res$SE)

  # Save summary
  sink(file.path(output_dir, "top1_model_summary.txt"))
  cat("==================== Top-1: Three-level Meta-analysis ====================\n")
  cat("Number of studies:", n_distinct(or_data$Study), "\n")
  cat("Number of comparisons:", nrow(or_data), "\n\n")
  print(summary(res))
  cat("\n--- Robust variance estimation (CR2) ---\n")
  print(robust_res)
  cat("\nPooled OR:", round(pooled_OR, 3),
      " (95% CI:", round(pooled_CI[1], 3), "-", round(pooled_CI[2], 3), ")\n")
  sink()

  # -------------------- Customized forest plot (with 3 decimals) --------------------
  # Prepare label matrix: show LLM events/total and Human events/total
  ilab <- cbind(
    paste0(or_data$llm_events, "/", or_data$llm_total),
    paste0(or_data$human_events, "/", or_data$human_total)
  )
  colnames(ilab) <- c("LLM", "Human")

  # Generate short labels (automatically truncate long labels)
  slab_full <- paste(or_data$Study, or_data$Model, sep = ": ")
  slab_short <- ifelse(nchar(slab_full) > 30,
                       paste0(strtrim(slab_full, 27), "..."),
                       slab_full)

  # Set x-axis range: left -12, right 5 (leave room on right)
  xlim <- c(-12, 5)
  # Extend y-axis lower limit to accommodate more text lines
  ylim <- c(-9, nrow(or_data) + 3)

  # Open PNG device (width 15 inches)
  png(file.path(output_dir, "top1_forest.png"),
      width = 15, height = 0.25 * nrow(or_data) + 7, units = "in", res = 300)

  forest(res,
         xlim = xlim,
         ylim = ylim,
         at = log(c(0.1, 0.2, 0.5, 1, 2, 5, 10)),
         atransf = exp,
         slab = slab_short,
         ilab = ilab,
         ilab.xpos = c(-8, -5),
         ilab.pos = 2,
         xlab = "Odds Ratio (95% CI)",
         header = c("Study / Model", "OR [95% CI]"),
         showweights = TRUE,
         refline = 1,
         mlab = "RE Model (three-level)",
         cex = 0.8,
         digits = 3)

  # Add column headers
  text(x = c(-8, -5), y = nrow(or_data) + 2,
       labels = c("LLM\nEvents/Total", "Human\nEvents/Total"),
       cex = 0.8, font = 2)

  # Calculate statistics
  Qp <- format.pval(res$QEp, digits = 3)
  W <- diag(1 / or_data$var_logOR)
  X <- model.matrix(res)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  total_var <- sum(res$sigma2) + (res$k - res$p) / sum(diag(P))
  I2_total <- (sum(res$sigma2) / total_var) * 100
  z_val <- coef(summary(res))["zval"]
  p_val <- coef(summary(res))["pval"]

  # Line 1: Heterogeneity statistics (y = -4.0)
  text(x = xlim[1], y = -4.0,
       labels = paste0("Heterogeneity: Q = ", round(res$QE, 2),
                       ", df = ", res$k - res$p,
                       ", p = ", Qp,
                       "; I² = ", round(I2_total, 1), "%"),
       pos = 4, cex = 0.8)

  # Line 2: Study-level variances (y = -5.0)
  text(x = xlim[1], y = -5.0,
       labels = paste0("Between-study variance τ² = ", round(res$sigma2[1], 3),
                       ", within-study τ² = ", round(res$sigma2[2], 3)),
       pos = 4, cex = 0.8)

  # Line 3: Overall effect test (standard Z test) (y = -6.0)
  text(x = xlim[1], y = -6.0,
       labels = paste0("Test for overall effect: Z = ", round(z_val, 2),
                       ", p = ", format.pval(p_val, digits = 4)),
       pos = 4, cex = 0.8)

  # Line 4: Robust variance estimation (CR2) results (y = -7.0)
  text(x = xlim[1], y = -7.0,
       labels = paste0("Robust (CR2): t = ", round(robust_res$tstat, 2),
                       ", df = ", round(robust_res$df, 2),
                       ", p = ", format.pval(robust_res$p, digits = 4)),
       pos = 4, cex = 0.8)

  dev.off()

  # -------------------- Publication bias (study averages) --------------------
  study_avg <- or_data %>%
    group_by(Study) %>%
    summarise(avg_logOR = mean(logOR),
              se_avg = sd(logOR) / sqrt(n()))

  res_avg <- rma(yi = avg_logOR, sei = se_avg, data = study_avg, method = "REML")

  png(file.path(output_dir, "top1_funnel.png"), width = 8, height = 6, units = "in", res = 300)
  funnel(res_avg,
         xlab = "Log Odds Ratio",
         ylab = "Standard Error",
         main = "Funnel Plot for Top-1 (Study-level averages)")
  egger <- regtest(res_avg)
  mtext(paste0("Egger test: z = ", round(egger$zval, 2),
               ", p = ", format.pval(egger$pval, digits = 3)),
        side = 1, line = 3, adj = 0)
  dev.off()

  # -------------------- Leave-one-out sensitivity analysis --------------------
  studies <- unique(or_data$Study)
  leave1out <- data.frame()
  for (s in studies) {
    dat_loo <- or_data %>% filter(Study != s)
    if (n_distinct(dat_loo$Study) >= 2) {
      res_loo <- try(rma.mv(
        yi = logOR,
        V = var_logOR,
        random = ~ 1 | Study / comparison_id,
        data = dat_loo,
        method = "REML"
      ))
      if (!inherits(res_loo, "try-error")) {
        robust_loo <- coef_test(res_loo, vcov = "CR2", cluster = dat_loo$Study)
        leave1out <- rbind(leave1out,
                           data.frame(Excluded_Study = s,
                                      OR = exp(robust_loo$beta),
                                      CI_lower = exp(robust_loo$beta - 1.96 * robust_loo$SE),
                                      CI_upper = exp(robust_loo$beta + 1.96 * robust_loo$SE)))
      }
    }
  }
  write.csv(leave1out, file.path(output_dir, "top1_leave_one_out.csv"), row.names = FALSE)

  # -------------------- Leave-one-out forest plot (ggplot2) --------------------
  # Add main analysis row (using pooled_OR and pooled_CI from the main model)
  main_row <- data.frame(
    Excluded_Study = "None (Main)",
    OR = pooled_OR,
    CI_lower = pooled_CI[1],
    CI_upper = pooled_CI[2]
  )

  plot_data <- rbind(main_row, leave1out)

  # Create left-side labels: study name + OR (95% CI) with 3 decimals
  plot_data <- plot_data %>%
    mutate(
      OR_fmt = sprintf("%.3f", OR),
      CI_lower_fmt = sprintf("%.3f", CI_lower),
      CI_upper_fmt = sprintf("%.3f", CI_upper),
      label = paste0(Excluded_Study, ": ", OR_fmt, " (", CI_lower_fmt, "-", CI_upper_fmt, ")")
    ) %>%
    arrange(OR) %>%
    mutate(label = factor(label, levels = label))

  # Plot
  p <- ggplot(plot_data, aes(x = OR, y = label)) +
    geom_point(size = 3, color = "steelblue") +
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.2, color = "steelblue") +
    geom_vline(xintercept = pooled_OR, linetype = "dashed", color = "red", alpha = 0.7) +
    scale_x_continuous(trans = "log", breaks = c(0.2, 0.5, 1, 2), labels = scales::number_format(accuracy = 0.1)) +
    labs(
      x = "Pooled Odds Ratio (95% CI)",
      y = NULL,
      title = "Leave-One-Out Sensitivity Analysis (Top-1)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 9, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )

  ggsave(file.path(output_dir, "top1_leave_one_out_forest.png"),
         plot = p, width = 10, height = max(5, 0.3 * nrow(plot_data)), dpi = 600)

  cat("Leave-one-out forest plot generated.\n")

} else {
  cat("Top-1 data insufficient for meta-analysis.\n")
}

# -------------------- Step 6: Descriptive summaries for Top-3/5/10 --------------------
descriptive_summary <- function(data, k_val, output_dir) {
  if (nrow(data) == 0) {
    cat("Top-", k_val, " has no data\n", sep = "")
    return(NULL)
  }

  dat <- data %>%
    rowwise() %>%
    mutate(or_result = list(calc_or(llm_events, llm_total, human_events, human_total))) %>%
    unnest(or_result) %>%
    mutate(
      OR = exp(logOR),
      ci_lower = exp(logOR - 1.96 * se_logOR),
      ci_upper = exp(logOR + 1.96 * se_logOR)
    ) %>%
    select(Study, Disease_Domain, Model,
           llm_events, llm_total, human_events, human_total,
           logOR, var_logOR, se_logOR, OR, ci_lower, ci_upper)

  write.csv(dat, file.path(output_dir, paste0("top", k_val, "_descriptive.csv")), row.names = FALSE)

  if (nrow(dat) >= 1) {
    ci_range <- range(c(dat$logOR - 1.96 * dat$se_logOR, dat$logOR + 1.96 * dat$se_logOR))
    xlim <- c(min(ci_range) - 0.5, max(ci_range) + 0.5)

    png(file.path(output_dir, paste0("top", k_val, "_forest_descriptive.png")),
        width = 8, height = 0.3 * nrow(dat) + 2, units = "in", res = 300)

    forest(dat$logOR,
           vi = dat$var_logOR,
           slab = paste(dat$Study, dat$Model, sep = ": "),
           xlab = "Odds Ratio (95% CI)",
           refline = 0,
           atransf = exp,
           header = "Study / Model",
           xlim = xlim,
           digits = 3)
    dev.off()
  }

  return(dat)
}

# Run descriptive summaries
descriptive_summary(dat_top3, 3, output_dir)
descriptive_summary(dat_top5, 5, output_dir)
descriptive_summary(dat_top10, 10, output_dir)

# -------------------- Step 7: Summary table by k --------------------
summary_stats <- data.frame(
  K = c(1, 3, 5, 10),
  Studies = c(n_distinct(dat_top1$Study), n_distinct(dat_top3$Study),
              n_distinct(dat_top5$Study), n_distinct(dat_top10$Study)),
  Comparisons = c(nrow(dat_top1), nrow(dat_top3), nrow(dat_top5), nrow(dat_top10)),
  Analysis_Type = c("Meta-analysis", "Descriptive", "Descriptive", "Descriptive")
)

if (exists("res")) {
  summary_stats$Pooled_OR[1] <- round(pooled_OR, 3)
  summary_stats$CI_lower[1] <- round(pooled_CI[1], 3)
  summary_stats$CI_upper[1] <- round(pooled_CI[2], 3)
} else {
  summary_stats$Pooled_OR[1] <- NA
  summary_stats$CI_lower[1] <- NA
  summary_stats$CI_upper[1] <- NA
}

write.csv(summary_stats, file.path(output_dir, "summary_by_k.csv"), row.names = FALSE)

cat("\nAll analyses complete! Results saved in:", output_dir, "\n")
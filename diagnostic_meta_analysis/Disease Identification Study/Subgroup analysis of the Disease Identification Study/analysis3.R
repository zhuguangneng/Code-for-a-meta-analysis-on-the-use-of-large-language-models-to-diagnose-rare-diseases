# =============================================================================
# Subgroup analysis by Model (Top-1 Accuracy, all risk levels)
# =============================================================================
# This script groups studies by Model (with >=2 independent studies forming
# separate subgroups, others pooled as "Others"), performs meta-regression
# to test subgroup differences, and generates a forest plot with subgroup
# summaries and QM test results.
# Output: Forest plot, summary tables, heterogeneity within subgroups.
# Graphics: 600 dpi, Arial font, axis labels >=10pt, data labels >=8pt.

# -------------------- Step 0: Setup --------------------
# Set working directory to the location of this script (if using RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  if (rstudioapi::isAvailable()) {
    setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  }
}
# If not using RStudio, please manually setwd() to the folder containing this script and data.

# Define relative paths
data_file <- "extraction_rate.xlsx"   # Rename your original Excel to this
output_dir <- "results"               # All outputs will go here

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# -------------------- Step 1: Load packages --------------------
library(readxl)
library(dplyr)
library(metafor)

# -------------------- Step 2: Read and filter data --------------------
df_raw <- read_excel(data_file, sheet = "Sheet1")

df <- df_raw %>%
  filter(`Accuracy Rate Type` == "Top-1 Accuracy") %>%  # Top-1 only, no risk restriction
  mutate(Events = round(Events)) %>%
  rename(Study = Study, Model = Model, Total = Total, Events = Events) %>%
  mutate(
    events_adj = Events + 0.5,
    total_adj = Total + 1,
    p_adj = events_adj / total_adj,
    logit_p = log(p_adj / (1 - p_adj)),
    var_logit = 1 / events_adj + 1 / (total_adj - events_adj)
  ) %>%
  arrange(Study, Model)

cat("Total number of effect sizes after filtering:", nrow(df), "\n")

# -------------------- Step 3: Group by Model (based on number of independent studies) --------------------
# Count distinct studies per model
model_counts <- df %>%
  group_by(Model) %>%
  summarise(n_studies = n_distinct(Study), .groups = "drop")

# Create grouping: models with >=2 studies form their own group, otherwise "Others"
model_groups <- model_counts %>%
  mutate(Group = ifelse(n_studies >= 2, Model, "Others")) %>%
  select(Model, Group)

df <- df %>% left_join(model_groups, by = "Model")

# Define factor levels: sorted groups (excluding "Others" first, then "Others" last)
group_order <- c(sort(setdiff(unique(df$Group), "Others")), "Others")
df$Group <- factor(df$Group, levels = group_order)
df <- df %>% arrange(Group, Study, Model)

cat("Subgroup grouping (based on studies >=2):\n")
print(table(df$Group))

# -------------------- Step 4: Test for subgroup differences (meta-regression) --------------------
res_metareg <- try(rma.mv(
  yi = logit_p,
  V = var_logit,
  random = ~ 1 | Study / Model,
  data = df,
  mods = ~ Group,
  method = "REML"
))

if (!inherits(res_metareg, "try-error")) {
  QM_stat <- round(res_metareg$QM, 2)
  QM_df <- res_metareg$QMdf[1]
  QM_pval <- format.pval(res_metareg$QMp, digits = 4)
  cat("\nSubgroup difference test (QM): QM =", QM_stat, ", df =", QM_df, ", P =", QM_pval, "\n")
} else {
  QM_stat <- NA
  QM_pval <- NA
  cat("\nSubgroup difference test did not converge.\n")
}

# -------------------- Step 5: Define function to fit each subgroup --------------------
fit_subgroup <- function(data) {
  if (nrow(data) >= 2) {
    res <- try(rma(yi = logit_p, vi = var_logit, data = data, method = "REML"))
    if (!inherits(res, "try-error")) {
      pred <- predict(res, transf = transf.ilogit)
      return(list(model = res, pred = pred))
    } else {
      return(NULL)
    }
  } else {
    # Single effect size: use normal approximation for CI
    d <- data[1, ]
    p <- d$p_adj
    se <- sqrt(p * (1 - p) / d$total_adj)
    ci_lb <- max(0, p - 1.96 * se)
    ci_ub <- min(1, p + 1.96 * se)
    return(list(single = TRUE, pred = p, ci.lb = ci_lb, ci.ub = ci_ub))
  }
}

group_results <- list()
for (g in levels(df$Group)) {
  sub <- df %>% filter(Group == g)
  if (nrow(sub) > 0) {
    group_results[[g]] <- fit_subgroup(sub)
  }
}

# -------------------- Step 6: Forest plot --------------------
df$row <- 1:nrow(df)
group_rows <- df %>%
  group_by(Group) %>%
  summarise(start = min(row), end = max(row), .groups = "drop")

png(file.path(output_dir, "forest_top1_by_model.png"),
    width = 12, height = 0.5 * nrow(df) + 8,
    units = "in", res = 600, family = "Arial")

par(mar = c(10, 4, 4, 2),
    cex.lab = 0.9, cex.axis = 0.9, cex.main = 1.0, font.main = 2)

forest.default(x = df$logit_p, vi = df$var_logit,
               slab = paste(df$Study, df$Model, sep = ": "),
               xlab = "Top-1 Accuracy (95% CI)",
               cex = 0.7,
               atransf = transf.ilogit,
               header = "Study / Model",
               ylim = c(-(length(group_results) + 4), nrow(df) + 2),
               showweights = FALSE,
               main = "Subgroup by Model (Top-1)")

usr <- par("usr")
x_left <- usr[1]

# Add subgroup labels on the left
for (i in 1:nrow(group_rows)) {
  g <- group_rows$Group[i]
  y_mid <- mean(c(group_rows$start[i], group_rows$end[i]))
  text(x = x_left - 0.05, y = y_mid, labels = g, pos = 2, cex = 0.9, font = 2, xpd = NA)
}

# Add horizontal lines between subgroups
for (i in 1:(nrow(group_rows) - 1)) {
  abline(h = group_rows$end[i] + 0.5, lty = "dotted", col = "gray40")
}

# Add summary polygons for each subgroup at the bottom
bottom_row <- -1
for (g in rev(levels(df$Group))) {
  res <- group_results[[g]]
  if (is.null(res)) next
  if (!is.null(res$single) && res$single) {
    addpoly(x = res$pred, ci.lb = res$ci.lb, ci.ub = res$ci.ub,
            row = bottom_row, cex = 0.8, mlab = paste("Single:", g))
    bottom_row <- bottom_row - 1
  } else if (!is.null(res$model)) {
    addpoly(res$model, row = bottom_row, cex = 0.8,
            mlab = paste0("RE Model (", g, ")"))
    pred <- res$pred
    text(x = usr[2] + 0.02, y = bottom_row,
         labels = paste0("[", round(pred$ci.lb, 3), ", ", round(pred$ci.ub, 3), "]"),
         pos = 4, cex = 0.7, xpd = NA)
    bottom_row <- bottom_row - 1
  }
}

# Bottom annotation: grouping criterion and QM test result
y_base <- bottom_row - 0.5
text(x = x_left, y = y_base,
     labels = "Subgroups: Models with >=2 independent studies; Others = models with only 1 study",
     pos = 4, cex = 0.7, xpd = NA)

if (!is.na(QM_stat)) {
  text(x = x_left, y = y_base - 0.6,
       labels = paste0("Subgroup difference (QM) = ", QM_stat, ", df = ", QM_df, ", P = ", QM_pval),
       pos = 4, cex = 0.7, xpd = NA)
  text(x = x_left, y = y_base - 1.2,
       labels = "Font: Arial | Resolution: 600 DPI",
       pos = 4, cex = 0.7, xpd = NA)
} else {
  text(x = x_left, y = y_base - 0.6,
       labels = "Font: Arial | Resolution: 600 DPI",
       pos = 4, cex = 0.7, xpd = NA)
}

dev.off()

# -------------------- Step 7: Save summary results --------------------
summary_list <- list()
for (g in names(group_results)) {
  res <- group_results[[g]]
  if (is.null(res)) next
  if (!is.null(res$single) && res$single) {
    summary_list[[g]] <- data.frame(Group = g, N_EffectSizes = 1,
                                    Pooled_Accuracy = res$pred,
                                    CI_Lower = res$ci.lb,
                                    CI_Upper = res$ci.ub)
  } else {
    summary_list[[g]] <- data.frame(Group = g, N_EffectSizes = res$model$k,
                                    Pooled_Accuracy = res$pred$pred,
                                    CI_Lower = res$pred$ci.lb,
                                    CI_Upper = res$pred$ci.ub)
  }
}

summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, file.path(output_dir, "summary_top1_by_model.csv"), row.names = FALSE)

# Save meta-regression results (including QM test)
sink(file.path(output_dir, "model_summary_by_model_with_QM.txt"))
if (!inherits(res_metareg, "try-error")) {
  cat("===== Meta-Regression with Group as Moderator =====\n")
  print(summary(res_metareg))
} else {
  cat("Meta-regression did not converge.\n")
}
sink()

cat("\nAnalysis complete! Results saved in:", output_dir, "\n")
cat("Subgroup difference QM =", QM_stat, ", P =", QM_pval, "\n")

# -------------------- Step 8: Extract heterogeneity within each subgroup --------------------
hetero_table <- data.frame()
for (g in names(group_results)) {
  res <- group_results[[g]]
  if (!is.null(res$model)) {
    QE <- res$model$QE
    df_Q <- res$model$k - 1
    p_Q <- res$model$QEp
    I2 <- ifelse(QE > df_Q, (QE - df_Q) / QE * 100, 0)
    hetero_table <- rbind(hetero_table, data.frame(
      Group = g,
      N_Effects = res$model$k,
      Pooled_Accuracy = round(res$pred$pred, 3),
      CI_Lower = round(res$pred$ci.lb, 3),
      CI_Upper = round(res$pred$ci.ub, 3),
      Q_stat = round(QE, 2),
      Q_df = df_Q,
      Q_p = format.pval(p_Q, digits = 3),
      I2_percent = round(I2, 1)
    ))
  } else {
    hetero_table <- rbind(hetero_table, data.frame(
      Group = g,
      N_Effects = 1,
      Pooled_Accuracy = round(res$pred, 3),
      CI_Lower = round(res$ci.lb, 3),
      CI_Upper = round(res$ci.ub, 3),
      Q_stat = NA,
      Q_df = 0,
      Q_p = NA,
      I2_percent = NA
    ))
  }
}

hetero_table <- hetero_table[order(hetero_table$Pooled_Accuracy, decreasing = TRUE), ]
write.csv(hetero_table, file.path(output_dir, "subgroup_heterogeneity_by_model.csv"), row.names = FALSE)

print(hetero_table)
cat("\nSubgroup heterogeneity table saved to:", file.path(output_dir, "subgroup_heterogeneity_by_model.csv"), "\n")
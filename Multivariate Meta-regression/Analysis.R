# ============================================================
# Multivariate Meta-Regression: Independent Effects of 
# Data Contamination Risk and Model Generation on Top-1 Accuracy
# Data: rates_effect_extraction_good.xlsx
# Output: ./results/
# Classification: keyword-based matching for full coverage
# ============================================================

# Load required packages
library(readxl)
library(metafor)
library(dplyr)
library(tidyr)

# Set relative data path (file must be in the same directory as this script)
data_path <- "./rare_disease_rates.xlsx"

# Read data
df_raw <- read_excel(data_path, sheet = "Sheet1")

# Filter Top-1 Accuracy with non-missing Risk Level
df <- df_raw %>%
  filter(`Accuracy Rate Type` == "Top-1 Accuracy", !is.na(`Risk Level`)) %>%
  mutate(
    Events = as.numeric(Events),
    Total = as.numeric(Total)
  )

# Show number of unique model names
all_models <- unique(df$Model)
cat("Total unique model names:", length(all_models), "\n")

# ============================================================
# 1. Define classification rules (keyword-based)
#    New patterns are matched first.
# ============================================================

new_patterns <- c(
  # OpenAI reasoning series
  "GPT-4o",
  "OpenAI-o1", "OpenAI-o3", 
  "ChatGPT-5", "ChatGPT 5",
  # Anthropic 3.5+
  "Claude-3.5", "Claude-3.7",
  # Google Gemini 1.5+
  "Gemini-1.5", "Gemini-2.0",
  # DeepSeek new reasoning models
  "DeepSeek-R1", "DeepSeek-V3",
  # Llama 3.1+ (3.1, 3.2, 3.3)
  "Llama3\\.1", "Llama 3\\.1", "Llama3\\.3", "Llama 3\\.3",
  # Qwen 2.5+
  "Qwen2\\.5", "Qwen 2\\.5",
  # Other specific new models
  "Gemini Experimental",
  "QwQ",
  "Baichuan-M1"
)

old_patterns <- c(
  "GPT-3.5", "GPT-4[^o]", "GPT-4V",
  "Claude-3[^.]",
  "Gemini Pro", "Gemini-1.0",
  "Llama 2", "Llama2", "Llama-2",
  "Llama 3[^.]", "Llama3[^.]",
  "Qwen1\\.5", "Qwen 1\\.5",
  "Mistral", "Mixtral",
  "Meditron", "MedLM",
  "Vicuna", "Bard", "ERNIE", "Bing",
  "Cohere", "Phi3", "Gemma2", "UltraMedical", "Medllama", "Medfound",
  "Perplexity", "DiagnoseGPT", "MedGemma"
)

# ============================================================
# 2. Classify each model
# ============================================================

classify_model <- function(model_name) {
  for (pat in new_patterns) {
    if (grepl(pat, model_name, ignore.case = TRUE)) return("New")
  }
  for (pat in old_patterns) {
    if (grepl(pat, model_name, ignore.case = TRUE)) return("Old")
  }
  return("UNCLASSIFIED")
}

df <- df %>%
  rowwise() %>%
  mutate(model_gen = classify_model(Model)) %>%
  ungroup()

# Check for unclassified models
unclassified <- df %>% filter(model_gen == "UNCLASSIFIED")
if (nrow(unclassified) > 0) {
  cat("WARNING: The following models could not be classified. Please update rules.\n")
  print(unique(unclassified$Model))
  stop("Unclassified models exist. Please adjust new_patterns or old_patterns and rerun.")
} else {
  cat("All models successfully classified.\n")
}

# Classification summary
table(df$model_gen, df$`Risk Level`)

# ============================================================
# 3. Data preprocessing: keep Low/High risk only
# ============================================================
df_clean <- df %>% filter(`Risk Level` %in% c("Low risk", "High risk"))
df_clean$risk_binary <- ifelse(df_clean$`Risk Level` == "Low risk", 1, 0)
df_clean$gen_binary <- ifelse(df_clean$model_gen == "New", 1, 0)

# Continuity correction for zero or full events
df_clean <- df_clean %>%
  mutate(
    Events_cor = ifelse(Events == 0, 0.5, ifelse(Events == Total, Total - 0.5, Events)),
    Total_cor = Total,
    yi = log((Events_cor) / (Total_cor - Events_cor)),
    vi = 1 / Events_cor + 1 / (Total_cor - Events_cor)
  )

df_clean$obs_id <- 1:nrow(df_clean)

# ============================================================
# 4. Multivariate meta-regression
# ============================================================

# Model 1: Main effects
res_main <- rma.mv(
  yi = yi,
  V = vi,
  mods = ~ risk_binary + gen_binary,
  random = ~ 1 | Study / obs_id,
  data = df_clean,
  method = "REML",
  test = "t"
)

# Model 2: Interaction
res_interact <- rma.mv(
  yi = yi,
  V = vi,
  mods = ~ risk_binary * gen_binary,
  random = ~ 1 | Study / obs_id,
  data = df_clean,
  method = "REML",
  test = "t"
)

# Likelihood ratio test
lrt <- anova(res_main, res_interact)

# Subgroup estimates (four groups)
df_clean$subgroup <- interaction(df_clean$risk_binary, df_clean$gen_binary, sep = "_")
res_sub <- rma.mv(
  yi = yi,
  V = vi,
  mods = ~ subgroup - 1,
  random = ~ 1 | Study / obs_id,
  data = df_clean,
  method = "REML"
)
sub_est <- predict(res_sub, newmods = diag(4))
sub_df <- data.frame(
  Subgroup = c("High risk + Old", "High risk + New", "Low risk + Old", "Low risk + New"),
  Estimate_logit = sub_est$pred,
  CI_lb_logit = sub_est$ci.lb,
  CI_ub_logit = sub_est$ci.ub,
  Estimate_prob = plogis(sub_est$pred),
  CI_lb_prob = plogis(sub_est$ci.lb),
  CI_ub_prob = plogis(sub_est$ci.ub)
)

# ============================================================
# 5. Output results to ./results/ folder (relative path)
# ============================================================
output_dir <- "./results"
if (!dir.exists(output_dir)) dir.create(output_dir)

sink(file.path(output_dir, "Meta_regression_results_contamination_generation.txt"))

cat("==========================================\n")
cat("Multivariate Meta-Regression: Top-1 Accuracy\n")
cat("Total observations:", nrow(df_clean), "\n")
cat("Number of studies:", length(unique(df_clean$Study)), "\n")
cat("\nClassification rules:\n")
cat("New patterns:", paste(new_patterns, collapse=", "), "\n")
cat("Old patterns:", paste(old_patterns, collapse=", "), "\n")
cat("\n----------- Model 1: Main effects ----------\n")
print(summary(res_main))
cat("\n----------- Model 2: Interaction ----------\n")
print(summary(res_interact))
cat("\n----------- Model comparison (LRT) ----------\n")
print(lrt)
cat("\n----------- Subgroup estimates (probability scale) ----------\n")
print(sub_df)

sink()

# Save coefficient table (main model)
coef_table <- data.frame(
  Predictor = rownames(res_main$b),
  Estimate = res_main$b,
  SE = sqrt(diag(res_main$vb)),
  df = res_main$df,
  t_value = res_main$zval,
  p_value = res_main$pval
)
write.csv(coef_table, file = file.path(output_dir, "Coefficient_table_main_model.csv"), row.names = FALSE)

# Save subgroup estimates
write.csv(sub_df, file = file.path(output_dir, "Subgroup_estimates.csv"), row.names = FALSE)

# Save full cleaned data with classification
write.csv(df_clean, file = file.path(output_dir, "Full_data_with_classification.csv"), row.names = FALSE)

# Save classification lookup table
classification_summary <- df_clean %>%
  select(Study, Model, model_gen, `Risk Level`) %>%
  distinct()
write.csv(classification_summary, file = file.path(output_dir, "Model_classification_lookup.csv"), row.names = FALSE)

cat("\nAll results have been saved to the './results/' folder.\n")
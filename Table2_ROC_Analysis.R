#===============================================
# R Script for Comprehensive ROC Analysis by Gender and Total
#===============================================

# 1. Install and load required packages
packages <- c("pROC", "dplyr", "readr", "purrr", "tibble", "ggplot2", "patchwork")
installed <- rownames(installed.packages())

for (pkg in packages) {
  if (!pkg %in% installed) install.packages(pkg, dependencies = TRUE)
  library(pkg, character.only = TRUE)
}

# 2. Load data
df <- read.csv("C:/Users/DELL NOAVAR/Desktop/Tarh3.csv")

# 3. Prepare data
df <- df %>%
  filter(Gender %in% c(1, 2)) %>%
  mutate(
    Gender = factor(
      Gender,
      levels = c(1, 2),
      labels = c("Male", "Female")
    )
  )

# 4. Define predictors and groups
predictors <- c("BSA", "CI", "WWI", "WHHR", "LCI", "CMI")
groups <- c("Total", levels(df$Gender))

# 5. Function to compute ROC metrics for one predictor
compute_metrics <- function(data, predictor) {
  roc_obj <- roc(
    response = data$Hypertension,
    predictor = data[[predictor]],
    quiet = TRUE
  )
  
  # All available cutoff metrics at optimal Youden
  youden_vals <- coords(
    roc_obj,
    x = "best",
    best.method = "youden",
    ret = c(
      "threshold", "sensitivity", "specificity",
      "accuracy", "youden", "ppv", "npv", "tn", "tp", "fn", "fp"
    ),
    transpose = FALSE
  )
  
  # All available cutoff metrics at closest to (0,1)
  closest_vals <- coords(
    roc_obj,
    x = "best",
    best.method = "closest.topleft",
    ret = c(
      "threshold", "sensitivity", "specificity",
      "accuracy", "ppv", "npv", "tn", "tp", "fn", "fp"
    ),
    transpose = FALSE
  )
  
  tibble(
    Predictor = predictor,
    AUC = as.numeric(auc(roc_obj)),
    
    Youden_Threshold   = youden_vals["threshold"],
    Sensitivity_Youden = youden_vals["sensitivity"],
    Specificity_Youden = youden_vals["specificity"],
    Accuracy_Youden    = youden_vals["accuracy"],
    Youden_Index       = youden_vals["youden"],
    PPV_Youden         = youden_vals["ppv"],
    NPV_Youden         = youden_vals["npv"],
    TP_Youden          = youden_vals["tp"],
    TN_Youden          = youden_vals["tn"],
    FP_Youden          = youden_vals["fp"],
    FN_Youden          = youden_vals["fn"],
    
    Closest_Threshold   = closest_vals["threshold"],
    Sensitivity_Closest = closest_vals["sensitivity"],
    Specificity_Closest = closest_vals["specificity"],
    Accuracy_Closest    = closest_vals["accuracy"],
    PPV_Closest         = closest_vals["ppv"],
    NPV_Closest         = closest_vals["npv"],
    TP_Closest          = closest_vals["tp"],
    TN_Closest          = closest_vals["tn"],
    FP_Closest          = closest_vals["fp"],
    FN_Closest          = closest_vals["fn"]
  )
}

# 6. Loop over groups and predictors to collect metrics
results <- map_dfr(groups, function(grp) {
  data_sub <- if (grp == "Total") df else filter(df, Gender == grp)
  metrics <- map_dfr(predictors, ~ compute_metrics(data_sub, .x))
  mutate(metrics, Group = grp) %>% select(Group, everything())
})

# Print the combined metrics table
print(results)

# 7. Plot ROC curves per group
plots <- map(groups, function(grp) {
  data_sub <- if (grp == "Total") df else filter(df, Gender == grp)
  
  roc_list <- map(
    predictors,
    ~ roc(
      response = data_sub$Hypertension,
      predictor = data_sub[[.x]],
      quiet = TRUE
    )
  )
  names(roc_list) <- predictors
  
  ggroc(roc_list, legacy.axes = TRUE) +
    labs(
      title = paste0("ROC Curves: ", grp),
      subtitle = paste(predictors, collapse = ", "),
      x = "1 - Specificity",
      y = "Sensitivity",
      color = "Predictor"
    ) +
    theme_minimal()
})

# Arrange and display all plots vertically
wrap_plots(plots, ncol = 1)




#=========================================================
# ROC analysis (Clean Version without P-value)
#=========================================================

library(pROC)

# 1. Load data
df <- read.csv("C:/Users/DELL NOAVAR/Desktop/Tarh3.csv", stringsAsFactors = FALSE)

# 2. Preprocess
df <- df[!is.na(df$Hypertension) & df$Gender %in% c(1, 2), ]
df$Gender <- factor(df$Gender, levels = c(1, 2), labels = c("Male", "Female"))

predictors <- c("CMI", "LCI", "CI", "WWI", "BSA", "WHHR")
groups <- c("ALL", "Male", "Female")

analyze_one <- function(data, predictor, group_name) {
  data_sub <- data[!is.na(data$Hypertension) & !is.na(data[[predictor]]), ]
  
  if (nrow(data_sub) == 0 || length(unique(data_sub$Hypertension)) < 2) {
    return(data.frame(Group=group_name, Indicator=predictor, Youden_Threshold=NA, ROC01=NA, Max_Efficiency=NA, Sens=NA, Spec=NA, AUC=NA, CI_Lower=NA, CI_Upper=NA))
  }
  
  roc_obj <- pROC::roc(response = data_sub$Hypertension, predictor = data_sub[[predictor]], quiet = TRUE)
  pts <- pROC::coords(roc_obj, x = "all", ret = c("threshold", "sensitivity", "specificity", "accuracy", "youden"), transpose = FALSE)
  
  y_row <- pts[which.max(pts$youden), ]
  o_row <- pts[which.min(sqrt((1-pts$specificity)^2 + (1-pts$sensitivity)^2)), ]
  e_row <- pts[which.max(pts$accuracy), ]
  
  auc_val <- as.numeric(pROC::auc(roc_obj))
  auc_ci <- as.numeric(pROC::ci.auc(roc_obj, conf.level = 0.95))
  
  data.frame(
    Group = group_name,
    Indicator = predictor,
    Youden_Threshold = y_row$threshold,
    ROC01 = o_row$threshold,
    Max_Efficiency = e_row$threshold,
    Sens = 100 * y_row$sensitivity,
    Spec = 100 * y_row$specificity,
    AUC = auc_val,
    CI_Lower = auc_ci[1],
    CI_Upper = auc_ci[3]
  )
}

# 3. Execution
results_list <- list()
for (g in groups) {
  data_group <- if (g == "ALL") df else df[df$Gender == g, ]
  for (p in predictors) results_list[[length(results_list) + 1]] <- analyze_one(data_group, p, g)
}

final_table <- do.call(rbind, results_list)

# 4. Formatting
final_table$AUC_CI <- sprintf("%.2f (%.2f, %.2f)", final_table$AUC, final_table$CI_Lower, final_table$CI_Upper)
final_table <- final_table[, c("Group", "Indicator", "Youden_Threshold", "ROC01", "Max_Efficiency", "Sens", "Spec", "AUC_CI")]

names(final_table) <- c("Group", "Indicator", "Youden Threshold", "ROC01", "Max Efficiency", "Sensitivity (%)", "Specificity (%)", "AUC (95% CI)")

print(final_table, row.names = FALSE)
write.csv(final_table, "Table2_Final.csv", row.names = FALSE)

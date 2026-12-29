library(tidyverse)

# Create output folders
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# Load cleaned dataset
patient_data_clean <- read_csv(
  "data/patient_data_clean.csv",
  show_col_types = FALSE
)

# Prepare data for Question 2
los_data <- patient_data_clean |>
  drop_na(
    LOS, Age, Gender, AdmissionType, Department,
    DiagnosisCategory, Comorbidity_Count, PreviousAdmissions
  ) |>
  mutate(
    across(
      c(Gender, AdmissionType, Department, DiagnosisCategory),
      factor
    )
  )

if (nrow(los_data) == 0 || any(los_data$LOS < 0)) {
  stop("Invalid or insufficient observations for LOS analysis.")
}

print(paste("Complete observations:", nrow(los_data)))

# Descriptive summary
los_summary <- los_data |>
  summarise(
    Observations = n(),
    Mean_LOS = mean(LOS),
    Median_LOS = median(LOS),
    Standard_Deviation = sd(LOS),
    Minimum_LOS = min(LOS),
    Maximum_LOS = max(LOS),
    Zero_Day_Stays = sum(LOS == 0),
    Stays_30_Days_Or_More = sum(LOS >= 30)
  )

write_csv(los_summary, "results/q2_los_summary.csv")

# Define regression formulas
predictors <- "Age + Gender + AdmissionType + Department + DiagnosisCategory + Comorbidity_Count + PreviousAdmissions"

original_formula <- as.formula(paste("LOS ~", predictors))
log_formula <- as.formula(paste("log(LOS + 1) ~", predictors))
sqrt_formula <- as.formula(paste("sqrt(LOS) ~", predictors))

# Fit three regression models
los_model <- lm(original_formula, data = los_data)
los_log_model <- lm(log_formula, data = los_data)
los_sqrt_model <- lm(sqrt_formula, data = los_data)

# Model diagnostics
models <- list(
  original = los_model,
  log = los_log_model,
  sqrt = los_sqrt_model
)

for (model_name in names(models)) {
  png(
    paste0("figures/", model_name, "_los_model_diagnostics.png"),
    width = 1200,
    height = 1000,
    res = 150
  )
  
  par(mfrow = c(2, 2))
  plot(models[[model_name]])
  dev.off()
}

# Plot LOS distribution
los_plot <- ggplot(los_data, aes(x = LOS)) +
  geom_histogram(bins = 30, fill = "steelblue", colour = "white") +
  labs(
    title = "Distribution of Length of Stay",
    x = "Length of Stay (days)",
    y = "Number of Patients"
  ) +
  theme_minimal()

ggsave(
  "figures/length_of_stay_distribution_q2.png",
  los_plot,
  width = 8,
  height = 5,
  dpi = 300
)

# Compare model fit statistics
model_fit_comparison <- tibble(
  Model = c("Original", "Log", "Square root"),
  Observations = map_int(models, nobs),
  R_squared = map_dbl(models, ~ summary(.x)$r.squared),
  Adjusted_R_squared = map_dbl(models, ~ summary(.x)$adj.r.squared),
  Residual_Standard_Error = map_dbl(models, sigma)
)

write_csv(
  model_fit_comparison,
  "results/q2_model_fit_comparison.csv"
)

# Repeated five-fold cross-validation
set.seed(123)

number_of_folds <- 5
number_of_repeats <- 10

los_data_cv <- los_data |>
  mutate(
    log_LOS = log(LOS + 1),
    sqrt_LOS = sqrt(LOS)
  )

cv_results <- map_dfr(
  seq_len(number_of_repeats),
  function(repeat_number) {
    
    fold_id <- sample(
      rep(seq_len(number_of_folds), length.out = nrow(los_data_cv))
    )
    
    map_dfr(
      seq_len(number_of_folds),
      function(fold) {
        
        train_data <- los_data_cv[fold_id != fold, ]
        test_data <- los_data_cv[fold_id == fold, ]
        
        original_fit <- lm(original_formula, data = train_data)
        
        log_fit <- lm(
          as.formula(paste("log_LOS ~", predictors)),
          data = train_data
        )
        
        sqrt_fit <- lm(
          as.formula(paste("sqrt_LOS ~", predictors)),
          data = train_data
        )
        
        # Original model predictions
        pred_original <- predict(original_fit, newdata = test_data)
        
        # Log model predictions with smearing correction
        smearing_factor <- mean(exp(residuals(log_fit)))
        
        pred_log <- exp(
          predict(log_fit, newdata = test_data)
        ) * smearing_factor - 1
        
        # Square-root model predictions with variance correction
        sqrt_residual_variance <- mean(residuals(sqrt_fit)^2)
        
        pred_sqrt <- predict(sqrt_fit, newdata = test_data)^2 +
          sqrt_residual_variance
        
        predictions <- list(
          Original = pmax(pred_original, 0),
          Log = pmax(pred_log, 0),
          `Square root` = pmax(pred_sqrt, 0)
        )
        
        map_dfr(names(predictions), function(model_name) {
          
          prediction <- predictions[[model_name]]
          actual <- test_data$LOS
          
          tibble(
            Repeat = repeat_number,
            Fold = fold,
            Model = model_name,
            RMSE = sqrt(mean((actual - prediction)^2)),
            MAE = mean(abs(actual - prediction))
          )
        })
      }
    )
  }
)

# Summarise cross-validation results
cv_summary <- cv_results |>
  group_by(Model) |>
  summarise(
    Mean_RMSE = mean(RMSE),
    SD_RMSE = sd(RMSE),
    Mean_MAE = mean(MAE),
    SD_MAE = sd(MAE),
    .groups = "drop"
  )

write_csv(cv_summary, "results/q2_model_comparison.csv")

# Cross-validation comparison plot
cv_plot <- cv_results |>
  pivot_longer(
    cols = c(RMSE, MAE),
    names_to = "Metric",
    values_to = "Value"
  ) |>
  ggplot(aes(x = Model, y = Value, fill = Model)) +
  geom_boxplot(show.legend = FALSE) +
  facet_wrap(~Metric, scales = "free_y") +
  labs(
    title = "Repeated Cross-Validation Model Comparison",
    x = "Model",
    y = "Prediction Error"
  ) +
  theme_minimal()

ggsave(
  "figures/q2_cross_validation_comparison.png",
  cv_plot,
  width = 8,
  height = 5,
  dpi = 300
)

# Sensitivity analysis excluding the two longest stays
extreme_observations <- los_data |>
  arrange(desc(LOS)) |>
  slice_head(n = 2)

los_data_sensitivity <- los_data |>
  filter(!PatientID %in% extreme_observations$PatientID)

los_log_sensitivity_model <- lm(
  log_formula,
  data = los_data_sensitivity
)

# Compare primary and sensitivity models
sensitivity_comparison <- tibble(
  Model = c(
    "Log model - all observations",
    "Log model - excluding two longest stays"
  ),
  Observations = c(
    nobs(los_log_model),
    nobs(los_log_sensitivity_model)
  ),
  R_squared = c(
    summary(los_log_model)$r.squared,
    summary(los_log_sensitivity_model)$r.squared
  ),
  Adjusted_R_squared = c(
    summary(los_log_model)$adj.r.squared,
    summary(los_log_sensitivity_model)$adj.r.squared
  ),
  Residual_Standard_Error = c(
    sigma(los_log_model),
    sigma(los_log_sensitivity_model)
  )
)

write_csv(
  sensitivity_comparison,
  "results/q2_sensitivity_comparison.csv"
)

# Compare coefficients between sensitivity models
extract_coefficients <- function(model, model_name) {
  
  coefficient_table <- as.data.frame(coef(summary(model)))
  confidence_intervals <- as.data.frame(confint(model))
  
  coefficient_table$Term <- rownames(coefficient_table)
  confidence_intervals$Term <- rownames(confidence_intervals)
  
  coefficient_table |>
    left_join(confidence_intervals, by = "Term") |>
    transmute(
      Term,
      Model = model_name,
      Estimate,
      Standard_Error = `Std. Error`,
      Statistic = `t value`,
      P_Value = `Pr(>|t|)`,
      Confidence_Lower = `2.5 %`,
      Confidence_Upper = `97.5 %`
    )
}

coefficient_comparison <- bind_rows(
  extract_coefficients(los_log_model, "All observations"),
  extract_coefficients(
    los_log_sensitivity_model,
    "Excluding two longest stays"
  )
)

write_csv(
  coefficient_comparison,
  "results/q2_sensitivity_coefficients.csv"
)

# Display final results
print("LENGTH OF STAY SUMMARY")
print(los_summary)

print("MODEL FIT COMPARISON")
print(model_fit_comparison)

print("CROSS-VALIDATION RESULTS")
print(cv_summary)

print("SENSITIVITY COMPARISON")
print(sensitivity_comparison)

print("SENSITIVITY COEFFICIENTS")
print(coefficient_comparison)

print("QUESTION 2 ANALYSIS COMPLETED")

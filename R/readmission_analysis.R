library(tidyverse)

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

patient_data_clean <- read_csv(
  "data/patient_data_clean.csv",
  show_col_types = FALSE
)

readmission_data <- patient_data_clean |>
  drop_na(
    Readmission30, Age, Gender, AdmissionType,
    Department, DiagnosisCategory, Comorbidity_Count,
    PreviousAdmissions, LOS
  ) |>
  mutate(
    Readmission30 = factor(Readmission30, levels = c("No", "Yes")),
    Gender = factor(Gender),
    AdmissionType = factor(AdmissionType),
    Department = factor(Department),
    DiagnosisCategory = factor(DiagnosisCategory)
  )

if (nrow(readmission_data) == 0 ||
    nlevels(droplevels(readmission_data$Readmission30)) != 2) {
  stop("Insufficient outcome categories.")
}

readmission_data <- readmission_data |>
  mutate(Readmission30 = droplevels(Readmission30))

print(paste("Complete observations:", nrow(readmission_data)))
print(paste("Readmissions:", sum(readmission_data$Readmission30 == "Yes")))
print(paste("Non-readmissions:", sum(readmission_data$Readmission30 == "No")))

readmission_summary <- readmission_data |>
  count(Readmission30, name = "Frequency") |>
  mutate(Percentage = Frequency / sum(Frequency) * 100)

write_csv(readmission_summary, "results/q4_readmission_summary.csv")

readmission_formula <- Readmission30 ~ Age + Gender + AdmissionType +
  Department + DiagnosisCategory + Comorbidity_Count +
  PreviousAdmissions + LOS

readmission_model <- glm(
  readmission_formula,
  data = readmission_data,
  family = binomial(link = "logit")
)

if (!isTRUE(readmission_model$converged)) {
  stop("The logistic regression model did not converge.")
}

coefficient_table <- as.data.frame(
  summary(readmission_model)$coefficients
)

coefficient_table$Term <- rownames(coefficient_table)

confidence_intervals <- suppressMessages(
  confint(readmission_model)
)

odds_ratio_table <- coefficient_table |>
  as_tibble() |>
  mutate(
    Odds_Ratio = exp(Estimate),
    Confidence_Lower = exp(confidence_intervals[Term, 1]),
    Confidence_Upper = exp(confidence_intervals[Term, 2])
  ) |>
  rename(
    Standard_Error = `Std. Error`,
    Z_Value = `z value`,
    P_Value = `Pr(>|z|)`
  ) |>
  select(
    Term, Estimate, Standard_Error, Z_Value,
    P_Value, Odds_Ratio, Confidence_Lower,
    Confidence_Upper
  )

write_csv(odds_ratio_table, "results/q4_odds_ratios.csv")

calculate_metrics <- function(actual, predicted_probability) {
  
  actual_binary <- as.integer(actual == "Yes")
  
  predicted_class <- if_else(
    predicted_probability >= 0.5, "Yes", "No"
  )
  
  true_positive <- sum(actual == "Yes" & predicted_class == "Yes")
  true_negative <- sum(actual == "No" & predicted_class == "No")
  false_positive <- sum(actual == "No" & predicted_class == "Yes")
  false_negative <- sum(actual == "Yes" & predicted_class == "No")
  
  tibble(
    AUC = (
      sum(rank(predicted_probability)[actual_binary == 1]) -
        sum(actual_binary == 1) *
        (sum(actual_binary == 1) + 1) / 2
    ) / (
      sum(actual_binary == 1) * sum(actual_binary == 0)
    ),
    Brier_Score = mean(
      (actual_binary - predicted_probability)^2
    ),
    Sensitivity = true_positive /
      (true_positive + false_negative),
    Specificity = true_negative /
      (true_negative + false_positive)
  )
}

set.seed(123)

number_of_folds <- 10
number_of_repeats <- 10

readmission_cv_results <- map_dfr(
  seq_len(number_of_repeats),
  function(repeat_number) {
    
    fold_assignments <- integer(nrow(readmission_data))
    
    for (outcome in levels(readmission_data$Readmission30)) {
      
      outcome_indices <- which(
        readmission_data$Readmission30 == outcome
      )
      
      fold_assignments[outcome_indices] <- sample(
        rep(seq_len(number_of_folds),
            length.out = length(outcome_indices))
      )
    }
    
    map_dfr(
      seq_len(number_of_folds),
      function(fold) {
        
        train_data <- readmission_data[
          fold_assignments != fold, ]
        
        test_data <- readmission_data[
          fold_assignments == fold, ]
        
        cv_model <- glm(
          readmission_formula,
          data = train_data,
          family = binomial(link = "logit")
        )
        
        if (!isTRUE(cv_model$converged)) {
          stop("A cross-validation model failed to converge.")
        }
        
        predicted_probability <- predict(
          cv_model,
          newdata = test_data,
          type = "response"
        )
        
        calculate_metrics(
          test_data$Readmission30,
          predicted_probability
        ) |>
          mutate(
            Repeat = repeat_number,
            Fold = fold
          )
      }
    )
  }
)

cv_summary <- readmission_cv_results |>
  summarise(
    Mean_AUC = mean(AUC, na.rm = TRUE),
    SD_AUC = sd(AUC, na.rm = TRUE),
    Mean_Brier_Score = mean(Brier_Score, na.rm = TRUE),
    SD_Brier_Score = sd(Brier_Score, na.rm = TRUE),
    Mean_Sensitivity = mean(Sensitivity, na.rm = TRUE),
    Mean_Specificity = mean(Specificity, na.rm = TRUE)
  )

write_csv(cv_summary, "results/q4_cross_validation_summary.csv")

set.seed(456)

pooled_predictions <- vector("list", number_of_repeats)

for (repeat_number in seq_len(number_of_repeats)) {
  fold_assignments <- integer(nrow(readmission_data))
  
  for (outcome in levels(readmission_data$Readmission30)) {
    outcome_indices <- which(
      readmission_data$Readmission30 == outcome
    )
    fold_assignments[outcome_indices] <- sample(
      rep(seq_len(number_of_folds),
          length.out = length(outcome_indices))
    )
  }
  
  pooled_predictions[[repeat_number]] <- map_dfr(
    seq_len(number_of_folds),
    function(fold) {
      
      train_data <- readmission_data[
        fold_assignments != fold, ]
      
      test_data <- readmission_data[
        fold_assignments == fold, ]
      
      cv_model <- glm(
        readmission_formula,
        data = train_data,
        family = binomial(link = "logit")
      )
      
      if (!isTRUE(cv_model$converged)) {
        stop("A pooled cross-validation model failed to converge.")
      }
      
      tibble(
        PatientID = test_data$PatientID,
        Actual = test_data$Readmission30,
        Predicted_Probability = predict(
          cv_model,
          newdata = test_data,
          type = "response"
        )
      )
    }
  ) |>
    mutate(Repeat = repeat_number)
}

patient_predictions <- bind_rows(pooled_predictions) |>
  group_by(PatientID, Actual) |>
  summarise(
    Predicted_Probability = mean(Predicted_Probability),
    .groups = "drop"
  ) |>
  mutate(
    Predicted_Class = factor(
      if_else(Predicted_Probability >= 0.5, "Yes", "No"),
      levels = c("No", "Yes")
    )
  )

confusion_matrix <- patient_predictions |>
  count(Actual, Predicted_Class, name = "Frequency") |>
  complete(
    Actual = factor(c("No", "Yes"), levels = c("No", "Yes")),
    Predicted_Class = factor(c("No", "Yes"), levels = c("No", "Yes")),
    fill = list(Frequency = 0)
  )

write_csv(confusion_matrix, "results/q4_confusion_matrix.csv")

calibration_data <- patient_predictions |>
  mutate(
    Actual_Binary = as.integer(Actual == "Yes"),
    Probability_Group = ntile(Predicted_Probability, 10)
  ) |>
  group_by(Probability_Group) |>
  summarise(
    Mean_Predicted_Probability = mean(Predicted_Probability),
    Observed_Readmission_Rate = mean(Actual_Binary),
    Patients = n(),
    .groups = "drop"
  )

write_csv(calibration_data, "results/q4_calibration_summary.csv")

calibration_plot <- ggplot(
  calibration_data,
  aes(
    x = Mean_Predicted_Probability,
    y = Observed_Readmission_Rate
  )
) +
  geom_point(size = 3) +
  geom_line() +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +
  coord_equal() +
  labs(
    title = "Readmission Model Calibration",
    x = "Mean Predicted Probability",
    y = "Observed Readmission Rate"
  ) +
  theme_minimal()

ggsave(
  "figures/readmission_calibration.png",
  calibration_plot,
  width = 7,
  height = 6,
  dpi = 300
)

print("READMISSION SUMMARY")
print(readmission_summary)

print("ODDS RATIOS")
print(odds_ratio_table)

print("CROSS-VALIDATION PERFORMANCE")
print(cv_summary)

print("POOLED OUT-OF-FOLD CONFUSION MATRIX")
print(confusion_matrix)

print("READMISSION ANALYSIS COMPLETED")

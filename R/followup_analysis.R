library(tidyverse)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

patient_data_clean <- read_csv(
  "data/patient_data_clean.csv",
  show_col_types = FALSE
)

followup_data <- patient_data_clean |>
  drop_na(
    OutpatientFollowUps, Age, Gender, AdmissionType,
    Department, DiagnosisCategory, Comorbidity_Count,
    PreviousAdmissions, LOS
  ) |>
  mutate(
    Gender = factor(Gender),
    AdmissionType = factor(AdmissionType),
    Department = factor(Department),
    DiagnosisCategory = factor(DiagnosisCategory)
  ) |>
  droplevels()

if (nrow(followup_data) == 0) {
  stop("No complete observations available for analysis.")
}

if (any(followup_data$OutpatientFollowUps < 0) ||
    any(followup_data$OutpatientFollowUps !=
        floor(followup_data$OutpatientFollowUps))) {
  stop("Follow-up values must be non-negative integer counts.")
}

print(paste("Number of complete observations:", nrow(followup_data)))

followup_summary <- followup_data |>
  summarise(
    Patients = n(),
    Mean = mean(OutpatientFollowUps),
    Median = median(OutpatientFollowUps),
    Variance = var(OutpatientFollowUps),
    SD = sd(OutpatientFollowUps),
    Minimum = min(OutpatientFollowUps),
    Maximum = max(OutpatientFollowUps)
  )

model_formula <- OutpatientFollowUps ~
  Age + Gender + AdmissionType + Department +
  DiagnosisCategory + Comorbidity_Count +
  PreviousAdmissions + LOS

followup_poisson_model <- glm(
  model_formula,
  data = followup_data,
  family = poisson(link = "log")
)

followup_nb_model <- MASS::glm.nb(
  model_formula,
  data = followup_data
)

model_comparison <- tibble(
  Model = c("Poisson", "Negative binomial"),
  Observations = c(
    nobs(followup_poisson_model),
    nobs(followup_nb_model)
  ),
  AIC = c(
    AIC(followup_poisson_model),
    AIC(followup_nb_model)
  )
)

dispersion_results <- tibble(
  Model = c("Poisson", "Poisson", "Negative binomial"),
  Statistic = c(
    "Deviance dispersion",
    "Pearson dispersion",
    "Deviance dispersion"
  ),
  Value = c(
    deviance(followup_poisson_model) /
      df.residual(followup_poisson_model),
    sum(residuals(
      followup_poisson_model,
      type = "pearson"
    )^2) / df.residual(followup_poisson_model),
    deviance(followup_nb_model) /
      df.residual(followup_nb_model)
  )
)

extract_irr <- function(model, model_name) {
  
  coefficient_table <- coef(summary(model))
  
  tibble(
    Term = rownames(coefficient_table),
    Model = model_name,
    Estimate = coefficient_table[, "Estimate"],
    Standard_Error = coefficient_table[, "Std. Error"],
    P_Value = coefficient_table[, 4]
  ) |>
    mutate(
      IRR = exp(Estimate),
      Confidence_Lower = exp(Estimate - 1.96 * Standard_Error),
      Confidence_Upper = exp(Estimate + 1.96 * Standard_Error)
    )
}

irr_results <- bind_rows(
  extract_irr(followup_poisson_model, "Poisson"),
  extract_irr(followup_nb_model, "Negative binomial")
)

observed_predicted_data <- followup_data |>
  mutate(
    Poisson_Predicted = predict(
      followup_poisson_model,
      type = "response"
    )
  )

observed_predicted_plot <- ggplot(
  observed_predicted_data,
  aes(
    x = Poisson_Predicted,
    y = OutpatientFollowUps
  )
) +
  geom_point(alpha = 0.5) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +
  labs(
    title = "Observed vs Predicted Outpatient Follow-ups",
    x = "Predicted follow-up appointments",
    y = "Observed follow-up appointments"
  ) +
  theme_minimal()

ggsave(
  "figures/followup_observed_predicted.png",
  observed_predicted_plot,
  width = 8,
  height = 5,
  dpi = 300
)

set.seed(123)

number_of_folds <- 5
number_of_repeats <- 5

cv_results <- map_dfr(
  seq_len(number_of_repeats),
  function(repeat_id) {
    
    fold_id <- integer(nrow(followup_data))
    
    for (count_value in unique(followup_data$OutpatientFollowUps)) {
      
      indices <- which(
        followup_data$OutpatientFollowUps == count_value
      )
      
      fold_id[indices] <- sample(
        rep(seq_len(number_of_folds), length.out = length(indices))
      )
    }
    
    map_dfr(
      seq_len(number_of_folds),
      function(fold) {
        
        train_data <- followup_data[fold_id != fold, ]
        test_data <- followup_data[fold_id == fold, ]
        
        poisson_fit <- glm(
          model_formula,
          data = train_data,
          family = poisson(link = "log")
        )
        
        nb_fit <- MASS::glm.nb(
          model_formula,
          data = train_data
        )
        
        poisson_pred <- predict(
          poisson_fit,
          newdata = test_data,
          type = "response"
        )
        
        nb_pred <- predict(
          nb_fit,
          newdata = test_data,
          type = "response"
        )
        
        tibble(
          Repeat = repeat_id,
          Fold = fold,
          Model = c("Poisson", "Negative binomial"),
          RMSE = c(
            sqrt(mean(
              (test_data$OutpatientFollowUps - poisson_pred)^2
            )),
            sqrt(mean(
              (test_data$OutpatientFollowUps - nb_pred)^2
            ))
          ),
          MAE = c(
            mean(abs(
              test_data$OutpatientFollowUps - poisson_pred
            )),
            mean(abs(
              test_data$OutpatientFollowUps - nb_pred
            ))
          )
        )
      }
    )
  }
)

cv_summary <- cv_results |>
  group_by(Model) |>
  summarise(
    Mean_RMSE = mean(RMSE),
    SD_RMSE = sd(RMSE),
    Mean_MAE = mean(MAE),
    SD_MAE = sd(MAE),
    .groups = "drop"
  )

final_comparison <- model_comparison |>
  left_join(
    dispersion_results |>
      filter(Statistic == "Deviance dispersion") |>
      select(
        Model,
        Deviance_Dispersion = Value
      ),
    by = "Model"
  ) |>
  left_join(cv_summary, by = "Model")

print("FOLLOW-UP SUMMARY")
print(followup_summary)

print("MODEL COMPARISON")
print(model_comparison)

print("DISPERSION RESULTS")
print(dispersion_results)

print("INCIDENCE RATE RATIOS")
print(irr_results)

print("CROSS-VALIDATION RESULTS")
print(cv_summary)

print("FINAL MODEL COMPARISON")
print(final_comparison)

print("QUESTION 5 ANALYSIS COMPLETED")

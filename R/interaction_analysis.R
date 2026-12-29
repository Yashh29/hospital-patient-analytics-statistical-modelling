library(tidyverse)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

patient_data_clean <- read_csv(
  "data/patient_data_clean.csv",
  show_col_types = FALSE
)

interaction_data <- patient_data_clean |>
  drop_na(LOS, AdmissionType, Department) |>
  mutate(
    AdmissionType = factor(
      AdmissionType,
      levels = c("Day Case", "Elective", "Emergency")
    ),
    Department = factor(
      Department,
      levels = c(
        "Cardiology", "Medicine", "Oncology",
        "Orthopaedics", "Surgery"
      )
    )
  )

print(paste("Observations:", nrow(interaction_data)))

combination_counts <- interaction_data |>
  count(AdmissionType, Department) |>
  complete(
    AdmissionType,
    Department,
    fill = list(n = 0)
  ) |>
  arrange(Department, AdmissionType)

write_csv(combination_counts, "results/q6_all_combinations.csv")

interaction_means <- interaction_data |>
  group_by(AdmissionType, Department) |>
  summarise(
    Patients = n(),
    Mean_LOS = mean(LOS),
    Median_LOS = median(LOS),
    SD_LOS = sd(LOS),
    SE_LOS = SD_LOS / sqrt(Patients),
    .groups = "drop"
  )

write_csv(interaction_means, "results/q6_interaction_summary.csv")

additive_formula <- LOS ~ AdmissionType + Department
interaction_formula <- LOS ~ AdmissionType * Department

additive_model <- lm(
  additive_formula,
  data = interaction_data
)

interaction_model <- lm(
  interaction_formula,
  data = interaction_data
)

anova_comparison <- anova(
  additive_model,
  interaction_model
)

write_csv(
  as.data.frame(anova_comparison) |>
    rownames_to_column("Model"),
  "results/q6_anova_comparison.csv"
)

model_fit_comparison <- tibble(
  Model = c("Additive", "Interaction"),
  R_squared = c(
    summary(additive_model)$r.squared,
    summary(interaction_model)$r.squared
  ),
  Adjusted_R_squared = c(
    summary(additive_model)$adj.r.squared,
    summary(interaction_model)$adj.r.squared
  ),
  Residual_Standard_Error = c(
    summary(additive_model)$sigma,
    summary(interaction_model)$sigma
  ),
  AIC = c(
    AIC(additive_model),
    AIC(interaction_model)
  ),
  Observations = c(
    nobs(additive_model),
    nobs(interaction_model)
  )
)

write_csv(
  model_fit_comparison,
  "results/q6_model_fit_comparison.csv"
)

interaction_coefficients <- tibble(
  Term = names(coef(interaction_model)),
  Estimate = unname(coef(interaction_model))
)

write_csv(
  interaction_coefficients,
  "results/q6_interaction_coefficients.csv"
)

interaction_plot <- ggplot(
  interaction_means,
  aes(
    x = Department,
    y = Mean_LOS,
    colour = AdmissionType,
    group = AdmissionType
  )
) +
  geom_line(
    data = interaction_means |>
      filter(AdmissionType != "Day Case"),
    linewidth = 1
  ) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(
      ymin = Mean_LOS - SE_LOS,
      ymax = Mean_LOS + SE_LOS
    ),
    width = 0.15
  ) +
  labs(
    title = "Interaction Between Admission Type and Department",
    x = "Hospital Department",
    y = "Mean Length of Stay (days)",
    colour = "Admission Type"
  ) +
  theme_minimal()

ggsave(
  "figures/q6_interaction_plot.png",
  interaction_plot,
  width = 9,
  height = 6,
  dpi = 300
)

png(
  "figures/q6_interaction_diagnostics.png",
  width = 1200,
  height = 1000
)

par(mfrow = c(2, 2))
plot(interaction_model)
dev.off()

par(mfrow = c(1, 1))

interaction_residuals <- rstandard(interaction_model)

residual_order <- order(
  abs(interaction_residuals),
  decreasing = TRUE
)

top_residual_indices <- residual_order[
  seq_len(min(10, length(residual_order)))
]

largest_residuals <- interaction_data |>
  slice(top_residual_indices) |>
  mutate(
    Standardised_Residual =
      interaction_residuals[top_residual_indices]
  ) |>
  select(
    PatientID, Age, AdmissionType,
    Department, LOS, Standardised_Residual
  )

write_csv(
  largest_residuals,
  "results/q6_largest_residuals.csv"
)

interaction_cooks <- cooks.distance(interaction_model)

cooks_order <- order(
  interaction_cooks,
  decreasing = TRUE
)

top_cooks_indices <- cooks_order[
  seq_len(min(10, length(cooks_order)))
]

largest_cooks <- interaction_data |>
  slice(top_cooks_indices) |>
  mutate(
    Cooks_Distance = interaction_cooks[top_cooks_indices]
  ) |>
  select(
    PatientID, Age, AdmissionType,
    Department, LOS, Cooks_Distance
  )

write_csv(
  largest_cooks,
  "results/q6_largest_cooks_distance.csv"
)

diagnostic_summary <- tibble(
  Statistic = c(
    "Maximum absolute standardised residual",
    "Maximum Cook's distance",
    "Number of observations",
    "Number of observed combinations",
    "Number of empty combinations"
  ),
  Value = c(
    max(abs(interaction_residuals), na.rm = TRUE),
    max(interaction_cooks, na.rm = TRUE),
    nrow(interaction_data),
    sum(combination_counts$n > 0),
    sum(combination_counts$n == 0)
  )
)

write_csv(
  diagnostic_summary,
  "results/q6_diagnostic_summary.csv"
)

longest_stays <- interaction_data |>
  arrange(desc(LOS)) |>
  slice_head(n = 2)

print(
  longest_stays |>
    select(PatientID, AdmissionType, Department, LOS)
)

sensitivity_data <- interaction_data |>
  anti_join(
    longest_stays |> select(PatientID),
    by = "PatientID"
  )

sensitivity_additive <- lm(
  additive_formula,
  data = sensitivity_data
)

sensitivity_interaction <- lm(
  interaction_formula,
  data = sensitivity_data
)

sensitivity_anova <- anova(
  sensitivity_additive,
  sensitivity_interaction
)

sensitivity_comparison <- tibble(
  Model = c("Additive", "Interaction"),
  R_squared = c(
    summary(sensitivity_additive)$r.squared,
    summary(sensitivity_interaction)$r.squared
  ),
  Adjusted_R_squared = c(
    summary(sensitivity_additive)$adj.r.squared,
    summary(sensitivity_interaction)$adj.r.squared
  ),
  AIC = c(
    AIC(sensitivity_additive),
    AIC(sensitivity_interaction)
  ),
  Observations = c(
    nobs(sensitivity_additive),
    nobs(sensitivity_interaction)
  )
)

write_csv(
  sensitivity_comparison,
  "results/q6_sensitivity_model_comparison.csv"
)

write_csv(
  as.data.frame(sensitivity_anova) |>
    rownames_to_column("Model"),
  "results/q6_sensitivity_anova.csv"
)

print("ADMISSION TYPE AND DEPARTMENT COMBINATIONS")
print(combination_counts)

print("INTERACTION SUMMARY")
print(interaction_means)

print("MODEL FIT COMPARISON")
print(model_fit_comparison)

print("ANOVA COMPARISON")
print(anova_comparison)

print("INTERACTION COEFFICIENTS")
print(interaction_coefficients)

print("LARGEST STANDARDISED RESIDUALS")
print(largest_residuals)

print("LARGEST COOK'S DISTANCES")
print(largest_cooks)

print("DIAGNOSTIC SUMMARY")
print(diagnostic_summary)

print("SENSITIVITY MODEL COMPARISON")
print(sensitivity_comparison)

print("SENSITIVITY ANOVA")
print(sensitivity_anova)

print("QUESTION 6 ANALYSIS COMPLETED")

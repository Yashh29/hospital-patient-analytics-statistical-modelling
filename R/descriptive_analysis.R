library(tidyverse)

# Create output folders
dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# Load cleaned dataset
patient_data <- read_csv(
  "data/patient_data_clean.csv",
  show_col_types = FALSE
)

# Check required columns
required_columns <- c(
  "PatientID", "Age", "Gender", "County",
  "AdmissionType", "Department", "DiagnosisCategory",
  "Comorbidity_Count", "PreviousAdmissions", "LOS",
  "Readmission30", "OutpatientFollowUps"
)

missing_columns <- setdiff(required_columns, names(patient_data))

if (length(missing_columns) > 0) {
  stop(paste("Missing required columns:", paste(missing_columns, collapse = ", ")))
}

# Convert categorical variables to factors
categorical_variables <- c(
  "Gender", "County", "AdmissionType",
  "Department", "DiagnosisCategory", "Readmission30"
)

patient_data <- patient_data |>
  mutate(across(all_of(categorical_variables), factor))

# Numerical descriptive statistics
numeric_variables <- c(
  "Age", "LOS", "Comorbidity_Count",
  "PreviousAdmissions", "OutpatientFollowUps"
)

numeric_summary <- function(data, variable) {
  x <- data[[variable]]
  
  tibble(
    Variable = variable,
    Valid_N = sum(!is.na(x)),
    Missing_N = sum(is.na(x)),
    Mean = mean(x, na.rm = TRUE),
    Median = median(x, na.rm = TRUE),
    Standard_Deviation = sd(x, na.rm = TRUE),
    Minimum = min(x, na.rm = TRUE),
    First_Quartile = quantile(x, 0.25, na.rm = TRUE),
    Third_Quartile = quantile(x, 0.75, na.rm = TRUE),
    Maximum = max(x, na.rm = TRUE)
  )
}

descriptive_summary <- map_dfr(
  numeric_variables,
  ~ numeric_summary(patient_data, .x)
)

write_csv(descriptive_summary, "results/q1_numerical_summary.csv")

# Categorical frequency and percentage summaries
categorical_summary <- function(data, variable) {
  data |>
    filter(!is.na(.data[[variable]])) |>
    count(.data[[variable]], name = "Frequency") |>
    mutate(
      Percentage = Frequency / sum(Frequency) * 100,
      Variable = variable
    ) |>
    rename(Category = 1) |>
    select(Variable, Category, Frequency, Percentage)
}

categorical_summary_table <- map_dfr(
  categorical_variables,
  ~ categorical_summary(patient_data, .x)
)

write_csv(categorical_summary_table, "results/q1_categorical_summary.csv")

# Patient population summary
population_summary <- tibble(
  Measure = c(
    "Total patients",
    "Female patients",
    "Male patients",
    "Mean age",
    "Median age",
    "Mean previous admissions",
    "Mean comorbidity count",
    "Mean length of stay",
    "Median length of stay",
    "Patients with 30-day readmission",
    "Patients with LOS of 30 days or more"
  ),
  Value = c(
    nrow(patient_data),
    sum(patient_data$Gender == "Female", na.rm = TRUE),
    sum(patient_data$Gender == "Male", na.rm = TRUE),
    mean(patient_data$Age, na.rm = TRUE),
    median(patient_data$Age, na.rm = TRUE),
    mean(patient_data$PreviousAdmissions, na.rm = TRUE),
    mean(patient_data$Comorbidity_Count, na.rm = TRUE),
    mean(patient_data$LOS, na.rm = TRUE),
    median(patient_data$LOS, na.rm = TRUE),
    sum(patient_data$Readmission30 == "Yes", na.rm = TRUE),
    sum(patient_data$LOS >= 30, na.rm = TRUE)
  )
)

write_csv(population_summary, "results/q1_population_summary.csv")

# Create and save descriptive plots
age_plot <- ggplot(patient_data, aes(x = Age)) +
  geom_histogram(bins = 30, fill = "skyblue", colour = "white") +
  labs(
    title = "Age Distribution of Patients",
    x = "Age (years)",
    y = "Number of Patients"
  ) +
  theme_minimal()

department_plot <- patient_data |>
  filter(!is.na(Department)) |>
  count(Department) |>
  ggplot(aes(x = reorder(Department, n), y = n)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    title = "Number of Patients by Department",
    x = "Department",
    y = "Number of Patients"
  ) +
  theme_minimal()

admission_plot <- patient_data |>
  filter(!is.na(AdmissionType)) |>
  count(AdmissionType) |>
  ggplot(aes(x = AdmissionType, y = n)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Patients by Admission Type",
    x = "Admission Type",
    y = "Number of Patients"
  ) +
  theme_minimal()

los_plot <- ggplot(patient_data, aes(x = LOS)) +
  geom_histogram(bins = 30, fill = "steelblue", colour = "white") +
  labs(
    title = "Distribution of Length of Stay",
    x = "Length of Stay (days)",
    y = "Number of Patients"
  ) +
  theme_minimal()

ggsave("figures/age_distribution.png", age_plot, width = 8, height = 5, dpi = 300)
ggsave("figures/patients_by_department.png", department_plot, width = 8, height = 5, dpi = 300)
ggsave("figures/patients_by_admission_type.png", admission_plot, width = 8, height = 5, dpi = 300)
ggsave("figures/length_of_stay_distribution.png", los_plot, width = 8, height = 5, dpi = 300)

# Display final results
print("NUMERICAL DESCRIPTIVE SUMMARY")
print(descriptive_summary)

print("CATEGORICAL DESCRIPTIVE SUMMARY")
print(categorical_summary_table)

print("PATIENT POPULATION SUMMARY")
print(population_summary)



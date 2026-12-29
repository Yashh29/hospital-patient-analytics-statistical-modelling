library(tidyverse)

# Create output folders
dir.create("data", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# Load original dataset
patient_data <- read_csv(
  "data/stcolms_patient_data.csv",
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

patient_data <- patient_data |>
  select(all_of(required_columns))

# Check patient identifiers and duplicates
duplicate_rows <- sum(duplicated(patient_data))
duplicate_ids <- sum(duplicated(patient_data$PatientID))

if (any(is.na(patient_data$PatientID)) ||
    duplicate_ids > 0 || duplicate_rows > 0) {
  stop("Missing or duplicate patient identifiers or records detected.")
}

# Identify invalid numerical observations
invalid_numeric_values <- patient_data |>
  mutate(
    Invalid_Reason = pmap_chr(
      list(Age, LOS, Comorbidity_Count,
           PreviousAdmissions, OutpatientFollowUps),
      function(age, los, comorbidity, previous, followups) {
        reasons <- c(
          if (!is.na(age) && (age < 0 || age > 120)) "Age outside 0-120",
          if (!is.na(los) && los < 0) "Negative LOS",
          if (!is.na(comorbidity) && comorbidity < 0) "Negative comorbidity count",
          if (!is.na(previous) && previous < 0) "Negative previous admissions",
          if (!is.na(followups) && followups < 0) "Negative outpatient follow-ups"
        )
        paste(reasons, collapse = "; ")
      }
    )
  ) |>
  filter(Invalid_Reason != "") |>
  select(
    PatientID, Age, LOS, Comorbidity_Count,
    PreviousAdmissions, OutpatientFollowUps, Invalid_Reason
  )

write_csv(invalid_numeric_values, "results/data_cleaning_invalid_numeric_values.csv")

# Standardise categorical variables
standardise_category <- function(x, mapping) {
  unname(mapping[str_to_lower(str_trim(as.character(x)))])
}

patient_data_clean <- patient_data |>
  mutate(
    Gender = standardise_category(
      Gender,
      c("female" = "Female", "f" = "Female",
        "male" = "Male", "m" = "Male")
    ),
    County = standardise_category(
      County,
      c("limerick" = "Limerick", "limrick" = "Limerick",
        "clare" = "Clare",
        "tipperary" = "Tipperary", "tipperay" = "Tipperary",
        "tipp" = "Tipperary", "cork" = "Cork", "other" = "Other")
    ),
    AdmissionType = standardise_category(
      AdmissionType,
      c("emergency" = "Emergency", "elective" = "Elective",
        "day case" = "Day Case")
    ),
    Department = standardise_category(
      Department,
      c("medicine" = "Medicine", "surgery" = "Surgery",
        "orthopaedics" = "Orthopaedics",
        "cardiology" = "Cardiology", "oncology" = "Oncology")
    ),
    DiagnosisCategory = standardise_category(
      DiagnosisCategory,
      c("respiratory" = "Respiratory",
        "cardiovascular" = "Cardiovascular",
        "musculoskeletal" = "Musculoskeletal",
        "cancer" = "Cancer", "other" = "Other")
    ),
    Readmission30 = standardise_category(
      Readmission30,
      c("0" = "No", "no" = "No", "1" = "Yes", "yes" = "Yes")
    )
  )

# Check unexpected categorical values
categorical_variables <- c(
  "Gender", "County", "AdmissionType",
  "Department", "DiagnosisCategory", "Readmission30"
)

unexpected_categories <- map_dfr(categorical_variables, function(variable) {
  tibble(
    Variable = variable,
    Unexpected_Values = sum(
      !is.na(patient_data[[variable]]) &
        is.na(patient_data_clean[[variable]])
    )
  )
})

write_csv(unexpected_categories, "results/data_cleaning_category_checks.csv")

if (any(unexpected_categories$Unexpected_Values > 0)) {
  print(unexpected_categories)
  stop("Unexpected categorical values detected.")
}

# Clean invalid numerical values
patient_data_clean <- patient_data_clean |>
  mutate(
    Age = if_else(Age < 0 | Age > 120, NA_real_, as.numeric(Age)),
    across(
      c(LOS, Comorbidity_Count, PreviousAdmissions, OutpatientFollowUps),
      ~ if_else(.x < 0, NA_real_, as.numeric(.x))
    )
  )

# Convert categorical variables to factors
patient_data_clean <- patient_data_clean |>
  mutate(
    Gender = factor(Gender, levels = c("Female", "Male")),
    County = factor(
      County,
      levels = c("Limerick", "Clare", "Tipperary", "Cork", "Other")
    ),
    AdmissionType = factor(
      AdmissionType,
      levels = c("Emergency", "Elective", "Day Case")
    ),
    Department = factor(
      Department,
      levels = c("Medicine", "Surgery", "Orthopaedics", "Cardiology", "Oncology")
    ),
    DiagnosisCategory = factor(
      DiagnosisCategory,
      levels = c("Respiratory", "Cardiovascular", "Musculoskeletal", "Cancer", "Other")
    ),
    Readmission30 = factor(Readmission30, levels = c("No", "Yes"))
  )

# Validate cleaned dataset
stopifnot(
  nrow(patient_data_clean) == nrow(patient_data),
  !anyDuplicated(patient_data_clean$PatientID),
  all(is.na(patient_data_clean$Age) | between(patient_data_clean$Age, 0, 120)),
  all(is.na(patient_data_clean$LOS) | patient_data_clean$LOS >= 0),
  all(is.na(patient_data_clean$Comorbidity_Count) | patient_data_clean$Comorbidity_Count >= 0),
  all(is.na(patient_data_clean$PreviousAdmissions) | patient_data_clean$PreviousAdmissions >= 0),
  all(is.na(patient_data_clean$OutpatientFollowUps) | patient_data_clean$OutpatientFollowUps >= 0)
)

# Save cleaned dataset
write_csv(patient_data_clean, "data/patient_data_clean.csv")

# Create cleaning summary
cleaning_summary <- tibble(
  Check = c(
    "Original number of rows",
    "Cleaned number of rows",
    "Original duplicate complete rows",
    "Original duplicate patient IDs",
    "Invalid numerical observations identified",
    "Missing ages after cleaning",
    "Missing LOS after cleaning",
    "Missing comorbidity counts after cleaning",
    "Missing previous admissions after cleaning",
    "Missing outpatient follow-ups after cleaning",
    "Missing County values after cleaning"
  ),
  Value = c(
    nrow(patient_data),
    nrow(patient_data_clean),
    duplicate_rows,
    duplicate_ids,
    nrow(invalid_numeric_values),
    sum(is.na(patient_data_clean$Age)),
    sum(is.na(patient_data_clean$LOS)),
    sum(is.na(patient_data_clean$Comorbidity_Count)),
    sum(is.na(patient_data_clean$PreviousAdmissions)),
    sum(is.na(patient_data_clean$OutpatientFollowUps)),
    sum(is.na(patient_data_clean$County))
  )
)

write_csv(cleaning_summary, "results/data_cleaning_summary.csv")

# Display final results
print("DATA CLEANING SUMMARY")
print(cleaning_summary)

print("INVALID NUMERICAL OBSERVATIONS")
print(invalid_numeric_values)

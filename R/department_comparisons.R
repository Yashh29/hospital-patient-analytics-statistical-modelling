library(tidyverse)

# Create output folders
dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# Load cleaned dataset
patient_data_clean <- read_csv(
  "data/patient_data_clean.csv",
  show_col_types = FALSE
)

# Prepare department comparison data
department_data <- patient_data_clean |>
  drop_na(LOS, Department) |>
  mutate(Department = droplevels(factor(Department)))

if (nrow(department_data) == 0 ||
    nlevels(department_data$Department) < 2) {
  stop("Insufficient observations or departments for comparison.")
}

# Descriptive statistics by department
department_summary <- department_data |>
  group_by(Department) |>
  summarise(
    Observations = n(),
    Mean_LOS = mean(LOS),
    Median_LOS = median(LOS),
    Standard_Deviation = sd(LOS),
    First_Quartile = quantile(LOS, 0.25),
    Third_Quartile = quantile(LOS, 0.75),
    IQR = IQR(LOS),
    Minimum_LOS = min(LOS),
    Maximum_LOS = max(LOS),
    .groups = "drop"
  )

write_csv(department_summary, "results/q3_department_summary.csv")

# Department patient counts and percentages
department_counts <- department_data |>
  count(Department, name = "Patient_Count") |>
  mutate(Percentage = Patient_Count / sum(Patient_Count) * 100)

write_csv(department_counts, "results/q3_department_counts.csv")

# Visualise length of stay by department
department_plot <- ggplot(
  department_data,
  aes(x = Department, y = LOS)
) +
  geom_boxplot(
    fill = "steelblue",
    alpha = 0.75,
    outlier.alpha = 0.5
  ) +
  labs(
    title = "Length of Stay Across Hospital Departments",
    x = "Department",
    y = "Length of Stay (days)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(
  "figures/los_by_department.png",
  department_plot,
  width = 9,
  height = 6,
  dpi = 300
)

# Welch one-way ANOVA
welch_test <- oneway.test(
  LOS ~ Department,
  data = department_data,
  var.equal = FALSE
)

welch_results <- tibble(
  Test = "Welch one-way ANOVA",
  Statistic = unname(welch_test$statistic),
  Numerator_DF = unname(welch_test$parameter[1]),
  Denominator_DF = unname(welch_test$parameter[2]),
  P_Value = welch_test$p.value
)

write_csv(welch_results, "results/q3_welch_anova.csv")

# Kruskal-Wallis test
kruskal_test <- kruskal.test(
  LOS ~ Department,
  data = department_data
)

kruskal_results <- tibble(
  Test = "Kruskal-Wallis",
  Statistic = unname(kruskal_test$statistic),
  Degrees_of_Freedom = unname(kruskal_test$parameter),
  P_Value = kruskal_test$p.value
)

write_csv(kruskal_results, "results/q3_kruskal_wallis.csv")

# Pairwise Wilcoxon tests with BH adjustment
pairwise_results <- pairwise.wilcox.test(
  department_data$LOS,
  department_data$Department,
  p.adjust.method = "BH",
  exact = FALSE
)

pairwise_table <- as.data.frame(
  as.table(pairwise_results$p.value)
) |>
  filter(!is.na(Freq)) |>
  rename(
    Department_1 = Var1,
    Department_2 = Var2,
    Adjusted_P_Value = Freq
  ) |>
  mutate(Adjustment = "Benjamini-Hochberg")

write_csv(pairwise_table, "results/q3_pairwise_comparisons.csv")

# Calculate epsilon-squared effect size
epsilon_squared <- (
  as.numeric(kruskal_test$statistic) -
    nlevels(department_data$Department) + 1
) / (
  nrow(department_data) - nlevels(department_data$Department)
)

effect_size_results <- tibble(
  Test = "Kruskal-Wallis",
  Effect_Size = epsilon_squared,
  Effect_Size_Name = "Epsilon-squared"
)

write_csv(effect_size_results, "results/q3_effect_size.csv")

# Display final results
print("DEPARTMENT DESCRIPTIVE SUMMARY")
print(department_summary)

print("DEPARTMENT PATIENT COUNTS")
print(department_counts)

print("WELCH ANOVA RESULTS")
print(welch_results)

print("KRUSKAL-WALLIS RESULTS")
print(kruskal_results)

print("PAIRWISE WILCOXON COMPARISONS")
print(pairwise_table)

print("EFFECT SIZE")
print(effect_size_results)

print("DEPARTMENT COMPARISON ANALYSIS COMPLETED")

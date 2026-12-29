# Hospital Patient Analytics: Statistical Modelling

## About the Project

This project looks at patient data from St. Colm’s University Hospital to understand patterns in hospital admissions and patient outcomes.

Using a dataset of 1,500 patient records, I explored what factors are associated with hospital length of stay, differences between departments, 30-day readmissions and outpatient follow-up appointments.

The project was completed as part of my MSc in Data Science and Statistical Learning.

## Project Objectives

- Explore patient demographics and hospital admission patterns.
- Identify factors associated with longer hospital stays.
- Compare length of stay across hospital departments.
- Analyse factors associated with 30-day patient readmissions.
- Study patterns in outpatient follow-up appointments.
- Examine whether the relationship between admission type and length of stay differs across departments.

## Tools & Technologies

- **R** – Data analysis and statistical modelling
- **Tidyverse** – Data cleaning and manipulation
- **ggplot2** – Data visualisation
- **Statistical modelling** – Linear regression, logistic regression, Poisson regression and interaction models
- **Model evaluation** – Cross-validation, AIC, ROC-AUC and diagnostic checks

## Key Areas of Analysis

1. **Patient Overview:** Explored patient demographics, admission types, diagnoses and hospital stays.
2. **Length of Stay:** Compared different regression approaches to understand factors associated with hospital stay duration.
3. **Department Comparison:** Investigated differences in length of stay across five hospital departments.
4. **Readmission Analysis:** Used logistic regression to examine factors associated with 30-day readmission.
5. **Outpatient Follow-ups:** Applied count regression models to study follow-up appointment patterns.
6. **Admission Type & Department:** Examined the interaction between admission type and department in relation to length of stay.

## Repository Structure

```text
Hospital-Patient-Analytics/
│
├── data/
├── R/
├── analysis/
├── figures/
├── report/
└── README.md
```

## Key Findings

- Length of stay varied considerably across patients and hospital departments.
- Oncology and Medicine had the highest average length of stay.
- Around 13.9% of patients were readmitted within 30 days.
- Age, comorbidities and previous admissions were associated with readmission.
- Outpatient follow-up patterns varied with patient and admission characteristics.
- The relationship between admission type and length of stay differed across departments.

## What I Learned

This project gave me practical experience in cleaning real-world-style healthcare data, selecting appropriate statistical models, checking model assumptions and interpreting results. It also helped me understand the importance of model validation and communicating statistical findings in a clear way.

## Note

The dataset was provided for academic analysis. The findings represent statistical associations and should not be interpreted as evidence of cause and effect. The models are intended for academic purposes, not clinical decision-making.

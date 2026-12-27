library(dplyr)

# Load exposure and covariate data 
upf_cov_data <- readRDS("xxxxx/rawdata.rds") %>% data.frame()

# Exclude participants without at least one completed 24-hour dietary questionnaire
upf_cov_data <- upf_cov_data %>%
  filter(!is.na(f.Number_of_diet_questionnaires_completed.0.0),
         f.Number_of_diet_questionnaires_completed.0.0 >= 1)

# Exclude participants lost to follow-up
upf_cov_data <- upf_cov_data %>%
  filter(!(`f.Reason_lost_to_follow-up.0.0` %in% 2:5))

# Exclude participants with implausible energy intake
energy_vars <- c("f.Energy_.0.0", "f.Energy_.1.0", "f.Energy_.2.0", "f.Energy_.3.0", "f.Energy_.4.0")
upf_cov_data <- upf_cov_data %>%
  mutate(
    Total_energy_intake = rowSums(across(all_of(energy_vars)), na.rm = TRUE) / f.Number_of_diet_questionnaires_completed.0.0,
    Total_energy_intake_kcal = Total_energy_intake / 4.184
  )
upf_cov_data <- upf_cov_data %>%
  filter(
    !is.na(Total_energy_intake),
    (Sex == 0 & Total_energy_intake_kcal >= 500 & Total_energy_intake_kcal <= 3500) |
      (Sex == 1 & Total_energy_intake_kcal >= 800 & Total_energy_intake_kcal <= 4200)
  )


# Exclude participants with missing age, ethnicity or education
upf_cov_data <- upf_cov_data %>%
  filter(!is.na(Age_baseline), !is.na(Ethnic_background), !is.na(Education))


# Missing covariate imputation 
upf_cov_data <- upf_cov_data %>%
  mutate(
    BMI_cont_imp = ifelse(is.na(BMI_cont), median(BMI_cont, na.rm = TRUE), BMI_cont),
    Townsend_deprivation_index_imp = ifelse(is.na(Townsend_deprivation_index), median(Townsend_deprivation_index, na.rm = TRUE), Townsend_deprivation_index),
    Fasting_time_imp = ifelse(is.na(Fasting_time), median(Fasting_time, na.rm = TRUE), Fasting_time),
    
    Smoking_status_imp = ifelse(is.na(Smoking_status), 0, as.numeric(as.character(Smoking_status))),
    Alcohol_frequency_imp = ifelse(is.na(Alcohol_frequency), 5, as.numeric(as.character(Alcohol_frequency))),
    
    across(all_of(c("fruit1", "fruit2", "vegetable1", "vegetable2", "fish1", "fish2",
                    "processed_meat", "beef", "lamb_mutton", "pork")), ~ ifelse(is.na(.x), 0, .x), .names = "{.col}_imp"),
    Physical_activity_cat_imp = factor(ifelse(is.na(Physical_activity_cat), "Missing", as.character(Physical_activity_cat)))
  )


# Diet quality score 
upf_cov_data <- upf_cov_data %>%
  mutate(
    fruit_imp = fruit1_imp + fruit2_imp,
    vegetable_imp = vegetable1_imp + vegetable2_imp,
    fish_imp = fish1_imp + fish2_imp,
    other_readmeat_imp = beef_imp + lamb_mutton_imp + pork_imp
  )

upf_cov_data <- upf_cov_data %>%
  mutate(
    Fruit_Score_imp = as.integer(fruit_imp >= median(fruit_imp, na.rm = TRUE)),
    Vegetable_Score_imp = as.integer(vegetable_imp >= median(vegetable_imp, na.rm = TRUE)),
    Fish_Score_imp = as.integer(fish_imp >= median(fish_imp, na.rm = TRUE)),
    Processed_Meat_Score_imp = as.integer(processed_meat_imp <= median(processed_meat_imp, na.rm = TRUE)),
    Unprocessed_Meat_Score_imp = as.integer(other_readmeat_imp <= median(other_readmeat_imp, na.rm = TRUE)),
    Diet_Score_imp = rowSums(across(c(Fruit_Score_imp, Vegetable_Score_imp, Fish_Score_imp,
                                      Processed_Meat_Score_imp, Unprocessed_Meat_Score_imp)))
  )
saveRDS(upf_cov_data, file = "upf_cov_data.rds")
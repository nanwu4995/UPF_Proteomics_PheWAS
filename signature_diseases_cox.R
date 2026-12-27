library(data.table)
library(dplyr)
library(survival)

# Covariates
covariates <- c("Age_baseline", "Sex", "Ethnic_background",
                "Townsend_deprivation_index_imp", "Education", "Smoking_status_imp",
                "Alcohol_frequency_imp", "Physical_activity_cat_imp", "BMI_cont_imp",
                "Diet_Score_imp", "Total_energy_intake_kcal", "Fasting_time_imp")
factor_vars <- c("Sex", "Ethnic_background", "Education", "Smoking_status_imp",
                 "Alcohol_frequency_imp", "Diet_Score_imp", "Physical_activity_cat_imp")
numeric_vars <- c("Age_baseline", "Townsend_deprivation_index_imp", "Total_energy_intake_kcal",
                  "BMI_cont_imp", "Fasting_time_imp")

# UPF-associated diseases 
focus_outcomes93 <- c(
  "Other_disorders_of_prostate", "Appendicitis", "Alcohol_abuse", "Radiation-related_disorders_of_the_skin_and_subcutaneous_tissue", "Skin_cancer",
  "Disorders_of_lipoprotein_metabolism_and_other_lipidaemias", "Other_inflammatory_arthritis", "Other_cardiac_arrhythmias", "Disorders_of_the_lens", "Dermatitis",
  "Embolism_and_thrombosis", "Disorders_of_synovium_and_tendons", "Skin_and_subcutaneous_infections", "Primary_hypertension", "Asthma",
  "Gastritis_and_duodenitis", "Hypotension", "Sepsis", "Diseases_of_the_external_ear", "Dorsalgia",
  "Other_disorders_of_fluid,_electrolyte_and_acid-base_balance", "Other_diseases_of_the_respiratory_system", "Diaphragmatic_hernia", "Sleep_disorder", "Other_diseases_of_oesophagus",
  "Complications_and_ill-defined_descriptions_of_heart_disease", "Bacterial_infectious_agents", "Obesity", "Diseases_in_nerves,_nerve_roots_and_nerve_plexa", "Disorders_of_urinary_system,_possibly_infection",
  "Pneumonia", "Gastro-oesophageal_reflux_disease", "Chronic_ischaemic_heart_disease", "Noninfective_gastroenteritis_and_colitis", "Shoulder_lesion",
  "Other_acute_Lower_respiratory_infections", "Tobacco_abuse", "Cholelithiasis", "Systemic_connective_tissue_disorders", "Disorders_of_choroid_and_retina",
  "Heart_failure", "Infectious_gastroenteritis_and_colitis", "Ileus", "Neutropenia", "Anxiety",
  "Other_disorders_of_kidney_and_ureter", "Angina_pectoris", "Disease_of_stomach_and_duodenum", "Osteoporosis", "Spondylosis",
  "Other_functional_intestinal_disorders", "Other_intervertebral_disc_disorders", "Spondylopathy", "Deforming_dorsopathies", "Acute_myocardial_infarction",
  "Disease_of_gallbladder_and_biliary_tract", "Other_anaemias", "Malnutrition", "Depression", "Other_dementia",
  "Other_ischemic_heart_disease", "Oesophagitis", "Peripheral_vascular_disease", "Other_inflammatory_spondylopathies", "Delirium_due_to_known_physiological_condition",
  "Acute_renal_failure", "Diabetes", "Volume_depletion", "Nail_disorders", "Lump_in_breast",
  "Chronic_kidney_disease", "Autoimmune_arthritis", "Acute_pancreatitis_with_infected_necrosis", "Polyneuropathies", "Other_pulmonary_heart_diseases",
  "Cardiac_arrest", "Cholecystitis", "Disorder_of_continuity_of_bone", "Oth_disrd_of_nervous_system_in_diseases_classified_elsewhere", "Atherosclerosis",
  "Pressure_ulcer", "Lung_and_bronchus_cancer", "iron_deficiency_anaemia", "Chronic_obstructive_pulmonary_disease", "Ulcer_of_lower_limb",
  "Unspecified_kidney_failure", "Emphysema", "Unspecified_abdominal_hernia", "Vascular_dementia", "Soft_tissue_cancr",
  "Osteomyelitis", "vitamin_b12_deficiency_anaemia", "Other_disorders_of_pancreatic_internal_secretion"
)
# Sex-specific diseases
sex_specific_diseases <- c("Other_disorders_of_prostate")

# Multivariable Cox regression: quintile analysis 
func_quan5 <- function(exposure, out, data, dataset_id, covariate_xin) {
  data_sub <- select(data, Time, outcome = all_of(out), pheno = all_of(exposure), all_of(covariate_xin))
  quantile_breaks <- quantile(data_sub$pheno, probs = seq(0, 1, 0.2), na.rm = TRUE)
  data_sub$pheno_cat <- cut(data_sub$pheno, breaks = quantile_breaks, include.lowest = TRUE, labels = paste0("Q", 1:5))
  data_sub <- data_sub %>% group_by(pheno_cat) %>% mutate(pheno_median = median(pheno, na.rm = TRUE)) %>% ungroup()
  counts <- data_sub %>% filter(!is.na(pheno_cat)) %>% group_by(pheno_cat) %>%
    summarise(total = n(), case = sum(outcome), .groups = "drop")
  formula <- reformulate(c("pheno_cat", covariate_xin), response = "Surv(Time, outcome)")
  fit <- summary(coxph(formula, data = data_sub))
  coef <- fit$coefficients[paste0("pheno_catQ", 2:5), , drop = FALSE]
  confint <- fit$conf.int[paste0("pheno_catQ", 2:5), , drop = FALSE]
  formula_linear <- reformulate(c("pheno_median", covariate_xin), response = "Surv(Time, outcome)")
  linear_p <- tryCatch(summary(coxph(formula_linear, data = data_sub))$coefficients["pheno_median", "Pr(>|z|)"],
                       error = function(e) NA_real_)
  data.frame(
    exposure = exposure,
    outcome = dataset_id,
    class = paste0("Q", 1:5),
    total = counts$total,
    case = counts$case,
    HR = c(1, coef[, "exp(coef)"]),
    LCI = c(1, confint[, "lower .95"]),
    UCI = c(1, confint[, "upper .95"]),
    P = c(1, coef[, "Pr(>|z|)"]),
    Linear_Trend_P = linear_p
  )
}
# Multivariable Cox regression: continuous analysis 
func_linear <- function(exposure, out, data, dataset_id, covariate_xin) {
  data_sub <- select(data, Time, outcome = all_of(out), pheno = all_of(exposure), all_of(covariate_xin))
  formula <- reformulate(c("pheno", covariate_xin), response = "Surv(Time, outcome)")
  fit <- summary(coxph(formula, data = data_sub))
  beta <- fit$coefficients["pheno", "coef"]
  se <- fit$coefficients["pheno", "se(coef)"]
  p <- fit$coefficients["pheno", "Pr(>|z|)"]
  p10_p90_diff <- unname(diff(quantile(data_sub$pheno, probs = c(0.10, 0.90), na.rm = TRUE)))
  data.frame(
    exposure = exposure,
    outcome = dataset_id,
    class = "Per P10-P90 increment",
    total = nrow(data_sub),
    case = sum(data_sub$outcome, na.rm = TRUE),
    HR = exp(beta * p10_p90_diff),
    LCI = exp((beta - 1.96 * se) * p10_p90_diff),
    UCI = exp((beta + 1.96 * se) * p10_p90_diff),
    P = p,
    Linear_Trend_P = NA_real_
  )
}


# Load the proteomic signature and covariates
prot_focus <- fread("xxxx/EN_key_protein_data.csv", select = c("f.eid", "protein_feature")) %>% data.frame()
upf_cov_data <- readRDS("xxxxx/upf_cov_data.rds") %>% data.frame()


# Proteomic signature-disease association analysis
final_output_all <- NULL
for (disease_name_xin in focus_outcomes93) {
  covariate_xin <- if (disease_name_xin %in% sex_specific_diseases) setdiff(covariates, "Sex") else covariates
  disease_data <- readRDS(file.path("xxxx/newer_phecode_tables/", disease_name_xin, "disease_data.rds")) %>% data.frame()
  UKBdata <- merge(disease_data[, c("f.eid", "Time", "Status_outcome")],
                   upf_cov_data[, c("f.eid", covariate_xin)], by = "f.eid")
  UKBdata <- merge(UKBdata, prot_focus, by = "f.eid")
  UKBdata <- UKBdata %>%
    mutate(
      across(any_of(factor_vars), as.factor),
      across(
        all_of(c(numeric_vars, "protein_feature", "Time", "Status_outcome")),
        ~ if (is.factor(.x)) {
          as.numeric(as.character(.x))
        } else {
          as.numeric(.x)
        }
      )
    )
  quan_result <- func_quan5("protein_feature", "Status_outcome", UKBdata, disease_name_xin, covariate_xin)
  linear_result <- func_linear("protein_feature", "Status_outcome", UKBdata, disease_name_xin, covariate_xin)
  final_output_all <- rbind(final_output_all, quan_result, linear_result)
}
write.csv(final_output_all, "protsignature_93diseases_cox_results.csv", row.names = FALSE)
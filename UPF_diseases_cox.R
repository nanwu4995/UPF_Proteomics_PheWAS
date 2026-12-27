library(dplyr)
library(survival)

# Covariates 
covariates <- c("Age_baseline", "Sex", "Ethnic_background",
                "Townsend_deprivation_index_imp", "Education", "Smoking_status_imp",
                "Alcohol_frequency_imp", "Physical_activity_cat_imp", "BMI_cont_imp",
                "Diet_Score_imp", "Total_energy_intake_kcal")
factor_vars <- c("Sex", "Ethnic_background", "Education", "Smoking_status_imp",
                 "Alcohol_frequency_imp", "Diet_Score_imp", "Physical_activity_cat_imp")
numeric_vars <- c("Age_baseline", "Townsend_deprivation_index_imp", "Total_energy_intake_kcal", "BMI_cont_imp")

# Sex-specific diseases
focus_diseases0 <- c(
  "Dysplasia_of_cervix_uteri", "Endometriosis", "Female_genital_prolapse",
  "Inflammatory_diseases_of_the_female_pelvic_organs", "Irregular_menstruation", "Menopausal_and_perimenopausal_disorders",
  "Non-inflammatory_disorders_of_cervix_uteri", "Noninflammatory_disorders_of_ovary,_fallopian_tube_and_broad_ligament", "Non-inflammatory_disorders_of_vulva_and_perineum",
  "Non-inflammatory_vaginal_diseases", "Other_abnormal_uterine_and_vaginal_bleeding", "Other_non-inflammatory_diseases_of_the_uterus,_except_cervix",
  "Polyp_of_female_genital_tract", "Unsp_cond_assoc_w_female_genital_organs_and_menstrual_cycle", "Ovary_cancer",
  "Endometrial_cancer", "Other_female_genital_organs_cancer"
)
focus_diseases1 <- c(
  "Hydrocele_and_spermatocele", "Hyperplasia_of_prostate", "Inflammatory_disease_of_prostate",
  "Other_disorders_of_male_genital_organs", "Other_disorders_of_penis", "Other_disorders_of_prostate",
  "Redundant_prepuce,_phimosis_and_paraphimosis", "Testicular_dysfunction", "Orchitis_and_epididymitis",
  "Prostate_cancer"
)
sex_specific_diseases <- c(focus_diseases0, focus_diseases1)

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


# Phenome-wide association analysis 
disease_dir <- "xxxx/newer_phecode_tables"
folders <- list.dirs(disease_dir, full.names = FALSE, recursive = FALSE)
upf_cov_data <- readRDS("xxxxx/upf_cov_data.rds") %>% data.frame()

final_output_all <- NULL
for (disease_name_xin in folders) {
  covariate_xin <- if (disease_name_xin %in% sex_specific_diseases) setdiff(covariates, "Sex") else covariates
  disease_data <- readRDS(file.path(disease_dir, disease_name_xin, "disease_data.rds")) %>% data.frame()
  UKBdata <- merge(disease_data[, c("f.eid", "Time", "Status_outcome")],
                   upf_cov_data[, c("f.eid", "Servings_UPF", covariate_xin)], by = "f.eid")
  UKBdata <- UKBdata %>%
    mutate(
      across(any_of(factor_vars), as.factor),
      across(
        all_of(c(numeric_vars, "Servings_UPF", "Time", "Status_outcome")),
        ~ if (is.factor(.x)) {
          as.numeric(as.character(.x))
        } else {
          as.numeric(.x)
        }
      )
    )
  
  quan_result <- func_quan5("Servings_UPF", "Status_outcome", UKBdata, disease_name_xin, covariate_xin)
  linear_result_xin <- func_linear("Servings_UPF", "Status_outcome", UKBdata, disease_name_xin, covariate_xin)
  final_output_all <- rbind(final_output_all, quan_result, linear_result_xin)
}
write.csv(final_output_all, "UPF_diseases_cox_results.csv", row.names = FALSE)
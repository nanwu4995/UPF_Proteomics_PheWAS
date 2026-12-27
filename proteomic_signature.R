library(dplyr)
library(glmnet)

# Covariates
covariates1 <- c("Age_baseline", "Sex", "Ethnic_background",
                 "Townsend_deprivation_index_imp", "Education", "Smoking_status_imp",
                 "Alcohol_frequency_imp", "Physical_activity_cat_imp", "BMI_cont_imp",
                 "Diet_Score_imp", "Total_energy_intake_kcal", "Fasting_time_imp")
factor_vars <- c("Sex", "Ethnic_background", "Physical_activity_cat_imp",
                 "Education", "Smoking_status_imp", "Alcohol_frequency_imp", "Diet_Score_imp")
numeric_vars <- c("Age_baseline", "Townsend_deprivation_index_imp", "Total_energy_intake_kcal",
                  "Fasting_time_imp", "BMI_cont_imp")

# Data preparation
normalized_prot <- readRDS("xxxxx/normalize_protein_data.rds") %>% data.frame()
upf_cov_data <- readRDS("xxxxx/upf_cov_data.rds") %>% data.frame()

protein_names <- setdiff(colnames(normalized_prot), "f.eid")
metadata <- upf_cov_data[, c("f.eid", "Servings_UPF", covariates1)]
metadata <- metadata %>% tibble::column_to_rownames("f.eid")

# Merge UPF intake, covariates and normalized protein data
all_data <- merge(metadata, normalized_prot, by.x = "row.names", by.y = "f.eid")
colnames(all_data)[1] <- "f.eid"
all_data <- all_data %>% mutate(
  across(all_of(factor_vars), as.factor),
  across(all_of(c(numeric_vars, "Servings_UPF", protein_names)), as.numeric)
)

# #####Dummy variable encoding 
# Education (3 categories)
all_data <- cbind(all_data, model.matrix(~ Education + 0, data = all_data))
colnames(all_data)[(ncol(all_data)-2):ncol(all_data)] <- c("Education1", "Education2", "Education3")

# Smoking status (3 categories)
all_data <- cbind(all_data, model.matrix(~ Smoking_status_imp + 0, data = all_data))
colnames(all_data)[(ncol(all_data)-2):ncol(all_data)] <- c("Smoking0", "Smoking1", "Smoking2")

# Alcohol frequency (5 categories)
all_data <- cbind(all_data, model.matrix(~ Alcohol_frequency_imp + 0, data = all_data))
colnames(all_data)[(ncol(all_data)-4):ncol(all_data)] <- c("Alcohol1", "Alcohol2", "Alcohol3", "Alcohol4", "Alcohol5")

# Diet score (6 categories)
all_data <- cbind(all_data, model.matrix(~ Diet_Score_imp + 0, data = all_data))
colnames(all_data)[(ncol(all_data)-5):ncol(all_data)] <- c("Diet_Score0", "Diet_Score1", "Diet_Score2", "Diet_Score3", "Diet_Score4", "Diet_Score5")

# Physical activity (4 categories)
all_data <- cbind(all_data, model.matrix(~ Physical_activity_cat_imp + 0, data = all_data))
colnames(all_data)[(ncol(all_data)-3):ncol(all_data)] <- c("Physical_activity_cat1", "Physical_activity_cat2", "Physical_activity_cat3", "Physical_activity_catmiss")

all_data_clean <- subset(all_data, select = -c(Education, Smoking_status_imp, Alcohol_frequency_imp, Diet_Score_imp, Physical_activity_cat_imp))


# Elastic net regression with 10-fold cross-validation
set.seed(69437)
unique_ids <- unique(all_data_clean$f.eid)
train_ids <- sample(unique_ids, size = round(0.7 * length(unique_ids)), replace = FALSE)
test_ids <- setdiff(unique_ids, train_ids)

train_data <- all_data_clean[all_data_clean$f.eid %in% train_ids, -which(colnames(all_data_clean) == "f.eid")]
test_data <- all_data_clean[all_data_clean$f.eid %in% test_ids, -which(colnames(all_data_clean) == "f.eid")]

x_train <- data.matrix(train_data[, !colnames(train_data) %in% "Servings_UPF"])
y_train <- train_data[["Servings_UPF"]]

x_test <- data.matrix(test_data[, !colnames(test_data) %in% "Servings_UPF"])
y_test <- test_data[["Servings_UPF"]]

penalty_factor <- ifelse(colnames(x_train) %in% protein_names, 1, 0)

set.seed(17463)
cv_enet <- cv.glmnet(
  x = x_train,
  y = y_train,
  alpha = 0.5,
  nfolds = 10,
  type.measure = "mse",
  penalty.factor = penalty_factor,
  standardize = TRUE
)
best_lambda <- cv_enet$lambda.min
cat("Best lambda (minimum MSE):", best_lambda, "\n")

# Identification of selected proteins and corresponding coefficients
final_coefs_matrix <- as.matrix(coef(cv_enet, s = best_lambda))
selected_vars <- rownames(final_coefs_matrix)[final_coefs_matrix != 0]
selected_coefs <- final_coefs_matrix[final_coefs_matrix != 0]

protein_mask <- selected_vars %in% protein_names
final_proteins <- selected_vars[protein_mask]
final_weights <- selected_coefs[protein_mask]

result_df <- data.frame(
  Protein = final_proteins,
  Weight = final_weights,
  Lambda = best_lambda
)

# Construction of the proteomic signature
final_key_proteins <- final_proteins
final_key_coefficients <- setNames(final_weights, final_proteins)
protein_expr <- normalized_prot[, c("f.eid", protein_names[protein_names %in% final_key_proteins]), drop = FALSE]
matched_coefs <- final_key_coefficients[colnames(protein_expr)[-1]]
for (ppp in final_key_proteins) {
  protein_expr[[paste0("weighted_", ppp)]] <- protein_expr[[ppp]] * matched_coefs[ppp]
}
weighted_cols <- paste0("weighted_", final_key_proteins)
protein_expr <- protein_expr %>% mutate(protein_feature = rowSums(dplyr::select(., all_of(weighted_cols))))
protein_expr1 <- protein_expr[, !colnames(protein_expr) %in% weighted_cols, drop = FALSE]
protein_expr1$Set_Type <- ifelse(protein_expr1$f.eid %in% train_ids, "Train",
                                 ifelse(protein_expr1$f.eid %in% test_ids, "Test", "Unknown"))

write.csv(protein_expr1, "EN_key_protein_data.csv", row.names = FALSE)
write.csv(result_df, "EN_protein_weights.csv", row.names = FALSE)
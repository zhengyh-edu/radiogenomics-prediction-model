## GitHub-ready workflow (no IO)
## Expected inputs:
## - sadata: data.frame with ID/time/event and features
## - outdata1: optional external validation data.frame

library(tidyverse)
library(survival)
library(Boruta)
library(recipes)
library(glmnet)
library(mlr3verse)
library(mlr3proba)
library(mlr3extralearners)
sadata <-sadata[, -1]
colnames(sadata)
outdata1 <- outdata1[, 1:841]

any(is.na(sadata))
range(unique(sadata$time))
sadata$time=sadata$time*30
outdata1$time=outdata1$time*30
range(unique(sadata$time))
colnames(sadata)
radiomics<- sadata[, c(1:3,21:831)]
gene<- sadata[, c(1:3,14:20)]
clinical<- sadata[, c(1:13)]
outdata<- outdata1[, c(1:2,4:841)]
# for(i in c(4:9,25)){
#   sadata[[i]] <- factor(sadata[[i]])
# }
# 
# # sadata$T <- NULL
# # sadata$N <- NULL
# # sadata$M <- NULL
# colnames(sadata)
# sadata <- sadata %>%
#   # na.omit() %>%
# 
# skimr::skim(sadata)
# sadata$os=sadata$os*30
itps <- c(365 * c(1, 3, 5))
itps
table(cut(sadata$time, c(0, itps, Inf)))

measure_sa <- msrs("surv.cindex")
measure_sa

###################################################

normalize_zscore <- function(x) {
  return((x - mean(x)) / sd(x))
}

data_normalized <- radiomics

library(ggplot2)
library(dplyr)
library(caret)
library(viridis)
library(scales)
library(patchwork)

normalize_zscore <- function(x) {
  return((x - mean(x)) / sd(x))
}

data_normalized <- radiomics

numeric_columns <- sapply(data_normalized, is.numeric)
numeric_columns <- names(data_normalized)[numeric_columns & !names(data_normalized) %in% c("event", "time","ID")]

data_normalized[numeric_columns] <- lapply(data_normalized[numeric_columns], normalize_zscore)
radiomics2 <- data_normalized

##############################################################################
##############################################################################

merged_data <- merge(radiomics2, gene[, c("ID", "Riskscore")], by = "ID", all.x = TRUE)

ks_result <- ks.test(merged_data$Riskscore, "pnorm", 
                     mean = mean(merged_data$Riskscore), 
                     sd = sd(merged_data$Riskscore))
print(ks_result)
qqnorm(merged_data$Riskscore)
qqline(merged_data$Riskscore, col = "red")

set.seed(12)
training_index <- sample(1:nrow(merged_data), 0.7 * nrow(merged_data), replace = FALSE)
validation_index <- setdiff(1:nrow(merged_data), training_index)

train_data <- merged_data[training_index, ]
test_data <- merged_data[validation_index, ]



##########################################################################################
library(mRMRe)
mrmr_features <- names(train_data)[sapply(train_data, is.numeric)]
mrmr_features <- mrmr_features[!mrmr_features %in% c("event", "time", "ID")]

feature_matrix <- train_data[, mrmr_features, drop = FALSE]
target_vector <- train_data$Riskscore


mrmr_data <- mRMR.data(data = data.frame(feature_matrix, target = target_vector))

feature_count <- min(21, ncol(feature_matrix))

mrmr_result <- mRMR.ensemble(data = mrmr_data, 
                             target_indices = ncol(mrmr_data@data),
                             feature_count = feature_count,
                             solution_count = 1)

selected_features <- mrmr_features[as.numeric(mrmr_result@filters[[1]])]


##############################################################################
##############################################################################

auto_cor_test <- function(x, y) {
  x_normal <- shapiro.test(x)$p.value >= 0.05
  y_normal <- shapiro.test(y)$p.value >= 0.05
  
  if (x_normal & y_normal) {
    test <- cor.test(x, y, method = "pearson")
    method_used <- "pearson"
  } else {
    test <- cor.test(x, y, method = "spearman")
    method_used <- "spearman"
  }
  
  return(list(
    estimate = test$estimate,
    p.value = test$p.value,
    method = method_used
  ))
}

cor_test_results <- lapply(selected_features, function(feature_name) {
  x <- train_data[[feature_name]]
  test_result <- auto_cor_test(x, train_data$Riskscore)
  
  data.frame(
    feature = feature_name,
    correlation = test_result$estimate,
    p.value = test_result$p.value,
    method = test_result$method,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

cor_df <- cor_test_results %>%
  mutate(
    p.adjusted = p.adjust(p.value, method = "BH"),
    abs_correlation = abs(correlation),
    significance = case_when(
      p.adjusted < 0.001 ~ "***",
      p.adjusted < 0.01 ~ "**",
      p.adjusted < 0.05 ~ "*",
      TRUE ~ ""
    ),
    label = sprintf("%.2f%s (%s)", correlation, significance, method),
    significance_group = cut(p.adjusted,
                             breaks = c(0, 0.001, 0.01, 0.05, 1),
                             labels = c("FDR < 0.001", "FDR < 0.01", "FDR < 0.05", "Not significant"),
                             include.lowest = TRUE),
    method_group = factor(method, levels = c("pearson", "spearman"))
  ) %>%
  arrange(desc(abs_correlation))

meaningful_features <- cor_df %>%
  filter(
    p.adjusted < 0.05,
    abs_correlation > 0.1,
    feature != "Riskscore"
  ) %>%
  pull(feature)



p_meaningful <- cor_df %>%
  filter(feature %in% meaningful_features) %>%
  ggplot(aes(x = "Riskscore", 
             y = reorder(feature, correlation),
             fill = correlation,
             alpha = significance_group)) +
  geom_tile(color = "white", size = 0.4, width = 0.7) +
  geom_text(aes(label = label), 
            color = "black", 
            size = 3.5,
            fontface = "plain") +
  scale_fill_gradient2(
    low = "#2c7bb6",
    mid = "white",
    high = "#d7191c",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Correlation coefficient",
    guide = guide_colorbar(
      barwidth = 0.8,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  scale_alpha_manual(
    values = c("FDR < 0.001" = 1, "FDR < 0.01" = 0.9, "FDR < 0.05" = 0.8, "Not significant" = 0.6),
    name = "Significance Level",
    guide = guide_legend(
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  facet_grid(method_group ~ ., scales = "free_y", space = "free_y") +
  labs(
    x = NULL,
    y = "Radiomics features",
    title = "",
    subtitle = paste("Filtered:", length(meaningful_features), "significant features (FDR < 0.05 & |r| > 0.1)"),
    caption = "Significance levels (FDR-adjusted): *** FDR < 0.001; ** FDR < 0.01; * FDR < 0.05"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_text(face = "plain", color = "black"),
    axis.title.y = element_text(face = "plain", margin = margin(r = 12)),
    panel.grid = element_blank(),
    plot.title = element_text(
      face = "plain",
      size = 16,
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    plot.subtitle = element_text(
      face = "plain",
      size = 12,
      hjust = 0.5,
      margin = margin(b = 10)
    )
  )

print(p_meaningful)

if (length(meaningful_features) > 0) {
  meaningful_formula <- as.formula(paste("Riskscore ~", paste(meaningful_features, collapse = " + ")))
  meaningful_lm_model <- lm(meaningful_formula, data = train_data)
  
  meaningful_coefficients <- coef(meaningful_lm_model)[-1]
  meaningful_coeff_df <- data.frame(
    feature = names(meaningful_coefficients),
    coefficient = as.numeric(meaningful_coefficients),
    stringsAsFactors = FALSE
  )
  
  meaningful_final <- meaningful_coeff_df %>%
    left_join(cor_df %>% filter(feature %in% meaningful_features), by = "feature") %>%
    mutate(
      direction = ifelse(coefficient > 0, "Positive", "Negative"),
      coefficient_label = sprintf("%.3f%s", coefficient, significance),
      correlation_label = sprintf("%.3f", correlation)
    ) %>%
    arrange(coefficient)
  
  meaningful_coeff_plot <- ggplot(meaningful_final, 
                                  aes(x = coefficient, 
                                      y = reorder(feature, coefficient),
                                      fill = direction)) +
    geom_col(width = 0.7, alpha = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
    geom_text(aes(label = coefficient_label), 
              hjust = ifelse(meaningful_final$coefficient >= 0, -0.1, 1.1),
              size = 3.5, color = "black") +
    scale_fill_manual(
      values = c("Positive" = "#d7191c", "Negative" = "#2c7bb6"),
      name = "Coefficient Direction"
    ) +
    labs(
      x = "Linear Model Coefficient",
      y = "Significant Features",
      title = "Coefficients of Significant Features",
      subtitle = paste(length(meaningful_features), "features with FDR < 0.05 & |r| > 0.1")
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(color = "black", size = 10),
      axis.text.x = element_text(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
      plot.title = element_text(face = "plain", hjust = 0.5, size = 16),
      plot.subtitle = element_text(face = "plain", hjust = 0.5, size = 12),
      legend.position = "bottom"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)))
  
  print(meaningful_coeff_plot)
  
  test_meaningful_predictions <- predict(meaningful_lm_model, newdata = test_data)
  test_meaningful_correlation <- cor.test(test_meaningful_predictions, test_data$Riskscore)
  print(meaningful_final %>% 
          select(feature, coefficient, correlation, p.value, p.adjusted, significance))
  
} 
##############################################################################
##############################################################################
if (length(meaningful_features) > 0) {
  p_meaningful_small <- p_meaningful + 
    theme(axis.text.y = element_text(size = 9),
          plot.subtitle = element_text(size = 10))
  
  meaningful_coeff_plot_small <- meaningful_coeff_plot + 
    theme(axis.text.y = element_blank(),
          axis.title.y = element_blank(),
          plot.subtitle = element_text(size = 10))
  
  combined_plot <- p_meaningful_small + meaningful_coeff_plot_small +
    plot_layout(ncol = 2, widths = c(2, 1)) +
    plot_annotation(
      title = "Significant Radiomics Features: Correlation and Coefficients",
      theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "plain"))
    )
  
  print(combined_plot)
}

cat("\n=== 特征筛选统计 ===\n")
cat("MRMR初始选择特征数:", length(selected_features), "\n")
cat("经过相关性筛选后特征数:", length(meaningful_features), "\n")
cat("筛选比例:", round(length(meaningful_features) / (length(selected_features) - 1) * 100, 1), "%\n")
###############################################################
train_data <- train_data %>%
  mutate(
    Radiomics_Score = rowSums(
      across(
        all_of(meaningful_features_clean),
        ~ .x * cor_df$correlation[cor_df$feature == cur_column()]
      ),
      na.rm = TRUE
    )
  )
print(summary(train_data$Radiomics_Score))

test_data <- test_data %>%
  mutate(
    Radiomics_Score = rowSums(
      across(
        all_of(meaningful_features_clean),
        ~ .x * cor_df$correlation[cor_df$feature == cur_column()]
      ),
      na.rm = TRUE
    )
  )
print(summary(test_data$Radiomics_Score))

ks_test <- ks.test(train_data$Radiomics_Score, test_data$Radiomics_Score)
print(ks_test)



library(ggpubr)
distribution_plot <- ggdensity(
  bind_rows(
    mutate(train_data, Group = "Train"),
    mutate(test_data, Group = "Test")
  ), 
  x = "Radiomics_Score",
  fill = "Group", 
  palette = c("#0073C2", "#EFC000"),
  add = "mean", 
  rug = TRUE,
  title = "Radiomics Score Distribution: Train vs Test (7 Significant Features)"
)
print(distribution_plot)

p1 <- ggplot(train_data, aes(x = Radiomics_Score)) +
  geom_histogram(fill = "blue", alpha = 0.5, bins = 30) +
  geom_vline(aes(xintercept = mean(Radiomics_Score)), color = "darkblue", linetype = "dashed") +
  labs(title = "Training Set Radiomics Score Distribution",
       subtitle = "7 Significant Features",
       x = "Radiomics Score", y = "Frequency") +
  theme_minimal()

p2 <- ggplot(test_data, aes(x = Radiomics_Score)) +
  geom_histogram(fill = "red", alpha = 0.5, bins = 30) +
  geom_vline(aes(xintercept = mean(Radiomics_Score)), color = "darkred", linetype = "dashed") +
  labs(title = "Test Set Radiomics Score Distribution",
       subtitle = "7 Significant Features",
       x = "Radiomics Score", y = "Frequency") +
  theme_minimal()

combined_hist_plot <- p1 + p2
print(combined_hist_plot)

train_cor <- cor.test(train_data$Radiomics_Score, train_data$Riskscore)
test_cor <- cor.test(test_data$Radiomics_Score, test_data$Riskscore)


cor_plot_train <- ggplot(train_data, aes(x = Radiomics_Score, y = Riskscore)) +
  geom_point(alpha = 0.6, color = "#0073C2") +
  geom_smooth(method = "lm", color = "darkblue", se = TRUE) +
  labs(title = paste("Training Set: r =", round(train_cor$estimate, 3)),
       subtitle = "7 Significant Features",
       x = "Radiomics Score", y = "Riskscore") +
  theme_minimal()

cor_plot_test <- ggplot(test_data, aes(x = Radiomics_Score, y = Riskscore)) +
  geom_point(alpha = 0.6, color = "#EFC000") +
  geom_smooth(method = "lm", color = "darkred", se = TRUE) +
  labs(title = paste("Test Set: r =", round(test_cor$estimate, 3)),
       subtitle = "7 Significant Features",
       x = "Radiomics Score", y = "Riskscore") +
  theme_minimal()

combined_cor_plot <- cor_plot_train + cor_plot_test
print(combined_cor_plot)

##############################################################################

numeric_columns_out <- sapply(outdata, is.numeric)
numeric_columns_out <- names(outdata)[numeric_columns_out & !names(outdata) %in% c("event", "time", "ID","stage")]

outdata_normalized <- outdata
outdata_normalized[numeric_columns_out] <- lapply(outdata_normalized[numeric_columns_out], normalize_zscore)

print(summary(outdata_normalized[, numeric_columns_out[1:5]]))

outdata_fixed <- outdata_normalized

feature_types_fixed <- sapply(outdata_fixed[, available_features], class)
outdata_normalized <- outdata_fixed %>%
  mutate(
    Radiomics_Score = rowSums(
      across(
        all_of(available_features),
        ~ {
          feature_name <- cur_column()
          correlation_weight <- cor_df$correlation[cor_df$feature == feature_name]
          .x * correlation_weight
        }
      ),
      na.rm = TRUE
    )
  )

print(summary(outdata_normalized$Radiomics_Score))
outdata_normalized$...841=NULL

##############################################################################

combined_data <- bind_rows(
  mutate(train_data, Dataset = "Train"),
  mutate(test_data, Dataset = "Test")
)

combined_data2 <- clinical %>%
  left_join(gene %>% select(ID, Riskscore), by = "ID") %>%
  left_join(combined_data %>% select(ID, Radiomics_Score, Dataset, all_of(meaningful_features_clean)), by = "ID")

combined_data2 <- combined_data2 %>%
  rename(Riskscore = Riskscore)

combined_data3 <- combined_data2 %>%
  left_join(sadata %>% select(ID, Risk), by = "ID")
print(colSums(is.na(combined_data3)))


feature_weights <- cor_df %>%
  filter(feature %in% meaningful_features_clean) %>%
  select(feature, correlation, p.value, p.adjusted, significance) %>%
  arrange(desc(abs(correlation)))


feature_importance_plot <- ggplot(feature_weights, 
                                  aes(x = abs(correlation), 
                                      y = reorder(feature, abs(correlation)),
                                      fill = ifelse(correlation > 0, "Positive", "Negative"))) +
  geom_col(alpha = 0.8) +
  geom_text(aes(label = sprintf("%.3f%s", correlation, significance)), 
            hjust = -0.1, size = 3.5) +
  scale_fill_manual(
    values = c("Positive" = "#d7191c", "Negative" = "#2c7bb6"),
    name = "Correlation Direction"
  ) +
  labs(
    x = "",
    y = "",
    title = "",
    subtitle = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(color = "black", size = 10),
    panel.grid.major.y = element_blank()
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1)))

print(feature_importance_plot)

#################################################
train_data$time <- train_data$time/30
test_data$time <- test_data$time /30

library(survivalROC)

roc_cutoff <- survivalROC(
  Stime = train_data$time,
  status = train_data$event,
  marker = train_data$Radiomics_Score,
  predict.time = 60,
  method = "KM"
)

best_cutoff <- roc_cutoff$cut.values[which.max(roc_cutoff$TP - roc_cutoff$FP)]

train_data$Radiomics_score <- ifelse(
  train_data$Radiomics_Score > best_cutoff,
  'High score',
  'Low score'
)




test_data$Radiomics_score <- ifelse(
  test_data$Radiomics_Score > best_cutoff,
  'High score',
  'Low score'
)


###############################################################
outdata_normalized$Radiomics_score <- ifelse(
  outdata_normalized$Radiomics_Score > best_cutoff,
  'High score',
  'Low score'
)

cutoff_plot <- ggplot(data.frame(
  cutoff = roc_cutoff$cut.values,
  youden = roc_cutoff$TP - roc_cutoff$FP
), aes(x = cutoff, y = youden)) +
  geom_line(color = "blue", size = 1) +
  geom_vline(xintercept = best_cutoff, color = "red", linetype = "dashed", size = 1) +
  geom_point(aes(x = best_cutoff, y = max(roc_cutoff$TP - roc_cutoff$FP)), 
             color = "red", size = 3) +
  labs(
    title = "Optimal Cutoff Selection by Youden Index",
    x = "Cutoff Value",
    y = "Youden Index (TP - FP)",
    subtitle = paste("Optimal cutoff =", round(best_cutoff, 3))
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(cutoff_plot)

score_dist_plot <- ggplot(bind_rows(
  mutate(train_data, Dataset = "Train"),
  mutate(test_data, Dataset = "Test")
), aes(x = Radiomics_Score, fill = Radiomics_score)) +
  geom_density(alpha = 0.6) +
  geom_vline(xintercept = best_cutoff, color = "red", linetype = "dashed", size = 1) +
  facet_wrap(~ Dataset, ncol = 2) +
  labs(
    title = "Radiomics Score Distribution by Group",
    x = "Radiomics Score",
    y = "Density",
    subtitle = paste("Cutoff =", round(best_cutoff, 3))
  ) +
  theme_minimal()

print(score_dist_plot)

combined_data4 <- bind_rows(
  mutate(train_data, Dataset = "Train"),
  mutate(test_data, Dataset = "Test")
)
combined_data5 <- combined_data3 %>%
  left_join(combined_data4 %>% select(ID, Radiomics_score), by = "ID")
print(colSums(is.na(combined_data5)))

combined_data5 <- combined_data5%>%
  rename(Radiomics = Radiomics_score)
colnames(combined_data5)


outdata_normalized$stage <- outdata1$stage

library(survminer)
sfit=survfit(Surv(time, event)~Radiomics_score, data=train_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
###########################################################
sfit=survfit(Surv(time, event)~Radiomics_score, data=test_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
################################
sfit=survfit(Surv(time, event)~Radiomics_score, data=outdata_normalized)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

train_median <- median(train_data$Radiomics_Score, na.rm = TRUE)

train_data$Radiomics_score <- ifelse(
  train_data$Radiomics_Score > train_median,
  'High score',
  'Low score'
)

test_data$Radiomics_score <- ifelse(
  test_data$Radiomics_Score > train_median,
  'High score',
  'Low score'
)
outdata_normalized$Radiomics_score <- ifelse(
  outdata_normalized$Radiomics_Score > train_median,
  'High score',
  'Low score'
)

sfit=survfit(Surv(time, event)~Radiomics_score, data=outdata_normalized)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)



sfit=survfit(Surv(time, event)~Radiomics_score, data=train_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

sfit=survfit(Surv(time, event)~Radiomics_score, data=test_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)


clinical_train_data <- clinical[training_index, ]
clinical_test_data <- clinical[validation_index, ]
table(clinical_train_data$race)
gene_train_data<- gene[training_index, ]
gene_test_data<- gene[validation_index, ] 
model1 = coxph(formula = Surv(time, event) ~ race, data =clinical_train_data)#1
print(model1)
summary(model1)

model2 = coxph(formula = Surv(time, event) ~ Age, data =clinical_train_data)#1
summary(model2)
table(clinical_train_data$Age)

model3 = coxph(formula = Surv(time, event) ~ gender, data = clinical_train_data)#1
print(model3)
summary(model3)
table(clinical_train_data$gender)

model4 = coxph(formula = Surv(time, event) ~ stage, data =  clinical_train_data)#1
print(model4)
summary(model4)
table(clinical_train_data$stage)

model5 = coxph(formula = Surv(time, event) ~ grade, data = clinical_train_data)#1
print(model5)
summary(model5)
table(clinical_train_data$grade)

model6 = coxph(formula = Surv(time, event) ~ laterality, data = clinical_train_data)#1
print(model6)
summary(model6)
table(clinical_train_data$laterality)

model7 = coxph(formula = Surv(time, event) ~ Risk, data =gene_train_data)#1
print(model7)
summary(model7)
table(gene_train_data$Risk)

##############################################
sfit=survfit(Surv(time, event)~stage, data= clinical_train_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

############################################################################################
sfit=survfit(Surv(time, event)~grade, data= clinical_train_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

###############################################################################################
sfit=survfit(Surv(time, event)~Risk, data= gene_train_data)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)

ggsurvplot(sfit, pval = TRUE, risk.table = TRUE)
######################################################################################################


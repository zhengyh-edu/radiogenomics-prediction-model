## 3-mlr3proba-.R
## GitHub-ready script (no file IO)
## Expected objects:
## - train_df, test_df (required)
## - external_df (optional)

# install.packages("devtools")
# library(devtools)
# devtools::install_github("mlr-org/mlr3proba")
# devtools::install_github("mlr-org/mlr3extralearners@*release")
library(tidyverse)
library(survival)
library(mlr3verse)
library(mlr3proba)
library(mlr3extralearners)
source("tidyfuncs4sa.R")

colnames(sadata)

for(i in c(3, 5, 9)){
  sadata[[i]] <- factor(sadata[[i]])
}

sadata$pid <- NULL
sadata <- sadata %>%
  # na.omit() %>%
  filter(rfstime > 0)

skimr::skim(sadata)

range(unique(sadata$rfstime))
itps <- c(365 * c(1, 3, 5))
itps
table(cut(sadata$rfstime, c(0, itps, Inf)))

measure_sa <- msrs("surv.cindex")
measure_sa

###################################################

selx <- 
  c("")

set.seed(42)
datasplit <- rsample::initial_split(
  sadata, prop = 0.7, strata = status
)
traindata <- rsample::training(datasplit) %>%
  select(rfstime, status, all_of(selx)) %>%
  sample_n(nrow(.))
testdata <- rsample::testing(datasplit) %>%
  select(rfstime, status, all_of(selx)) %>%
  sample_n(nrow(.))

sadata2 <- sadata
sadata2$set <- "Test"
sadata2$set[datasplit$in_id] <- "Train"
sadata2$set <- factor(sadata2$set)
sfit_set <- 
  survfit(Surv(rfstime, status) ~ set, data=sadata2)
survminer::ggsurvplot(
  sfit_set,
  pval=TRUE, 
  pval.coord = c(0.1, 0.5),
  risk.table=TRUE,
  ggtheme = survminer::theme_survminer() +
    theme(text = element_text(family = "serif")),
  font.family = "serif"
)

task_train <- as_task_surv(
  traindata, 
  time = "rfstime",
  event = "status", 
  type = "right"
)
task_train
task_test <- as_task_surv(
  testdata, 
  time = "rfstime",
  event = "status", 
  type = "right"
)
task_test


learner_ridge <- as_learner(
  po("encode", method = "treatment") %>>%
    lrn(
      "surv.cv_glmnet",
      type.measure = "C",
      alpha = 0,
      s = "lambda.min" # "lambda.1se"
    )
)
learner_ridge$id <- "ridge"
learner_ridge

set.seed(42)
learner_ridge$train(task_train)
learner_ridge

learner_ridge$base_learner()$model$model
coef(learner_ridge$base_learner()$model$model, s = "lambda.min") # "lambda.1se"
plot(learner_ridge$base_learner()$model$model)

###################################################

predtrain_ridge <- learner_ridge$predict(task_train)
predprobtrain_ridge <- predprob(
  pred = predtrain_ridge, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "ridge", 
  dataset = "train", 
  timepoints = itps
)
predtrain_ridge$score(measure_sa)
bootci_cindex(learner_ridge, traindata)
evaltrain_ridge <- eval4sa(
  predprob = predprobtrain_ridge,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "ridge",
  dataset = "train",
  timepoints = itps,
  calimethod = "nne",  # quantile
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_ridge$plot_risk
evaltrain_ridge$auroc
evaltrain_ridge$plotroc
evaltrain_ridge$aupr
evaltrain_ridge$plotpr
evaltrain_ridge$brierscore
evaltrain_ridge$plotcalibration
evaltrain_ridge$plotdca

predtest_ridge <- learner_ridge$predict(task_test)
predprobtest_ridge <- predprob(
  pred = predtest_ridge, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "ridge", 
  dataset = "test", 
  timepoints =itps
)
predtest_ridge$score(measure_sa)
bootci_cindex(learner_ridge, testdata)
evaltest_ridge <- eval4sa(
  predprob = predprobtest_ridge,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "ridge",
  dataset = "test",
  timepoints = itps,
  calimethod = "nne",  # quantile
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_ridge$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_ridge$plot_risk
evaltest_ridge$auroc
evaltest_ridge$plotroc
evaltest_ridge$aupr
evaltest_ridge$plotpr
evaltest_ridge$brierscore
evaltest_ridge$plotcalibration
evaltest_ridge$plotdca

save(predprobtrain_ridge,
     evaltrain_ridge,
     predprobtest_ridge,
     evaltest_ridge,
     file = ".\\mlsa\\ridge.RData")

traindata4sadata <- traindata
learner_ridge4sadata <- learner_ridge
save(traindata4sadata,
     learner_ridge4sadata,
     file = ".\\mlsashiny\\ridge.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_ridge <- learner_ridge$predict_newdata(newdata)
predprobnew_ridge <- predprob(
  pred = prednew_ridge, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "ridge", 
  dataset = "new", 
  timepoints =itps
)
prednew_ridge$score(measure_sa)
bootci_cindex(learner_ridge, newdata)
evalnew_ridge <- eval4sa(
  predprob = predprobnew_ridge,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "ridge",
  dataset = "new",
  timepoints = itps,
  calimethod = "nne",  # quantile
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_ridge$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_ridge$plot_risk
evalnew_ridge$auroc
evalnew_ridge$plotroc
evalnew_ridge$aupr
evalnew_ridge$plotpr
evalnew_ridge$brierscore
evalnew_ridge$plotcalibration
evalnew_ridge$plotdca

#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_ridge <- survex::explain_survival(
  learner_ridge, 
  data = traindatax,
  y = traindatay,
  predict_function = risk_pred,
  predict_survival_function = surv_pred,
  predict_cumulative_hazard_function = chf_pred,
  label = "ridge",
  times = itps
)

viplot(exper_ridge, output_type = "risk")
viplot(exper_ridge, output_type = "survival")

pdplot(exper_ridge, convars, output_type = "survival")
pdplot(exper_ridge, convars, output_type = "chf")
pdplot(exper_ridge, convars, output_type = "risk")
pdplot(exper_ridge, catvars, output_type = "survival")
pdplot(exper_ridge, catvars, output_type = "chf")
pdplot(exper_ridge, catvars, output_type = "risk")


shap4one(exper_ridge, traindatax[1,], output_type = "survival")
shap4one(exper_ridge, traindatax[1,], output_type = "risk")

shap4all_ridge <- survex::model_survshap(
  exper_ridge,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_ridge)
plot(shap4all_ridge, geom = "beeswarm")
plot(shap4all_ridge, geom = "profile", variable = "nodes")
plot(shap4all_ridge, geom = "profile", variable = "grade")

sumshap_ridge <- sumshap(
  exper_ridge, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_ridge$shapvipplot
sumshap_ridge$shapplotd
sumshap_ridge$shapplotc

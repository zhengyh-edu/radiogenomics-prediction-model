## 4-mlr3proba-.R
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


learner_enet <- as_learner(
  po("encode", method = "treatment") %>>%
    lrn(
      "surv.cv_glmnet",
      type.measure = "C",
      alpha = to_tune(),
      s = "lambda.1se" # "lambda.min"
    )
)
learner_enet$id <- "enet"
learner_enet

future::plan("multisession")

set.seed(42)
tune_enet <- tune(
  tuner = tnr(
    "grid_search", 
    resolution = 10
  ),
  task = task_train,
  learner = learner_enet,
  resampling = rsmp("cv", folds = 5),
  measure = msr("surv.cindex"),
  terminator = trm("none")
)
tune_enet

learner_enet$param_set$values <-
  tune_enet$result_learner_param_vals
set.seed(42)
learner_enet$train(task_train)
learner_enet

learner_enet$base_learner()$model$model
coef(learner_enet$base_learner()$model$model, s = "lambda.1se") # "lambda.min"
plot(learner_enet$base_learner()$model$model)

###################################################

predtrain_enet <- learner_enet$predict(task_train)
predprobtrain_enet <- predprob(
  pred = predtrain_enet, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "enet", 
  dataset = "train", 
  timepoints = itps
)
predtrain_enet$score(measure_sa)
bootci_cindex(learner_enet, traindata)
evaltrain_enet <- eval4sa(
  predprob = predprobtrain_enet,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "enet",
  dataset = "train",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_enet$plot_risk
evaltrain_enet$auroc
evaltrain_enet$plotroc
evaltrain_enet$aupr
evaltrain_enet$plotpr
evaltrain_enet$brierscore
evaltrain_enet$plotcalibration
evaltrain_enet$plotdca

predtest_enet <- learner_enet$predict(task_test)
predprobtest_enet <- predprob(
  pred = predtest_enet, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "enet", 
  dataset = "test", 
  timepoints =itps
)
predtest_enet$score(measure_sa)
bootci_cindex(learner_enet, testdata)
evaltest_enet <- eval4sa(
  predprob = predprobtest_enet,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "enet",
  dataset = "test",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_enet$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_enet$plot_risk
evaltest_enet$auroc
evaltest_enet$plotroc
evaltest_enet$aupr
evaltest_enet$plotpr
evaltest_enet$brierscore
evaltest_enet$plotcalibration
evaltest_enet$plotdca

save(predprobtrain_enet,
     evaltrain_enet,
     predprobtest_enet,
     evaltest_enet,
     file = ".\\mlsa\\enet.RData")

traindata4sadata <- traindata
learner_enet4sadata <- learner_enet
besthp_enet4sadata <- tune_enet$result_learner_param_vals
save(traindata4sadata,
     learner_enet4sadata,
     besthp_enet4sadata,
     file = ".\\mlsashiny\\enet.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_enet <- learner_enet$predict_newdata(newdata)
predprobnew_enet <- predprob(
  pred = prednew_enet, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "enet", 
  dataset = "new", 
  timepoints =itps
)
prednew_enet$score(measure_sa)
bootci_cindex(learner_enet, newdata)
evalnew_enet <- eval4sa(
  predprob = predprobnew_enet,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "enet",
  dataset = "new",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_enet$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_enet$plot_risk
evalnew_enet$auroc
evalnew_enet$plotroc
evalnew_enet$aupr
evalnew_enet$plotpr
evalnew_enet$brierscore
evalnew_enet$plotcalibration
evalnew_enet$plotdca

#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_enet <- survex::explain_survival(
  learner_enet, 
  data = traindatax,
  y = traindatay,
  predict_function = risk_pred,
  predict_survival_function = surv_pred,
  predict_cumulative_hazard_function = chf_pred,
  label = "enet",
  times = itps
)

viplot(exper_enet, output_type = "risk")
viplot(exper_enet, output_type = "survival")

pdplot(exper_enet, convars, output_type = "survival")
pdplot(exper_enet, convars, output_type = "chf")
pdplot(exper_enet, convars, output_type = "risk")
pdplot(exper_enet, catvars, output_type = "survival")
pdplot(exper_enet, catvars, output_type = "chf")
pdplot(exper_enet, catvars, output_type = "risk")


shap4one(exper_enet, traindatax[1,], output_type = "survival")
shap4one(exper_enet, traindatax[1,], output_type = "risk")

shap4all_enet <- survex::model_survshap(
  exper_enet,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_enet)
plot(shap4all_enet, geom = "beeswarm")
plot(shap4all_enet, geom = "profile", variable = "nodes")
plot(shap4all_enet, geom = "profile", variable = "grade")

sumshap_enet <- sumshap(
  exper_enet, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_enet$shapvipplot
sumshap_enet$shapplotd
sumshap_enet$shapplotc

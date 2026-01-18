## 7-mlr3proba-xgboost.R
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


learner_xgboost <- as_learner(
  po("encode", method = "treatment") %>>%
    lrn(
      "surv.xgboost.cox",
      nrounds = to_tune(), 
      max_depth = to_tune(),
      eta = to_tune()
    )
)
learner_xgboost$id <- "xgboost"
learner_xgboost

future::plan("multisession")

set.seed(42)
tune_xgboost <- tune(
  tuner = tnr("random_search"),
  task = task_train, 
  learner = learner_xgboost,
  resampling = rsmp("cv", folds = 5),
  measure = msr("surv.cindex"),
  terminator = trm("evals", n_evals = 20)
)
tune_xgboost
tune_xgboost$archive$data %>%
  as.data.frame() %>%
  select(1:4) %>%
  plotly::plot_ly(
    type = 'parcoords',
    line = list(color = ~surv.cindex, 
                colorscale = 'Jet', 
                showscale = T),
    dimensions = list(
      list(label = 'nrounds', values = ~surv.xgboost.cox.nrounds),
      list(label = 'max_depth', values = ~surv.xgboost.cox.max_depth),
      list(label = 'eta', values = ~surv.xgboost.cox.eta)
    )
  ) %>%
  plotly::layout(title = "xgboost HPO Guided by C-Index",
                 font = list(family = "serif"))

learner_xgboost$param_set$values <-
  tune_xgboost$result_learner_param_vals
set.seed(42)
learner_xgboost$train(task_train)

learner_xgboost

###################################################

predtrain_xgboost <- learner_xgboost$predict(task_train)
predprobtrain_xgboost <- predprob(
  pred = predtrain_xgboost, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "xgboost", 
  dataset = "train", 
  timepoints = itps
)
predtrain_xgboost$score(measure_sa)
bootci_cindex(learner_xgboost, traindata)
evaltrain_xgboost <- eval4sa(
  predprob = predprobtrain_xgboost,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "xgboost",
  dataset = "train",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_xgboost$plot_risk
evaltrain_xgboost$auroc
evaltrain_xgboost$plotroc
evaltrain_xgboost$aupr
evaltrain_xgboost$plotpr
evaltrain_xgboost$brierscore
evaltrain_xgboost$plotcalibration
evaltrain_xgboost$plotdca

predtest_xgboost <- learner_xgboost$predict(task_test)
predprobtest_xgboost <- predprob(
  pred = predtest_xgboost, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "xgboost", 
  dataset = "test", 
  timepoints =itps
)
predtest_xgboost$score(measure_sa)
bootci_cindex(learner_xgboost, testdata)
evaltest_xgboost <- eval4sa(
  predprob = predprobtest_xgboost,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "xgboost",
  dataset = "test",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_xgboost$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_xgboost$plot_risk
evaltest_xgboost$auroc
evaltest_xgboost$plotroc
evaltest_xgboost$aupr
evaltest_xgboost$plotpr
evaltest_xgboost$brierscore
evaltest_xgboost$plotcalibration
evaltest_xgboost$plotdca

save(predprobtrain_xgboost,
     evaltrain_xgboost,
     predprobtest_xgboost,
     evaltest_xgboost,
     file = ".\\mlsa\\xgboost.RData")

traindata4sadata <- traindata
learner_xgboost4sadata <- learner_xgboost
save(traindata4sadata,
     learner_xgboost4sadata,
     file = ".\\mlsashiny\\xgboost.RData")


traindata4sadata <- traindata
learner_xgboost4sadata <- learner_xgboost
besthp_xgboost4sadata <- tune_xgboost$result_learner_param_vals
save(traindata4sadata,
     learner_xgboost4sadata,
     besthp_xgboost4sadata,
     file = ".\\mlsashiny\\xgboost.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_xgboost <- learner_xgboost$predict_newdata(newdata)
predprobnew_xgboost <- predprob(
  pred = prednew_xgboost, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "xgboost", 
  dataset = "new", 
  timepoints =itps
)
prednew_xgboost$score(measure_sa)
bootci_cindex(learner_xgboost, newdata)
evalnew_xgboost <- eval4sa(
  predprob = predprobnew_xgboost,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "xgboost",
  dataset = "new",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_xgboost$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_xgboost$plot_risk
evalnew_xgboost$auroc
evalnew_xgboost$plotroc
evalnew_xgboost$aupr
evalnew_xgboost$plotpr
evalnew_xgboost$brierscore
evalnew_xgboost$plotcalibration
evalnew_xgboost$plotdca

#############################################

traindatax <- 
  as.data.frame(traindata[, task_train$feature_names])
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_xgboost <- survex::explain_survival(
  learner_xgboost, 
  data = traindatax,
  y = traindatay,
  predict_function = risk_pred,
  predict_survival_function = surv_pred,
  predict_cumulative_hazard_function = chf_pred,
  label = "xgboost",
  times = itps
)

viplot(exper_xgboost, output_type = "risk")
viplot(exper_xgboost, output_type = "survival")

pdplot(exper_xgboost, convars, output_type = "survival")
pdplot(exper_xgboost, convars, output_type = "chf")
pdplot(exper_xgboost, convars, output_type = "risk")
pdplot(exper_xgboost, catvars, output_type = "survival")
pdplot(exper_xgboost, catvars, output_type = "chf")
pdplot(exper_xgboost, catvars, output_type = "risk")


shap4one(exper_xgboost, traindatax[1,], output_type = "survival")
shap4one(exper_xgboost, traindatax[1,], output_type = "risk")

shap4all_xgboost <- survex::model_survshap(
  exper_xgboost,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_xgboost)
plot(shap4all_xgboost, geom = "beeswarm")
plot(shap4all_xgboost, geom = "profile", variable = "nodes")
plot(shap4all_xgboost, geom = "profile", variable = "grade")


sumshap_xgboost <- sumshap(
  exper_xgboost, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_xgboost$shapvipplot
sumshap_xgboost$shapplotd
sumshap_xgboost$shapplotc

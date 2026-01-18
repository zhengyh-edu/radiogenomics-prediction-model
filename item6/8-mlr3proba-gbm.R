## 9-mlr3proba-gbm.R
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


learner_gbm <- as_learner(
  po("encode", method = "treatment") %>>%
    ppl(
      "distrcompositor",
      learner = lrn(
        "surv.gbm",
        n.trees = to_tune(),
        interaction.depth = to_tune(),
        n.minobsinnode = to_tune(),
        shrinkage = to_tune()
      ),
      estimator = "kaplan",
      form = "ph"
    )
)
learner_gbm$id <- "gbm" 
learner_gbm

future::plan("multisession")

set.seed(42)
tune_gbm <- tune(
  tuner = tnr("grid_search", resolution = 3),
  task = task_train,
  learner = learner_gbm,
  resampling = rsmp("cv", folds = 5),
  measure = msr("surv.cindex"),
  terminator = trm("none")
)
tune_gbm
as.data.table(tune_gbm$archive) %>%
  as.data.frame() %>%
  select(1:5) %>%
  plotly::plot_ly(
    type = 'parcoords',
    line = list(color = ~surv.cindex, 
                colorscale = 'Jet', 
                showscale = T),
    dimensions = list(
      list(label = 'ntree', values = ~surv.gbm.n.trees),
      list(label = 'interaction.depth', values = ~surv.gbm.interaction.depth),
      list(label = 'n.minobsinnode', values = ~surv.gbm.n.minobsinnode),
      list(label = 'shrinkage', values = ~surv.gbm.shrinkage)
    )
  ) %>%
  plotly::layout(title = "GBM HPO Guided by C-Index",
                 font = list(family = "serif"))

learner_gbm$param_set$values <-
  tune_gbm$result_learner_param_vals
set.seed(42)
learner_gbm$train(task_train)

learner_gbm
learner_gbm$model$surv.gbm$model


###################################################

predtrain_gbm <- learner_gbm$predict(task_train)
predprobtrain_gbm <- predprob(
  pred = predtrain_gbm, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "gbm", 
  dataset = "train", 
  timepoints = itps
)
predtrain_gbm$score(measure_sa)
bootci_cindex(learner_gbm, traindata)
evaltrain_gbm <- eval4sa(
  predprob = predprobtrain_gbm,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "gbm",
  dataset = "train",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_gbm$plot_risk
evaltrain_gbm$auroc
evaltrain_gbm$plotroc
evaltrain_gbm$aupr
evaltrain_gbm$plotpr
evaltrain_gbm$brierscore
evaltrain_gbm$plotcalibration
evaltrain_gbm$plotdca

predtest_gbm <- learner_gbm$predict(task_test)
predprobtest_gbm <- predprob(
  pred = predtest_gbm, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "gbm", 
  dataset = "test", 
  timepoints =itps
)
predtest_gbm$score(measure_sa)
bootci_cindex(learner_gbm, testdata)
evaltest_gbm <- eval4sa(
  predprob = predprobtest_gbm,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "gbm",
  dataset = "test",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_gbm$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_gbm$plot_risk
evaltest_gbm$auroc
evaltest_gbm$plotroc
evaltest_gbm$aupr
evaltest_gbm$plotpr
evaltest_gbm$brierscore
evaltest_gbm$plotcalibration
evaltest_gbm$plotdca

save(predprobtrain_gbm,
     evaltrain_gbm,
     predprobtest_gbm,
     evaltest_gbm,
     file = ".\\mlsa\\gbm.RData")

traindata4sadata <- traindata
learner_gbm4sadata <- learner_gbm
besthp_gbm4sadata <- tune_gbm$result_learner_param_vals
save(traindata4sadata,
     learner_gbm4sadata,
     besthp_gbm4sadata,
     file = ".\\mlsashiny\\gbm.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_gbm <- learner_gbm$predict_newdata(newdata)
predprobnew_gbm <- predprob(
  pred = prednew_gbm, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "gbm", 
  dataset = "new", 
  timepoints =itps
)
prednew_gbm$score(measure_sa)
bootci_cindex(learner_gbm, newdata)
evalnew_gbm <- eval4sa(
  predprob = predprobnew_gbm,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "gbm",
  dataset = "new",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_gbm$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_gbm$plot_risk
evalnew_gbm$auroc
evalnew_gbm$plotroc
evalnew_gbm$aupr
evalnew_gbm$plotpr
evalnew_gbm$brierscore
evalnew_gbm$plotcalibration
evalnew_gbm$plotdca

#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_gbm <- survex::explain_survival(
  learner_gbm, 
  data = traindatax,
  y = traindatay,
  predict_function = risk_pred,
  predict_survival_function = surv_pred,
  predict_cumulative_hazard_function = chf_pred,
  label = "gbm",
  times = itps
)

viplot(exper_gbm, output_type = "risk")
viplot(exper_gbm, output_type = "survival")

pdplot(exper_gbm, convars, output_type = "survival")
pdplot(exper_gbm, convars, output_type = "chf")
pdplot(exper_gbm, convars, output_type = "risk")
pdplot(exper_gbm, catvars, output_type = "survival")
pdplot(exper_gbm, catvars, output_type = "chf")
pdplot(exper_gbm, catvars, output_type = "risk")


shap4one(exper_gbm, traindatax[1,], output_type = "survival")
shap4one(exper_gbm, traindatax[1,], output_type = "risk")

shap4all_gbm <- survex::model_survshap(
  exper_gbm,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_gbm)
plot(shap4all_gbm, geom = "beeswarm")
plot(shap4all_gbm, geom = "profile", variable = "nodes")
plot(shap4all_gbm, geom = "profile", variable = "grade")

sumshap_gbm <- sumshap(
  exper_gbm, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_gbm$shapvipplot
sumshap_gbm$shapplotd
sumshap_gbm$shapplotc

## 5-mlr3proba-.R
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


learner_ctree <- lrn(
  "surv.ctree",
  alpha = to_tune()),
  minbucket = to_tune()
)
learner_ctree$id <- "ctree"
learner_ctree

future::plan("multisession")

set.seed(42)
tune_ctree <- tune(
  tuner = tnr(
    "grid_search", 
    param_resolutions = c(minbucket = 5)
  ),
  task = task_train,
  learner = learner_ctree,
  resampling = rsmp("cv", folds = 5),
  measure = msr("surv.cindex"),
  terminator = trm("none")
)
tune_ctree
as.data.table(tune_ctree$archive) %>%
  as.data.frame() %>%
  select(1:3) %>%
  plotly::plot_ly(
    type = 'parcoords',
    line = list(color = ~surv.cindex, 
                colorscale = 'Jet', 
                showscale = T),
    dimensions = list(
      list(label = 'alpha', values = ~alpha),
      list(label = 'minbucket', values = ~minbucket)
    )
  ) %>%
  plotly::layout(title = "DT HPO Guided by C-Index",
                 font = list(family = "serif"))


learner_ctree$param_set$values <-
  tune_ctree$result_learner_param_vals
set.seed(42)
learner_ctree$train(task_train)
learner_ctree

learner_ctree
learner_ctree$model
plot(learner_ctree$model)

###################################################

predtrain_ctree <- learner_ctree$predict(task_train)
predprobtrain_ctree <- predprob(
  pred = predtrain_ctree, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "ctree", 
  dataset = "train", 
  timepoints = itps
)
predtrain_ctree$score(measure_sa)
bootci_cindex(learner_ctree, traindata)
evaltrain_ctree <- eval4sa(
  predprob = predprobtrain_ctree,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "ctree",
  dataset = "train",
  timepoints = itps,
  calimethod = "nne",  # quantile
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_ctree$plot_risk
evaltrain_ctree$auroc
evaltrain_ctree$plotroc
evaltrain_ctree$aupr
evaltrain_ctree$plotpr
evaltrain_ctree$brierscore
evaltrain_ctree$plotcalibration
evaltrain_ctree$plotdca

predtest_ctree <- learner_ctree$predict(task_test)
predprobtest_ctree <- predprob(
  pred = predtest_ctree, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "ctree", 
  dataset = "test", 
  timepoints =itps
)
predtest_ctree$score(measure_sa)
bootci_cindex(learner_ctree, testdata)
evaltest_ctree <- eval4sa(
  predprob = predprobtest_ctree,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "ctree",
  dataset = "test",
  timepoints = itps,
  calimethod = "nne",  # quantile
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_ctree$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_ctree$plot_risk
evaltest_ctree$auroc
evaltest_ctree$plotroc
evaltest_ctree$aupr
evaltest_ctree$plotpr
evaltest_ctree$brierscore
evaltest_ctree$plotcalibration
evaltest_ctree$plotdca

save(predprobtrain_ctree,
     evaltrain_ctree,
     predprobtest_ctree,
     evaltest_ctree,
     file = ".\\mlsa\\ctree.RData")

traindata4sadata <- traindata
learner_ctree4sadata <- learner_ctree
besthp_ctree4sadata <- tune_ctree$result_learner_param_vals
save(traindata4sadata,
     learner_ctree4sadata,
     besthp_ctree4sadata,
     file = ".\\mlsashiny\\ctree.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_ctree <- learner_ctree$predict_newdata(newdata)
predprobnew_ctree <- predprob(
  pred = prednew_ctree, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "ctree", 
  dataset = "new", 
  timepoints =itps
)
prednew_ctree$score(measure_sa)
bootci_cindex(learner_ctree, newdata)
evalnew_ctree <- eval4sa(
  predprob = predprobnew_ctree,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "ctree",
  dataset = "new",
  timepoints = itps,
  calimethod = "nne",  # quantile
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_ctree$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_ctree$plot_risk
evalnew_ctree$auroc
evalnew_ctree$plotroc
evalnew_ctree$aupr
evalnew_ctree$plotpr
evalnew_ctree$brierscore
evalnew_ctree$plotcalibration
evalnew_ctree$plotdca

#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_ctree <- survex::explain_survival(
  learner_ctree, 
  data = traindatax,
  y = traindatay,
  predict_function = risk_pred,
  predict_survival_function = surv_pred,
  predict_cumulative_hazard_function = chf_pred,
  label = "ctree",
  times = itps
)

viplot(exper_ctree, output_type = "risk")
viplot(exper_ctree, output_type = "survival")

pdplot(exper_ctree, convars, output_type = "survival")
pdplot(exper_ctree, convars, output_type = "chf")
pdplot(exper_ctree, convars, output_type = "risk")
pdplot(exper_ctree, catvars, output_type = "survival")
pdplot(exper_ctree, catvars, output_type = "chf")
pdplot(exper_ctree, catvars, output_type = "risk")


shap4one(exper_ctree, traindatax[1,], output_type = "survival")
shap4one(exper_ctree, traindatax[1,], output_type = "risk")

shap4all_ctree <- survex::model_survshap(
  exper_ctree,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_ctree)
plot(shap4all_ctree, geom = "beeswarm")
plot(shap4all_ctree, geom = "profile", variable = "nodes")
plot(shap4all_ctree, geom = "profile", variable = "grade")

sumshap_ctree <- sumshap(
  exper_ctree, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_ctree$shapvipplot
sumshap_ctree$shapplotd
sumshap_ctree$shapplotc

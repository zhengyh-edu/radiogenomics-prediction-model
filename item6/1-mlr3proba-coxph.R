## 1-mlr3proba-coxph.R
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

###################################################


learner_coxph <- lrn("surv.coxph")
learner_coxph$id <- "coxph"
learner_coxph

set.seed(42)
learner_coxph$train(task_train)
learner_coxph

learner_coxph$model
summary(learner_coxph$model)
survminer::ggforest(
  learner_coxph$model, 
  data = task_train$data()
)

###################################################

predtrain_coxph <- learner_coxph$predict(task_train)
predprobtrain_coxph <- predprob(
  pred = predtrain_coxph, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "coxph", 
  dataset = "train", 
  timepoints = itps
)
predtrain_coxph$score(measure_sa)
bootci_cindex(learner_coxph, traindata)
evaltrain_coxph <- eval4sa(
  predprob = predprobtrain_coxph,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "coxph",
  dataset = "train",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_coxph$plot_risk
evaltrain_coxph$auroc
evaltrain_coxph$plotroc
evaltrain_coxph$aupr
evaltrain_coxph$plotpr
evaltrain_coxph$brierscore
evaltrain_coxph$plotcalibration
evaltrain_coxph$plotdca

predtest_coxph <- learner_coxph$predict(task_test)
predprobtest_coxph <- predprob(
  pred = predtest_coxph, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "coxph", 
  dataset = "test", 
  timepoints =itps
)
predtest_coxph$score(measure_sa)
bootci_cindex(learner_coxph, testdata)
evaltest_coxph <- eval4sa(
  predprob = predprobtest_coxph,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "coxph",
  dataset = "test",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_coxph$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_coxph$plot_risk
evaltest_coxph$auroc
evaltest_coxph$plotroc
evaltest_coxph$aupr
evaltest_coxph$plotpr
evaltest_coxph$brierscore
evaltest_coxph$plotcalibration
evaltest_coxph$plotdca

save(predprobtrain_coxph,
     evaltrain_coxph,
     predprobtest_coxph,
     evaltest_coxph,
     file = ".\\mlsa\\coxph.RData")

traindata4sadata <- traindata
learner_coxph4sadata <- learner_coxph
save(traindata4sadata,
     learner_coxph4sadata,
     file = ".\\mlsashiny\\coxph.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_coxph <- learner_coxph$predict_newdata(newdata)
predprobnew_coxph <- predprob(
  pred = prednew_coxph, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "coxph", 
  dataset = "new", 
  timepoints =itps
)
prednew_coxph$score(measure_sa)
bootci_cindex(learner_coxph, newdata)
evalnew_coxph <- eval4sa(
  predprob = predprobnew_coxph,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "coxph",
  dataset = "new",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_coxph$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_coxph$plot_risk
evalnew_coxph$auroc
evalnew_coxph$plotroc
evalnew_coxph$aupr
evalnew_coxph$plotpr
evalnew_coxph$brierscore
evalnew_coxph$plotcalibration
evalnew_coxph$plotdca

#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_coxph <- survex::explain(
  learner_coxph, 
  data = traindatax,
  y = traindatay,
  label = "coxph",
  times = itps
)

viplot(exper_coxph, output_type = "risk")
viplot(exper_coxph, output_type = "survival")

pdplot(exper_coxph, convars, output_type = "survival")
pdplot(exper_coxph, convars, output_type = "chf")
pdplot(exper_coxph, convars, output_type = "risk")
pdplot(exper_coxph, catvars, output_type = "survival")
pdplot(exper_coxph, catvars, output_type = "chf")
pdplot(exper_coxph, catvars, output_type = "risk")


shap4one(exper_coxph, traindatax[1,], output_type = "survival")
shap4one(exper_coxph, traindatax[1,], output_type = "risk")

shap4all_coxph <- survex::model_survshap(
  exper_coxph,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_coxph)
plot(shap4all_coxph, geom = "beeswarm")
plot(shap4all_coxph, geom = "profile", variable = "nodes")
plot(shap4all_coxph, geom = "profile", variable = "grade")

sumshap_coxph <- sumshap(
  exper_coxph, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_coxph$shapvipplot
sumshap_coxph$shapplotd
sumshap_coxph$shapplotc

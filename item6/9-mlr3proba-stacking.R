## 10-mlr3proba-stacking.R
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


# level-1
learner_ctree <- lrn(
  "surv.ctree", 
  alpha = 0.05, 
  minbucket = 15
)
baselearner_ctree <- po(
  "learner_cv", 
  learner = learner_ctree,
  resampling.folds = 3, 
  id = "ctree"
)

learner_rsf <- lrn(
  "surv.rfsrc",
  ntree = 200,
  mtry = 3,
  nodesize = 15
)
baselearner_rsf <- po(
  "learner_cv",
  learner = learner_rsf,
  resampling.folds = 3,
  id = "rsf"
)

# level-2
learner_lasso <- as_learner(
  po("encode", method = "treatment") %>>%

    lrn(
      "surv.cv_glmnet",
      type.measure = "C",
      alpha = 1
    )
)
learner_lasso$id <- "lasso"
learner_lasso

ppl_stack <- gunion(
  list(baselearner_ctree, 
       baselearner_rsf,
       po("nop"))
) %>>% 
  po("featureunion") %>>%
  po(
    "select", 
    selector = selector_name(
      c(
        task_train$feature_names, 
        "ctree.crank",
        "rsf.crank"
      )
    )
  ) %>>% 
  po("learner", learner_lasso)
ppl_stack$plot(horizontal = TRUE)

learner_stack <- as_learner(ppl_stack)
learner_stack$id <- "stacking"

set.seed(42)
learner_stack$train(task_train)

###################################################

predtrain_stack <- learner_stack$predict(task_train)
predprobtrain_stack <- predprob(
  pred = predtrain_stack, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "stack", 
  dataset = "train", 
  timepoints = itps
)
predtrain_stack$score(measure_sa)
bootci_cindex(learner_stack, traindata)
evaltrain_stack <- eval4sa(
  predprob = predprobtrain_stack,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "stack",
  dataset = "train",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_stack$plot_risk
evaltrain_stack$auroc
evaltrain_stack$plotroc
evaltrain_stack$aupr
evaltrain_stack$plotpr
evaltrain_stack$brierscore
evaltrain_stack$plotcalibration
evaltrain_stack$plotdca

predtest_stack <- learner_stack$predict(task_test)
predprobtest_stack <- predprob(
  pred = predtest_stack, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "stack", 
  dataset = "test", 
  timepoints =itps
)
predtest_stack$score(measure_sa)
bootci_cindex(learner_stack, testdata)
evaltest_stack <- eval4sa(
  predprob = predprobtest_stack,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "stack",
  dataset = "test",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_stack$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_stack$plot_risk
evaltest_stack$auroc
evaltest_stack$plotroc
evaltest_stack$aupr
evaltest_stack$plotpr
evaltest_stack$brierscore
evaltest_stack$plotcalibration
evaltest_stack$plotdca

save(predprobtrain_stack,
     evaltrain_stack,
     predprobtest_stack,
     evaltest_stack,
     file = ".\\mlsa\\stack.RData")

traindata4sadata <- traindata
learner_stack4sadata <- learner_stack
save(traindata4sadata,
     learner_stack4sadata,
     file = ".\\mlsashiny\\stack.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_stack <- learner_stack$predict_newdata(newdata)
predprobnew_stack <- predprob(
  pred = prednew_stack, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "stack", 
  dataset = "new", 
  timepoints =itps
)
prednew_stack$score(measure_sa)
bootci_cindex(learner_stack, newdata)
evalnew_stack <- eval4sa(
  predprob = predprobnew_stack,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "stack",
  dataset = "new",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_stack$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_stack$plot_risk
evalnew_stack$auroc
evalnew_stack$plotroc
evalnew_stack$aupr
evalnew_stack$plotpr
evalnew_stack$brierscore
evalnew_stack$plotcalibration
evalnew_stack$plotdca


#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_stack <- survex::explain_survival(
  learner_stack, 
  data = traindatax,
  y = traindatay,
  predict_function = risk_pred,
  predict_survival_function = surv_pred,
  predict_cumulative_hazard_function = chf_pred,
  label = "stack",
  times = itps
)

viplot(exper_stack, output_type = "risk")
viplot(exper_stack, output_type = "survival")

pdplot(exper_stack, convars, output_type = "survival")
pdplot(exper_stack, convars, output_type = "chf")
pdplot(exper_stack, convars, output_type = "risk")
pdplot(exper_stack, catvars, output_type = "survival")
pdplot(exper_stack, catvars, output_type = "chf")
pdplot(exper_stack, catvars, output_type = "risk")


shap4one(exper_stack, traindatax[1,], output_type = "survival")
shap4one(exper_stack, traindatax[1,], output_type = "risk")

shap4all_stack <- survex::model_survshap(
  exper_stack,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_stack)
plot(shap4all_stack, geom = "beeswarm")
plot(shap4all_stack, geom = "profile", variable = "nodes")
plot(shap4all_stack, geom = "profile", variable = "grade")

sumshap_stack <- sumshap(
  exper_stack, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_stack$shapvipplot
sumshap_stack$shapplotd
sumshap_stack$shapplotc

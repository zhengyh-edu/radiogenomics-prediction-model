## 6-mlr3proba-.R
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

learner_rsf <- lrn(
  "surv.rfsrc",
  ntree = to_tune(),
  mtry = to_tune(),
  nodesize = to_tune()
)
learner_rsf$id <- "rsf"
learner_rsf

future::plan("multisession")

set.seed(42)
tune_rsf <- tune(
  tuner = tnr(
    "grid_search", 
    resolution = 3
  ),
  task = task_train,
  learner = learner_rsf,
  resampling = rsmp("cv", folds = 5),
  measure = msr("surv.cindex"),
  terminator = trm("none")
)
tune_rsf

as.data.table(tune_rsf$archive) %>%
  as.data.frame() %>%
  select(1:4) %>%
  plotly::plot_ly(
    type = 'parcoords',
    line = list(color = ~surv.cindex, 
                colorscale = 'Jet', 
                showscale = T),
    dimensions = list(
      list(label = 'ntree', values = ~ntree),
      list(label = 'mtry', values = ~mtry),
      list(label = 'nodesize', values = ~nodesize)
    )
  ) %>%
  plotly::layout(title = "RSF HPO Guided by C-Index",
                 font = list(family = "serif"))


learner_rsf$param_set$values <-
  tune_rsf$result_learner_param_vals
set.seed(42)
learner_rsf$train(task_train)
learner_rsf

learner_rsf
learner_rsf$model

###################################################

predtrain_rsf <- learner_rsf$predict(task_train)
predprobtrain_rsf <- predprob(
  pred = predtrain_rsf, 
  data4pred = traindata, 
  Time = "rfstime",
  Statu = "status",
  model = "rsf", 
  dataset = "train", 
  timepoints = itps
)
predtrain_rsf$score(measure_sa)
bootci_cindex(learner_rsf, traindata)
evaltrain_rsf <- eval4sa(
  predprob = predprobtrain_rsf,
  data4pred = traindata,
  Time = "rfstime",
  Statu = "status",
  model = "rsf",
  dataset = "train",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = 3, 
  groupcut = NULL, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltrain_rsf$plot_risk
evaltrain_rsf$auroc
evaltrain_rsf$plotroc
evaltrain_rsf$aupr
evaltrain_rsf$plotpr
evaltrain_rsf$brierscore
evaltrain_rsf$plotcalibration
evaltrain_rsf$plotdca

predtest_rsf <- learner_rsf$predict(task_test)
predprobtest_rsf <- predprob(
  pred = predtest_rsf, 
  data4pred = testdata, 
  Time = "rfstime",
  Statu = "status",
  model = "rsf", 
  dataset = "test", 
  timepoints =itps
)
predtest_rsf$score(measure_sa)
bootci_cindex(learner_rsf, testdata)
evaltest_rsf <- eval4sa(
  predprob = predprobtest_rsf,
  data4pred = testdata,
  Time = "rfstime",
  Statu = "status",
  model = "rsf",
  dataset = "test",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_rsf$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evaltest_rsf$plot_risk
evaltest_rsf$auroc
evaltest_rsf$plotroc
evaltest_rsf$aupr
evaltest_rsf$plotpr
evaltest_rsf$brierscore
evaltest_rsf$plotcalibration
evaltest_rsf$plotdca

save(predprobtrain_rsf,
     evaltrain_rsf,
     predprobtest_rsf,
     evaltest_rsf,
     file = ".\\mlsa\\rsf.RData")

traindata4sadata <- traindata
learner_rsf4sadata <- learner_rsf
besthp_rsf4sadata <- tune_rsf$result_learner_param_vals
save(traindata4sadata,
     learner_rsf4sadata,
     besthp_rsf4sadata,
     file = ".\\mlsashiny\\rsf.RData")

#############################################

for(i in c(3, 5, 9)){
  newdata[[i]] <- factor(newdata[[i]])
}
newdata$pid <- NULL
newdata <- newdata %>%
  # na.omit() %>%
  filter(rfstime > 0)
skimr::skim(newdata)

prednew_rsf <- learner_rsf$predict_newdata(newdata)
predprobnew_rsf <- predprob(
  pred = prednew_rsf, 
  data4pred = newdata, 
  Time = "rfstime",
  Statu = "status",
  model = "rsf", 
  dataset = "new", 
  timepoints =itps
)
prednew_rsf$score(measure_sa)
bootci_cindex(learner_rsf, newdata)
evalnew_rsf <- eval4sa(
  predprob = predprobnew_rsf,
  data4pred = newdata,
  Time = "rfstime",
  Statu = "status",
  model = "rsf",
  dataset = "new",
  timepoints = itps,
  calimethod = "quantile",  # nne
  q4quantile = 5,
  groupno = NULL, 
  groupcut = evaltrain_rsf$groupcut, 
  groupname = c("L", "M", "H"), 
  color4times = c("red", "blue", "green")
)
evalnew_rsf$plot_risk
evalnew_rsf$auroc
evalnew_rsf$plotroc
evalnew_rsf$aupr
evalnew_rsf$plotpr
evalnew_rsf$brierscore
evalnew_rsf$plotcalibration
evalnew_rsf$plotdca

#############################################

traindatax <- traindata[, task_train$feature_names]
catvars <- 
  colnames(traindatax)[sapply(traindatax, is.factor)]
convars <- setdiff(colnames(traindatax), catvars)
traindatay <- survival::Surv(
  time = traindata$rfstime, 
  event = traindata$status
)

exper_rsf <- survex::explain(
  learner_rsf$model, 
  data = traindatax,
  y = traindatay,
  times = itps
)

viplot(exper_rsf, output_type = "risk")
viplot(exper_rsf, output_type = "survival")

pdplot(exper_rsf, convars, output_type = "survival")
pdplot(exper_rsf, convars, output_type = "chf")
pdplot(exper_rsf, convars, output_type = "risk")
pdplot(exper_rsf, catvars, output_type = "survival")
pdplot(exper_rsf, catvars, output_type = "chf")
pdplot(exper_rsf, catvars, output_type = "risk")


shap4one(exper_rsf, traindatax[1,], output_type = "survival")
shap4one(exper_rsf, traindatax[1,], output_type = "risk")

shap4all_rsf <- survex::model_survshap(
  exper_rsf,
  new_observation = traindatax,
  y_true = traindatay,
  N = 100,
  calculation_method = "kernelshap",
  aggregation_method = "integral",
  output_type = "risk"
)
plot(shap4all_rsf)
plot(shap4all_rsf, geom = "beeswarm")
plot(shap4all_rsf, geom = "profile", variable = "nodes")
plot(shap4all_rsf, geom = "profile", variable = "grade")

bind_rows(shap4all_rsf$aggregate) %>%
  mutate(id = 1:nrow(traindata)) %>%
  pivot_longer(cols = -ncol(.)) %>%
  group_by(name) %>%
  summarise(vip = mean(abs(value))) %>%
  ungroup() %>%
  arrange(vip) %>%
  mutate(name = forcats::as_factor(name)) %>%
  ggplot(aes(x = vip, y = name)) +
  geom_col(fill = "lightblue") +
  labs(x = "Average |aggregated SurvSHAP(t)| value",
       y = "variable") +
  theme_minimal()

bind_rows(lapply(shap4all_rsf$result, 
                 function(x) rownames_to_column(x, "Time"))) %>%
  mutate(id = rep(1:nrow(traindata), each = 3)) %>%
  pivot_longer(cols = -c(1, ncol(.))) %>%
  group_by(Time, name) %>%
  summarise(vip = mean(abs(value))) %>%
  ungroup() %>%
  mutate(Time = as.numeric(str_sub(Time, start = 3))) %>%
  ggplot(aes(x = Time, y = vip, color = name)) +
  geom_line() +
  labs(x = "time",
       y = "Average |SurvSHAP(t)| value",
       color = "variable") +
  theme_minimal()

sumshap_rsf <- sumshap(
  exper_rsf, 
  traindatax, 
  catvars, 
  convars, 
  sampleN=200
)
sumshap_rsf$shapvipplot
sumshap_rsf$shapplotd
sumshap_rsf$shapplotc

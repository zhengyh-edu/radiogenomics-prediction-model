## 11-.R
## GitHub-ready script (no file IO)
## Expected objects:
## - train_df, test_df (required)
## - external_df (optional)

library(tidyverse)

lapply(evalfiles, load, .GlobalEnv)

nmodels <- 9
cols4model <- rainbow(nmodels)

#############################################################
#############################################################
#############################################################

trainauroc_all <- bind_rows(
  lapply(list(evaltrain_coxph, evaltrain_ctree, 
              evaltrain_gbm, evaltrain_lasso, 
              evaltrain_ridge, evaltrain_enet, 
               evaltrain_rsf,
              evaltrain_xgboost, evaltrain_stack), 
         "[[", 
         "auroc")
)
trainauroc_all

trainauroc_min <- trainauroc_all %>%
  group_by(Time) %>%
  slice_min(AUROC, n = 1)
trainauroc_max <- trainauroc_all %>%
  group_by(Time) %>%
  slice_max(AUROC, n = 1)

trainauroc_all %>%
  mutate(Time = forcats::as_factor(Time)) %>%
  mutate(Model = forcats::as_factor(Model)) %>%
  ggplot(aes(x = Time, y = AUROC, color = Model)) +
  geom_point() +
  geom_line(aes(group = Model)) +
  ggrepel::geom_text_repel(trainauroc_max,
                           mapping = aes(label = Model),
                           nudge_y = 0.05,
                           show.legend = F) +
  ggrepel::geom_text_repel(trainauroc_min,
                           mapping = aes(label = Model),
                           nudge_y = -0.05,
                           show.legend = F) +
  scale_color_manual(values = c(cols4model)) +
  labs(x = "Time") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(family = "serif"))

#############################

trainaupr_all <- bind_rows(
  lapply(list(evaltrain_coxph, evaltrain_ctree, 
              evaltrain_gbm, evaltrain_lasso, 
              evaltrain_ridge, evaltrain_enet, 
              evaltrain_nn, evaltrain_rsf,
              evaltrain_xgboost, evaltrain_stack), 
         "[[", 
         "aupr")
)
trainaupr_all

trainaupr_min <- trainaupr_all %>%
  group_by(Time) %>%
  slice_min(AUPR, n = 1)
trainaupr_max <- trainaupr_all %>%
  group_by(Time) %>%
  slice_max(AUPR, n = 1)

trainaupr_all %>%
  mutate(Time = forcats::as_factor(Time)) %>%
  mutate(Model = forcats::as_factor(Model)) %>%
  ggplot(aes(x = Time, y = AUPR, color = Model)) +
  geom_point() +
  geom_line(aes(group = Model)) +
  ggrepel::geom_text_repel(trainaupr_max,
                           mapping = aes(label = Model),
                           nudge_y = 0.05,
                           show.legend = F) +
  ggrepel::geom_text_repel(trainaupr_min,
                           mapping = aes(label = Model),
                           nudge_y = -0.05,
                           show.legend = F) +
  scale_color_manual(values = c(cols4model)) +
  labs(x = "Time") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(family = "serif"))

#############################

trainbs_all <- bind_rows(
  lapply(list(evaltrain_coxph, evaltrain_ctree, 
              evaltrain_gbm, evaltrain_lasso, 
              evaltrain_ridge, evaltrain_enet, 
              evaltrain_nn, evaltrain_rsf,
              evaltrain_xgboost, evaltrain_stack), 
         "[[", 
         "brierscore")
)
trainbs_all

trainbs_min <- trainbs_all %>%
  group_by(Time) %>%
  slice_min(Brier, n = 1)
trainbs_max <- trainbs_all %>%
  group_by(Time) %>%
  slice_max(Brier, n = 1)

trainbs_all %>%
  mutate(Time = forcats::as_factor(Time)) %>%
  mutate(Model = forcats::as_factor(Model)) %>%
  ggplot(aes(x = Time, y = Brier, color = Model)) +
  geom_point() +
  geom_line(aes(group = Model)) +
  ggrepel::geom_text_repel(trainbs_max,
                           mapping = aes(label = Model),
                           nudge_y = 0.05,
                           show.legend = F) +
  ggrepel::geom_text_repel(trainbs_min,
                           mapping = aes(label = Model),
                           nudge_y = -0.05,
                           show.legend = F) +
  scale_color_manual(values = c(cols4model)) +
  labs(x = "Time") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(family = "serif"))


##################################

trainroc_all <- bind_rows(
  lapply(list(evaltrain_coxph, evaltrain_ctree, 
              evaltrain_gbm, evaltrain_lasso, 
              evaltrain_ridge, evaltrain_enet, 
              evaltrain_nn, evaltrain_rsf,
              evaltrain_xgboost, evaltrain_stack), 
         "[[", 
         "dataroc")
)
trainroc_all %>%
  filter(Time == "t=1825") %>%
  mutate(Label = paste0(Model, ", ", Label)) %>%
  ggplot(aes(x = FP,
             y = Sensitivity, 
             color = forcats::as_factor(Label))) +
  geom_path(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(expand = c(0,0)) +
  scale_y_continuous(expand = c(0,0)) +
  scale_color_manual(values = c(cols4model)) +
  labs(color = "", x = "1 - Specificity", y = "Sensitivity") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.justification = c(1,0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid = element_blank(),
        text = element_text(family = "serif"))

##################################

trainpr_all <- bind_rows(
  lapply(list(evaltrain_coxph, evaltrain_ctree, 
              evaltrain_gbm, evaltrain_lasso, 
              evaltrain_ridge, evaltrain_enet, 
              evaltrain_nn, evaltrain_rsf,
              evaltrain_xgboost, evaltrain_stack), 
         "[[", 
         "datapr")
)
trainpr_all %>%
  filter(Time == "t=1825") %>%
  mutate(Label = paste0(Model, ", ", Label)) %>%
  ggplot(aes(x = Recall,
             y = Precision, 
             color = forcats::as_factor(Label))) +
  geom_path(linewidth = 1) +
  geom_abline(slope = -1, intercept = 1) +
  scale_x_continuous(expand = c(0,0), limits = c(0,1)) +
  scale_y_continuous(expand = c(0,0), limits = c(0,1)) +
  scale_color_manual(values = c(cols4model)) +
  labs(color = "", x = "Recall", y = "Precision") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.justification = c(0,0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid = element_blank(),
        text = element_text(family = "serif"))


###################################

traincali_all <- bind_rows(
  lapply(list(evaltrain_coxph, evaltrain_ctree, 
              evaltrain_gbm, evaltrain_lasso, 
              evaltrain_ridge, evaltrain_enet, 
              evaltrain_nn, evaltrain_rsf,
              evaltrain_xgboost, evaltrain_stack), 
         "[[", 
         "datacalibration")
)
traincali_all %>%
  filter(Time == "t=1825") %>%
  mutate(Label = paste0(Model, ", ", Label)) %>%
  ggplot(aes(x = Pred, y = Obs, color = forcats::as_factor(Label))) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(expand = c(0,0),
                     limits = c(0, 1),
                     breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(expand = c(0,0),
                     limits = c(0, 1),
                     breaks = seq(0, 1, by = 0.2)) +
  scale_color_manual(values = c(cols4model)) +
  labs(color = "", 
       x = "Predicted risk", 
       y = "Estimated actual risk") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.justification = c(1,0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid = element_blank(),
        text = element_text(family = "serif"))


#################################

predprobtrain_all <- bind_rows(
  predprobtrain_coxph, 
  predprobtrain_ctree, 
  predprobtrain_gbm, 
  predprobtrain_lasso, 
  predprobtrain_ridge, 
  predprobtrain_enet, 
  predprobtrain_nn, 
  predprobtrain_rsf,
  predprobtrain_xgboost,
  predprobtrain_stack
)
predprobtrain_all

predprobtrain_all %>%
  select(`1825`, time, status, model) %>%
  mutate(id = rep(1:nrow(predprobtrain_coxph), nmodels),
         `1825` = 1 - `1825`) %>%
  pivot_wider(names_from = model, values_from = `1825`) %>%
  select(-id) %>%
  dcurves::dca(
    survival::Surv(time, status) ~ ., 
    data = .,
    time = 1825,
    thresholds = 0:100 / 100
  ) %>%
  plot(smooth = T, span = 0.5) +
  scale_color_manual(values = c("black", "grey", cols4model)) +
  labs(title = "DCA on traindata") +
  theme(panel.grid = element_blank(), 
        legend.position = "inside",
        legend.justification = c(1,1),
        legend.background = element_blank(),
        legend.key = element_blank(), 
        text = element_text(family = "serif"))

#############################################################
#############################################################
#############################################################

testauroc_all <- bind_rows(
  lapply(list(evaltest_coxph, evaltest_ctree, 
              evaltest_gbm, evaltest_lasso, 
              evaltest_ridge, evaltest_enet, 
              evaltest_nn, evaltest_rsf,
              evaltest_xgboost, evaltest_stack), 
         "[[", 
         "auroc")
)
testauroc_all

testauroc_min <- testauroc_all %>%
  group_by(Time) %>%
  slice_min(AUROC, n = 1)
testauroc_max <- testauroc_all %>%
  group_by(Time) %>%
  slice_max(AUROC, n = 1)

testauroc_all %>%
  mutate(Time = forcats::as_factor(Time)) %>%
  mutate(Model = forcats::as_factor(Model)) %>%
  ggplot(aes(x = Time, y = AUROC, color = Model)) +
  geom_point() +
  geom_line(aes(group = Model)) +
  ggrepel::geom_text_repel(testauroc_max,
                           mapping = aes(label = Model),
                           nudge_y = 0.05,
                           show.legend = F) +
  ggrepel::geom_text_repel(testauroc_min,
                           mapping = aes(label = Model),
                           nudge_y = -0.05,
                           show.legend = F) +
  scale_color_manual(values = c(cols4model)) +
  labs(x = "Time") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(family = "serif"))

#############################

testaupr_all <- bind_rows(
  lapply(list(evaltest_coxph, evaltest_ctree, 
              evaltest_gbm, evaltest_lasso, 
              evaltest_ridge, evaltest_enet, 
              evaltest_nn, evaltest_rsf,
              evaltest_xgboost, evaltest_stack), 
         "[[", 
         "aupr")
)
testaupr_all

testaupr_min <- testaupr_all %>%
  group_by(Time) %>%
  slice_min(AUPR, n = 1)
testaupr_max <- testaupr_all %>%
  group_by(Time) %>%
  slice_max(AUPR, n = 1)

testaupr_all %>%
  mutate(Time = forcats::as_factor(Time)) %>%
  mutate(Model = forcats::as_factor(Model)) %>%
  ggplot(aes(x = Time, y = AUPR, color = Model)) +
  geom_point() +
  geom_line(aes(group = Model)) +
  ggrepel::geom_text_repel(testaupr_max,
                           mapping = aes(label = Model),
                           nudge_y = 0.05,
                           show.legend = F) +
  ggrepel::geom_text_repel(testaupr_min,
                           mapping = aes(label = Model),
                           nudge_y = -0.05,
                           show.legend = F) +
  scale_color_manual(values = c(cols4model)) +
  labs(x = "Time") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(family = "serif"))

#############################

testbs_all <- bind_rows(
  lapply(list(evaltest_coxph, evaltest_ctree, 
              evaltest_gbm, evaltest_lasso, 
              evaltest_ridge, evaltest_enet, 
              evaltest_nn, evaltest_rsf,
              evaltest_xgboost, evaltest_stack), 
         "[[", 
         "brierscore")
)
testbs_all

testbs_min <- testbs_all %>%
  group_by(Time) %>%
  slice_min(Brier, n = 1)
testbs_max <- testbs_all %>%
  group_by(Time) %>%
  slice_max(Brier, n = 1)

testbs_all %>%
  mutate(Time = forcats::as_factor(Time)) %>%
  mutate(Model = forcats::as_factor(Model)) %>%
  ggplot(aes(x = Time, y = Brier, color = Model)) +
  geom_point() +
  geom_line(aes(group = Model)) +
  ggrepel::geom_text_repel(testbs_max,
                           mapping = aes(label = Model),
                           nudge_y = 0.05,
                           show.legend = F) +
  ggrepel::geom_text_repel(testbs_min,
                           mapping = aes(label = Model),
                           nudge_y = -0.05,
                           show.legend = F) +
  scale_color_manual(values = c(cols4model)) +
  labs(x = "Time") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(family = "serif"))


##################################

testroc_all <- bind_rows(
  lapply(list(evaltest_coxph, evaltest_ctree, 
              evaltest_gbm, evaltest_lasso, 
              evaltest_ridge, evaltest_enet, 
              evaltest_nn, evaltest_rsf,
              evaltest_xgboost, evaltest_stack), 
         "[[", 
         "dataroc")
)
testroc_all %>%
  filter(Time == "t=1825") %>%
  mutate(Label = paste0(Model, ", ", Label)) %>%
  ggplot(aes(x = FP,
             y = Sensitivity, 
             color = forcats::as_factor(Label))) +
  geom_path(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(expand = c(0,0)) +
  scale_y_continuous(expand = c(0,0)) +
  scale_color_manual(values = c(cols4model)) +
  labs(color = "", x = "1 - Specificity", y = "Sensitivity") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.justification = c(1,0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid = element_blank(),
        text = element_text(family = "serif"))

##################################

testpr_all <- bind_rows(
  lapply(list(evaltest_coxph, evaltest_ctree, 
              evaltest_gbm, evaltest_lasso, 
              evaltest_ridge, evaltest_enet, 
              evaltest_nn, evaltest_rsf,
              evaltest_xgboost, evaltest_stack), 
         "[[", 
         "datapr")
)
testpr_all %>%
  filter(Time == "t=1825") %>%
  mutate(Label = paste0(Model, ", ", Label)) %>%
  ggplot(aes(x = Recall,
             y = Precision, 
             color = forcats::as_factor(Label))) +
  geom_path(linewidth = 1) +
  geom_abline(slope = -1, intercept = 1) +
  scale_x_continuous(expand = c(0,0), limits = c(0,1)) +
  scale_y_continuous(expand = c(0,0), limits = c(0,1)) +
  scale_color_manual(values = c(cols4model)) +
  labs(color = "", x = "Recall", y = "Precision") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.justification = c(0,0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid = element_blank(),
        text = element_text(family = "serif"))


###################################

testcali_all <- bind_rows(
  lapply(list(evaltest_coxph, evaltest_ctree, 
              evaltest_gbm, evaltest_lasso, 
              evaltest_ridge, evaltest_enet, 
              evaltest_nn, evaltest_rsf,
              evaltest_xgboost, evaltest_stack), 
         "[[", 
         "datacalibration")
)
testcali_all %>%
  filter(Time == "t=1825") %>%
  mutate(Label = paste0(Model, ", ", Label)) %>%
  ggplot(aes(x = Pred, y = Obs, color = forcats::as_factor(Label))) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(expand = c(0,0),
                     limits = c(0, 1),
                     breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(expand = c(0,0),
                     limits = c(0, 1),
                     breaks = seq(0, 1, by = 0.2)) +
  scale_color_manual(values = c(cols4model)) +
  labs(color = "", 
       x = "Predicted risk", 
       y = "Estimated actual risk") +
  theme_bw() +
  theme(legend.position = "inside",
        legend.justification = c(1,0),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid = element_blank(),
        text = element_text(family = "serif"))


#################################

predprobtest_all <- bind_rows(
  predprobtest_coxph, 
  predprobtest_ctree, 
  predprobtest_gbm, 
  predprobtest_lasso, 
  predprobtest_ridge, 
  predprobtest_enet, 
  predprobtest_nn, 
  predprobtest_rsf,
  predprobtest_xgboost,
  predprobtest_stack
)
predprobtest_all

predprobtest_all %>%
  select(`1825`, time, status, model) %>%
  mutate(id = rep(1:nrow(predprobtest_coxph), nmodels),
         `1825` = 1 - `1825`) %>%
  pivot_wider(names_from = model, values_from = `1825`) %>%
  select(-id) %>%
  dcurves::dca(
    survival::Surv(time, status) ~ ., 
    data = .,
    time = 1825,
    thresholds = 0:100 / 100
  ) %>%
  plot(smooth = T, span = 0.5) +
  scale_color_manual(values = c("black", "grey", cols4model)) +
  labs(title = "DCA on testdata") +
  theme(panel.grid = element_blank(), 
        legend.position = "inside",
        legend.justification = c(1,1),
        legend.background = element_blank(),
        legend.key = element_blank(), 
        text = element_text(family = "serif"))

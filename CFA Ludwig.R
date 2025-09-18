# ------------------------------------------------------------
# Longitudinal CFA/SEM for "CH_R123+GameRecord_Combined_231221_v5_cleaned_LC.csv"
# RStudio: 2025.05.0+496
# By Lee Cheuk Man Gerard
# Date: 15th September, 2025
# ------------------------------------------------------------

# Divert output to a file named "Gerard_CFA_Output.txt"
#sink("Gerard_CFA_Output_Ver_Ludwig_250915.txt")

knitr::opts_chunk$set(echo = FALSE)
options(knitr.kable.NA = '')

library(knitr)
library(dplyr)
library(foreign)
library(broom)
library(psych)
library(lavaan)
library(semTools)
library(semPlot)
library(DiagrammeR)
library(seminr)

options(width=150, digits = 3, scipen = 999)

elderlywbr1r2r3<- read.csv("CH_R123+GameRecord_Combined_231221_v5_cleaned_LC.csv")
data_used <- elderlywbr1r2r3

measurements <- constructs(
  # composite("R1AD8", multi_items("R1AD8_", 1:8), weights = mode_B),
  composite("R2TTF", multi_items("R2TaskTechnologyFit", 1:3)),
  composite("R2SubjectiveCognitiveImprovement", multi_items("R2SubjectiveCognitiveImprovement", 1:4)),
  composite("R3SubjectiveCognitiveImprovement", multi_items("R3SubjectiveCognitiveImprovement", 1:4)),
  composite("R2IntellectualExperience", multi_items("R2IntellectualExperience", 1:5)),
  composite("R2NostalgicExperience", multi_items("R2NostalgicExperience", 1:5)),
  composite("R2SensoryExperience", multi_items("R2SensoryExperience", 1:5)),
  composite("R2BehavioralExperience", multi_items("R2BehavioralExperience", 1:5)),
  composite("R2AffectiveExperience", multi_items("R2AffectiveExperience", 1:5)),
  composite("R2SocialExperience", multi_items("R2SocialExperience", 1:5)),
  composite("R2IndividualHealthStyleTechnologyFit", multi_items("R2IndividualHealthStyleTechnologyFitCompatibility", 1:4)),
  composite("R2PsychologicalWellBeing", multi_items("R2PsychologicalWellBeing", 1:7)),
  composite("R2ActualUsage", multi_items("R2ActualUsage", 1:4)),
  composite("R2mHealthAppsAdoptionIntention", multi_items("R2mHealthAppsAdoptionIntention", 1:4)),
  composite("R3PsychologicalWellBeing", multi_items("R3PsychologicalWellBeing", 1:7)),
  composite("R3ActualUsage", multi_items("R3ActualUsage", 1:4)),
  composite("R3MarkerVariable", multi_items("R3MarkerVariable", 1:3))
  
  # interaction_term(iv = "R2ActualUsage", moderator = "R1AD8", method = two_stage)
)

structure <- relationships(
  
  paths(from = c("R2IntellectualExperience", "R2NostalgicExperience", "R2SensoryExperience", "R2BehavioralExperience",
                 "R2AffectiveExperience", "R2SocialExperience"), 
        to = c("R2TTF","R2IndividualHealthStyleTechnologyFit", "R2mHealthAppsAdoptionIntention","R2ActualUsage")),
  paths(from = c("R2TTF"), to = c("R2mHealthAppsAdoptionIntention", "R2ActualUsage",
                                  "R2SubjectiveCognitiveImprovement")),
  paths(from = c("R2IndividualHealthStyleTechnologyFit", "R2SubjectiveCognitiveImprovement"), to = "R2mHealthAppsAdoptionIntention"),
  paths(from = c("R2IndividualHealthStyleTechnologyFit", "R2mHealthAppsAdoptionIntention"), to = "R3ActualUsage"),
  paths(from = c("R2ActualUsage"), to = c("R2PsychologicalWellBeing", "R2SubjectiveCognitiveImprovement",
                                          "R3SubjectiveCognitiveImprovement")),
  paths(from = c("R2ActualUsage", "R2SubjectiveCognitiveImprovement"), to = c("R3ActualUsage")),
  paths(from = c("R2PsychologicalWellBeing"), to = c("R3PsychologicalWellBeing", "R3ActualUsage")),
  paths(from = c("R3ActualUsage", "R3MarkerVariable"), to = c("R3PsychologicalWellBeing", "R3SubjectiveCognitiveImprovement"))
  
)

pls_model <- estimate_pls(data = data_used, 
                          measurement_model = measurements, 
                          structural_model = structure)

summary(pls_model, alpha = 0.10)

summary_pls_model <- summary(pls_model)


boot_pls_model <- bootstrap_model(seminr_model = pls_model,
                                  nboot = 2000)

summary_boot_pls_model <- summary(boot_pls_model)

summary_boot_pls_model$bootstrapped_paths %>% 
  kable(digits = 3, caption = "Paths Coefficients")

summary_boot_pls_model$bootstrapped_total_paths  %>% 
  kable(digits = 3, caption = "Total Effect") 

summary_pls_model$paths %>% 
  kable(digits = 3, caption = "R-Squares") 

summary_pls_model$fSquare %>% 
  kable(digits = 3, caption = "Effect Size") 

summary_pls_model$reliability  %>% 
  kable(digits = 3, caption = "Reliability")

summary_pls_model$validity$htmt %>% 
  kable(digits = 3, caption = "HTMT")

summary_pls_model$validity$fl_criteria %>% 
  kable(digits = 3, caption = "Fornell-Larcker Criteria")

summary_pls_model$vif_antecedents

predict_pls_model <- predict_pls(
  model = pls_model,
  technique = predict_DA,
  noFolds = 10,
  reps = 10)

summary_predict_pls_model <- summary(predict_pls_model) 

pls_oos <- summary_predict_pls_model$PLS_out_of_sample
row.names(pls_oos) <- c("PLS_RMSE", "PLS_MAE")
lm_oos <- summary_predict_pls_model$LM_out_of_sample
row.names(lm_oos) <- c("LM_RMSE", "LM_MAE")
diff_oos <- summary_predict_pls_model$PLS_out_of_sample - summary_predict_pls_model$LM_out_of_sample
row.names(diff_oos) <- c("DIFF_RMSE", "DIFF_MAE")
rbind(pls_oos, lm_oos, diff_oos) %>%
  t() %>% 
  kable(digits = 3, caption = "PLSpredict")

plot(pls_model, title = "Elderly Wellbing 2 Waves", structure_only = TRUE)
save_plot("Elderly Wellbeing 2 Waves Structural Model.pdf")

cfa_model <- estimate_cfa(data = data_used, as.reflective(measurements))
summary_cfa_model <- summary(cfa_model)
summary_cfa_model 

semTools::htmt(summary_cfa_model$meta$syntax, data = data_used)

cbsem_model <- estimate_cbsem(data = data_used, as.reflective(measurements), structure)
summary_cbsem_model <- summary(cbsem_model)
summary_cbsem_model

summary_cbsem_model$paths$coefficients %>% kable(digits = 3, caption = "CB R-Square")

summary_cbsem_model$paths$significance %>% kable(digits = 3, caption = "CB Paths Sig.")

summary_cbsem_model$quality$fit$curated$ordinary %>% kable(digits = 3, caption = "Fit Index Ordinary") 

summary_cbsem_model$quality$reliability %>% knitr::kable(digits = 3)

summary_cbsem_model$quality$antecedent_vifs %>% knitr::kable(digits = 3)

summary_cbsem_model$loadings$significance %>% knitr::kable(digits = 3)

summary_cbsem_model$descriptives$correlations$constructs %>% knitr::kable(digits = 3)

use_data_set <- data_used
sem_model_used <- summary_cbsem_model$meta$syntax
fit_sem_MLR <- sem(sem_model_used, data=use_data_set, estimator="MLR") 
summary(fit_sem_MLR, standardized=TRUE, fit.measures=TRUE, rsquare = TRUE)

#library(cSEM)
#cSEM_model <- summary_cbsem_model$meta$syntax
#res <- csem(.data = data_used, .model = cSEM_model)
#res$Information$Model

# Stop diverting output and return to the console
# sink()
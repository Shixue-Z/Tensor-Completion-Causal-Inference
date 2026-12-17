

# setwd("/Users/zhangshixue/Library/CloudStorage/Dropbox/Mac (3)/Desktop/Tensor Data")

###########################
# COVID LOG-LINEAR MODELS #
###########################

library("tidyverse")
library("MASS")

############################################
# Part I: Data Read-in #####################
############################################

# outcome data
outcome_covid <-
  read_csv("observed_deaths.csv") %>% 
  gather(key = "season", value = "outcome_covid", -state) 

outcome_flu <-
  read_csv("flu_deaths_8_seasons.csv") %>% 
  gather(key = "season", value = "outcome_flu", -state) %>%
  mutate(outcome_flu_log = log(outcome_flu + 1))

outcome_tavg <-
  read_csv("tavg_state.csv") %>%
  gather(key = "season", value = "outcome_tavg", -state) %>%
  mutate(outcome_tavg = outcome_tavg * 9 / 50 + 32,
         outcome_tavg_log = log(outcome_tavg))

outcome_prcp <-
  read_csv("prcp_state.csv") %>% 
  gather(key = "season", value = "outcome_prcp", -state) %>%
  mutate(outcome_prcp_log = log(outcome_prcp))

# policy data
mandate_travel <-
  read_csv("travel_policy_season.csv") %>% 
  gather(key = "season", value = "mandate_travel", -state) 

mandate_mask <-
  read_csv("mask_policy_season.csv") %>% 
  gather(key = "season", value = "mandate_mask", -state) 

mandate_vaccine <-
  read_csv("vaccine_policy_season.csv") %>% 
  gather(key = "season", value = "mandate_vaccine", -state) 

# covariate data
covariate_population <- 
  read_csv("cdc_covariates.csv") %>%
  rename(covariate_population = 'Census Population 2020') %>%
  mutate(covariate_population = log(covariate_population + 1))

covariate_vaccine_start <-
  read_csv("vacc_start_state.csv") %>% 
  gather(key = "season", value = "covariate_vaccine_start", -state) %>%
  mutate(covariate_vaccine_start = log(covariate_vaccine_start + 1))

covariate_vaccine_end <-read_csv("vacc_end_state.csv") %>% 
  gather(key = "season", value = "covariate_vaccine_end", -state) %>%
  mutate(covariate_vaccine_end = log(covariate_vaccine_end + 1))


############################################
# Part II: Data Manipulation ###############
############################################

# join data
dataset <-
  outcome_covid %>%
  left_join(outcome_flu) %>%
  left_join(outcome_tavg) %>%
  left_join(outcome_prcp) %>%
  left_join(mandate_travel) %>%
  left_join(mandate_mask) %>%
  left_join(mandate_vaccine) %>%
  left_join(covariate_population) %>%
  left_join(covariate_vaccine_start) %>%
  left_join(covariate_vaccine_end)


# some helper functions
# function 1: return the observed outcome, imputed counterfactual, and 95% confidence interval
imputation_interval <- function(model, newdata) {
  Z <- newdata[ , colnames(newdata) %in% colnames(model.matrix(model))]
  mu_obs <- newdata[,"outcome_covid"] + 1
  Z_off <- newdata[, "covariate_population"]
  beta <- coef(model)[colnames(Z)]
  Sigma <- vcov(model)[colnames(Z), colnames(Z)]
  mu <- exp(Z %*% beta + Z_off) 
  Tau <- t(mu / mu_obs) %*% Z %*% Sigma %*% t(Z) %*% (mu / mu_obs)
  Delta <- mean(((mu - mu_obs) / mu_obs))
  data.frame(
    "effect"  = Delta,
    "lower"   = Delta + 2.576 * sqrt(Tau) / length(mu),
    "upper"   = Delta - 2.576 * sqrt(Tau) / length(mu))
}

# function 2: rerun the model and make predictions leaving one observation out at a time
loo_cv <- function(model, data_cv) {
  y_hat <- numeric(nrow(data_cv))
  for(i in seq_along(y_hat)) {
    mod <- stats::update(model, data = data_cv[-i, ])
    if(data_cv$state[i] %in% data_cv$state[-i]) {
      y_hat[i] <- exp(coef(mod) %*% model.matrix(model)[i, ] + model$offset[i])
    } else {
      dat <- model.matrix(model)[i, colnames(model.matrix(mod))]
      y_hat[i] <- exp(coef(mod) %*% dat + model$offset[i] + 
                        mean(coef(mod)[str_sub(names(dat), 1, 5) == "state"]))
    }
  }
  data.frame(y = model$y, y_hat = y_hat)
}

# function 3: produce analysis output for each model and policy
output <- function(model, newdata) {
  imputation <- imputation_interval(model, newdata)
  prediction <- loo_cv(model, 
                       dataset[
                         dataset[, as.character(model$call$subset)[2]] == 0, ])
  data.frame(
    "effect"   = imputation["effect"],
    "lower"    = imputation["lower"],
    "upper"    = imputation["upper"],
    "mse_in"   = mean((log(model$fitted.values+1) - log(model$y+1))^2),
    "mse_out"  = mean((log(prediction$y+1) - log(prediction$y_hat+1))^2, na.rm = TRUE),
    "mpe_out"  = mean((log(prediction$y+1) - log(prediction$y_hat+1)) / 
                        log(prediction$y_hat+1), na.rm = TRUE),
    "mape_out"  = mean(abs(log(prediction$y+1) - log(prediction$y_hat+1)) / 
                         log(prediction$y_hat+1), na.rm = TRUE)
  )
}


############################################
# Part III: Model Fitting ##################
############################################

# log-linear model (1)
# (1) partial model without outcome covariates

model_part_travel <- 
  MASS::glm.nb(outcome_covid ~ 0 + state + season +
                 covariate_vaccine_start + covariate_vaccine_end +
                 offset(covariate_population),
               data = dataset, subset = mandate_travel == 0)

newdata_part_travel <- 
  model.matrix( ~ 0 + outcome_covid + covariate_population + state + season + 
                  covariate_vaccine_start + covariate_vaccine_end,
                data = dataset)[dataset$mandate_travel == 1 &
                                  (!dataset$state %in% c("HI", "KS")), ]

model_part_mask <- 
  MASS::glm.nb(outcome_covid ~ 0 + state + season + covariate_vaccine_start + 
                 covariate_vaccine_end + offset(covariate_population),
               data = dataset, subset = mandate_mask == 0)

newdata_part_mask <-
  model.matrix( ~ 0 + outcome_covid + covariate_population + state + season + 
                  covariate_vaccine_start + covariate_vaccine_end,
                data = dataset)[dataset$mandate_mask == 1, ]

model_part_vaccine  <- 
  MASS::glm.nb(outcome_covid ~ 0 + state + season + covariate_vaccine_start + 
                 offset(covariate_population),
               data = dataset, subset = mandate_vaccine == 0)

newdata_part_vaccine <-
  model.matrix( ~ 0 + outcome_covid + covariate_population + state + season + 
                  covariate_vaccine_start,
                data = dataset)[dataset$mandate_vaccine == 1, ]

partial <- 
  bind_rows(
    c("policy" = "travel ban", "method" = "partial",
      output(model_part_travel, newdata_part_travel)),
    c("policy" = "mask wearing", "method" = "partial",
      output(model_part_mask, newdata_part_mask)), 
    c("policy" = "vaccine requirement", "method" = "partial",
      output(model_part_vaccine, newdata_part_vaccine)))


# log-linear model (2)
# (2) Fit partial log-linear models with outcomes as covariates

model_cov_travel <- 
  MASS::glm.nb(outcome_covid ~ 0 + state + season + outcome_flu_log + 
                 outcome_prcp_log + outcome_tavg_log + 
                 covariate_vaccine_start + covariate_vaccine_end + 
                 offset(covariate_population),
               data = dataset, subset = mandate_travel == 0)

newdata_cov_travel <-
  model.matrix( ~ 0 + outcome_covid + covariate_population + state + season + 
                  outcome_flu_log + outcome_prcp_log + 
                  outcome_tavg_log + covariate_vaccine_start + covariate_vaccine_end,
                data = dataset)[dataset$mandate_travel == 1 &
                                  (!dataset$state %in% c("HI", "KS")), ]

model_cov_mask <- 
  MASS::glm.nb(outcome_covid ~ 0 + state + season + outcome_flu_log + 
                 outcome_prcp_log + 
                 outcome_tavg_log + covariate_vaccine_start + 
                 covariate_vaccine_end + offset(covariate_population),
               data = dataset, subset = mandate_mask == 0)

newdata_cov_mask <-
  model.matrix( ~ 0 + outcome_covid + covariate_population + state + season + 
                  outcome_flu_log + outcome_prcp_log + 
                  outcome_tavg_log + covariate_vaccine_start + covariate_vaccine_end,
                data = dataset)[dataset$mandate_mask == 1, ]

model_cov_vaccine <- 
  MASS::glm.nb(outcome_covid ~ 0 + state + season + outcome_flu_log + 
                 outcome_prcp_log + 
                 outcome_tavg_log + 
                 offset(covariate_population),
               data = dataset, subset = mandate_vaccine == 0)

newdata_cov_vaccine <-
  model.matrix( ~ 0 + outcome_covid + covariate_population + state + season + 
                  outcome_flu_log  + outcome_prcp_log + 
                  outcome_tavg_log,
                data = dataset)[dataset$mandate_vaccine == 1, ]

covariate <- 
  bind_rows(
    c("policy" = "travel ban", "method" = "covariate",
      output(model_cov_travel, newdata_cov_travel)),
    c("policy" = "mask wearing", "method" = "covariate",
      output(model_cov_mask, newdata_cov_mask)),
    c("policy" = "vaccine requirement", "method" = "covariate",
      output(model_cov_vaccine, newdata_cov_vaccine)))



# some helper functions
# function 1: return the observed outcome, imputed counterfactual, and 95% confidence interval
imputation_interval <- function(model, newdata) {
  Z <- newdata[ , colnames(newdata) %in% colnames(model.matrix(model))]
  mu_obs <- newdata[,"value"] + 1
  Z_off <- newdata[, "covariate_population"]
  beta <- coef(model)[colnames(Z)]
  Sigma <- vcov(model)[colnames(Z), colnames(Z)]
  mu <- exp(Z %*% beta + Z_off) 
  Tau <- t(mu / mu_obs) %*% Z %*% Sigma %*% t(Z) %*% (mu / mu_obs)
  Delta <- mean(((mu - mu_obs) / mu_obs))
  data.frame(
    "effect"  = Delta,
    "lower"   = Delta + 2.576 * sqrt(Tau) / length(mu),
    "upper"   = Delta - 2.576 * sqrt(Tau) / length(mu))
}

# function 2: rerun the model and make predictions leaving one observation out at a time
loo_cv <- function(model, data_cv) {
  rows_of_interest <- which(data_cv$outcome == "outcome_covid")
  y_hat <- numeric(length(rows_of_interest))
  for(i in seq_along(y_hat)) {
    mod <- stats::update(model, data = data_cv[-rows_of_interest[i], ])
    if(all(colnames(model.matrix(mod)) == colnames(model.matrix(model)))) {
      y_hat[i] <- exp(coef(mod) %*% model.matrix(model)[rows_of_interest[i], ] + 
                        model$offset[rows_of_interest[i]])
    } else {
      y_hat[i] <- NA
    }
  }
  data.frame(y = model$y[rows_of_interest], y_hat = y_hat)
}

# function 3: produce analysis output for each model and policy
output <- function(model, newdata) {
  imputation <- imputation_interval(model, newdata)
  prediction <- loo_cv(model, 
                       dataset_long[dataset_long[,
                                                 as.character(model$call$subset)[2]] == 0, ])
  data.frame( 
    "effect"   = imputation["effect"],
    "lower"    = imputation["lower"],
    "upper"    = imputation["upper"],
    "mse_in"   = mean((log(model$fitted.values+1) - log(model$y+1))^2),
    "mse_out"  = mean((log(prediction$y+1) - log(prediction$y_hat+1))^2, na.rm = TRUE),
    "mpe_out"  = mean((log(prediction$y+1) - log(prediction$y_hat+1)) / 
                        log(prediction$y_hat+1), na.rm = TRUE),
    "mape_out"  = mean(abs(log(prediction$y+1) - log(prediction$y_hat+1)) / 
                         log(prediction$y_hat+1), na.rm = TRUE)
  )
}


# log-linear model (3)
# (3) Fit partial log-linear models multiple outcomes 
dataset_long <-
  dataset %>%
  dplyr::select(-ends_with("log")) %>%
  pivot_longer(cols = starts_with("outcome"),
               names_to = "outcome",
               values_to = "value") %>% 
  mutate(value = round(value),
         mandate_travel = if_else(outcome == "outcome_covid", mandate_travel, 0),
         mandate_mask = if_else(outcome == "outcome_covid", mandate_mask, 0),
         mandate_vaccine = if_else(outcome == "outcome_covid", mandate_vaccine, 0))

model_multi_travel <- 
  MASS::glm.nb(value ~ 0 + state + season * outcome +
                 covariate_vaccine_start + covariate_vaccine_end +
                 offset(covariate_population),
               data = dataset_long, subset = mandate_travel == 0)

newdata_multi_travel <-
  model.matrix( ~ 0 + value + covariate_population + state + season * outcome +
                  covariate_vaccine_start + covariate_vaccine_end,
                data = dataset_long)[dataset_long$mandate_travel == 1, ]

model_multi_mask <- 
  MASS::glm.nb(value ~ 0 + state + season * outcome +
                 covariate_vaccine_start + covariate_vaccine_end +
                 offset(covariate_population),
               data = dataset_long, subset = mandate_mask == 0)

newdata_multi_mask <-
  model.matrix( ~ 0 + value + covariate_population + state + season * outcome +
                  covariate_vaccine_start + covariate_vaccine_end,
                data = dataset_long)[dataset_long$mandate_mask == 1, ]

model_multi_vaccine <- 
  MASS::glm.nb(value ~ 0 + state + season * outcome +
                 offset(covariate_population),
               data = dataset_long, subset = mandate_vaccine == 0)

newdata_multi_vaccine <-
  model.matrix( ~ 0 + value + covariate_population + state + season * outcome,
                data = dataset_long)[dataset_long$mandate_vaccine == 1, ]

multivariate <- 
  bind_rows(
    c("policy" = "travel ban", "method" = "multivariate",
      output(model_multi_travel, newdata_multi_travel)),
    c("policy" = "mask wearing", "method" = "multivariate",
      output(model_multi_mask, newdata_multi_mask)),
    c("policy" = "vaccine requirement", "method" = "multivariate",
      output(model_multi_vaccine, newdata_multi_vaccine)))

results <- bind_rows(partial, covariate, multivariate)
results %>% 
  mutate(effect2 = - effect / (effect + 1),
         lower2  = - lower / (lower + 1),
         upper2  = - upper / (upper + 1))






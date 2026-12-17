library(MASS)
library(tidyverse)
library(CVXR)
library(future.apply)

###################################
##### Parallel Settings ###########
###################################

N <- 1000

plan(multisession, workers = 4)

# Optional but recommended: prevent each worker from using many threads internally
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)

###################################
##### One Simulation Function #####
###################################

run_one_sim <- function(sim) {
  
  set.seed(sim)
  
  P <- 8   # number of time periods
  S <- 50  # number of states
  
  alpha_P <- rnorm(P, 4, 1) # time-period effects
  alpha_S <- rnorm(S, 4, 1) # state effects
  gamma <- -1
  phi <- 0.01
  
  alpha_PS <- y <- z <- matrix(NA_real_, nrow = S, ncol = P)
  
  for (period in 1:P) {
    for (state in 1:S) {
      
      # Interaction
      alpha_PS[state, period] <- rnorm(
        1,
        mean = -(state + period) / 30,
        sd = 0.3
      )
      
      # Primary outcome
      y[state, period] <- rnbinom(
        1,
        mu = exp(alpha_P[period] + alpha_S[state] + alpha_PS[state, period]),
        size = 1 / phi
      )
      
      # Additional outcome
      z[state, period] <- rnbinom(
        1,
        mu = exp(alpha_P[period] + alpha_S[state] + alpha_PS[state, period] + gamma),
        size = 1 / phi
      )
    }
  }
  
  ############################################
  #### Covariate- and outcome-dependent MNAR ##
  ############################################
  
  # original state effects
  # alpha_S <- rnorm(S, 4, 1) # state effect
  
  # Generate a state-level observed covariate related to the outcome
  sigma_x <- 0.5
  x_state <- alpha_S + rnorm(S, mean = 0, sd = sigma_x)
  x_std <- as.numeric(scale(x_state))
  
  # Repeat state-level covariate across time
  X <- matrix(rep(x_std, P), nrow = S, ncol = P)
  
  # Time effect
  time_effect <- as.numeric(scale(seq_len(P)))
  Time <- matrix(rep(time_effect, each = S),
                 nrow = S, ncol = P)
  
  # Standardize full outcome before masking
  Y_std <- matrix(as.numeric(scale(as.vector(y))),
                  nrow = S, ncol = P)
  
  beta_state <- 2
  beta_time <- 1
  beta_y <- 1
  
  target_obs <- 0.80
  
  f_alpha <- function(alpha) {
    mean(plogis(alpha + beta_state * X + beta_time * Time + beta_y * Y_std)) - target_obs
  }
  
  alpha_miss <- uniroot(f_alpha, interval = c(-20, 20))$root
  
  # Entry-specific observation probabilities
  obs_prob <- plogis(alpha_miss + beta_state * X + beta_time * Time + beta_y * Y_std)
  
  # Generate missingness
  policy <- matrix(
    rbinom(S * P, size = 1, prob = as.vector(obs_prob)),
    nrow = S,
    ncol = P
  )
  
  # Ensure every state has at least one observed value
  for (s in 1:S) {
    if (all(policy[s, ] == 0)) {
      policy[s, sample(1:P, 1)] <- 1
    }
  }
  
  # Ensure every period has at least one observed value
  for (p in 1:P) {
    if (all(policy[, p] == 0)) {
      policy[sample(1:S, 1), p] <- 1
    }
  }
  
  
  # Observed primary outcome
  y_obs <- y
  y_obs[policy == 0] <- NA
  
  # Randomly shuffle the columns of the additional outcome
  z <- z[, sample(seq_len(P))]
  
  df <- data.frame(
    y = c(y_obs),
    z = c(z),
    state = factor(rep(1:S, P)),
    period = factor(sort(rep(1:P, S)))
  )
  
  miss_idx <- which(is.na(df$y))
  y_true <- c(y)[miss_idx]
  
  ##############################################
  ##### Model 1: Log-linear Model ##############
  ##############################################
  
  fit_marginal <- MASS::glm.nb(
    y ~ state + period + 0,
    data = df
  )
  
  ##############################################
  ##### Model 2: Covariate-adjusted Model ######
  ##############################################
  
  fit_covariate <- MASS::glm.nb(
    y ~ state + period + 0 + z,
    data = df
  )
  
  ##############################################
  ##### Model 3: Control-outcome Model #########
  ##############################################
  
  df_y <- cbind(df[, -2], var = "y")
  df_z <- cbind(df[, -1], var = "z")
  
  colnames(df_y)[1] <- "value"
  colnames(df_z)[1] <- "value"
  
  fit_control <- MASS::glm.nb(
    value ~ state * period + var + 0,
    data = rbind(df_y, df_z),
    control = glm.control(maxit = 100)
  )
  
  ##############################################
  ##### Model 4: Matrix Completion #############
  ##############################################
  
  log_y <- log(y + 1)
  lambda_star <- 0.1
  
  gam <- CVXR::Variable(c(S, 1), name = "gam")
  delta <- CVXR::Variable(c(P, 1), name = "delta")
  Z <- CVXR::Variable(c(S, P), name = "Z")
  L <- CVXR::Variable(c(S, P), name = "L")
  
  objective <- CVXR::Minimize(
    sum((log_y[policy == 1] - Z[policy == 1])^2) +
      lambda_star * CVXR::norm_nuc(L)
  )
  
  constraints <- list(
    Z[, 1:P] == L[, 1:P] +
      matrix(rep(1, S), nrow = S, ncol = 1) %*% t(delta) +
      gam %*% matrix(rep(1, P), nrow = 1, ncol = P)
  )
  
  problem <- CVXR::Problem(objective, constraints)
  result <- CVXR::solve(problem)
  
  Z_hat_MC <- result$getValue(Z)
  fit_MC <- exp(Z_hat_MC) - 1
  
  ##############################################
  ##### Model 5: Matrix Completion with z ######
  ##############################################
  
  log_z <- log(z + 1)
  
  gam <- CVXR::Variable(c(S, 1), name = "gam2")
  delta <- CVXR::Variable(c(P, 1), name = "delta2")
  theta_x <- CVXR::Variable(c(P, 1), name = "theta_x")
  Z <- CVXR::Variable(c(S, P), name = "Z2")
  L <- CVXR::Variable(c(S, P), name = "L2")
  
  objective <- CVXR::Minimize(
    sum((log_y[policy == 1] - Z[policy == 1])^2) +
      lambda_star * CVXR::norm_nuc(L)
  )
  
  z_covariate_term <- cbind(
    log_z[, 1] * theta_x[1],
    log_z[, 2] * theta_x[2],
    log_z[, 3] * theta_x[3],
    log_z[, 4] * theta_x[4],
    log_z[, 5] * theta_x[5],
    log_z[, 6] * theta_x[6],
    log_z[, 7] * theta_x[7],
    log_z[, 8] * theta_x[8]
  )
  
  constraints <- list(
    Z[, 1:P] == L[, 1:P] +
      matrix(rep(1, S), nrow = S, ncol = 1) %*% t(delta) +
      gam %*% matrix(rep(1, P), nrow = 1, ncol = P) +
      z_covariate_term
  )
  
  problem <- CVXR::Problem(objective, constraints)
  result <- CVXR::solve(problem)
  
  Z_hat_MC_cov <- result$getValue(Z)
  fit_MC_cov <- exp(Z_hat_MC_cov) - 1
  
  ##############################################
  ##### Model 6: Tensor Completion #############
  ##############################################
  
  K <- 2
  
  dims <- c(S, P, K)
  
  T_temp <- array(0, dim = dims)
  T_temp[, , 1] <- log_y
  T_temp[, , 2] <- log_z
  
  M <- array(0, dim = dims)
  M[, , 1] <- policy
  M[, , 2] <- matrix(rep(1, S * P), nrow = S, ncol = P)
  
  # Standardize all entries
  Tstand <- T_temp
  
  centers <- matrix(0, nrow = P, ncol = K)
  scales <- matrix(0, nrow = P, ncol = K)
  
  for (i in 1:K) {
    
    Ti <- T_temp[, , i]
    Mi <- M[, , i]
    
    for (j in 1:P) {
      
      muij <- mean(Ti[Mi[, j] == 1, j])
      sigma_ij <- sd(Ti[Mi[, j] == 1, j])
      
      Ti[, j] <- (Ti[, j] - muij) / sigma_ij
      
      centers[j, i] <- muij
      scales[j, i] <- sigma_ij
    }
    
    Tstand[, , i] <- Ti
  }
  
  # Convert the tensor to a matrix
  TM_stand <- matrix(Tstand, ncol = P * K)
  M_new <- matrix(M, ncol = P * K)
  
  lambda_star_TC <- 0.1
  
  gam <- CVXR::Variable(c(S, 1), name = "gam3")
  delta <- CVXR::Variable(c(P, 1), name = "delta3")
  eta <- CVXR::Variable(c(K, 1), name = "eta")
  Z <- CVXR::Variable(c(S, P * K), name = "Z3")
  L <- CVXR::Variable(c(S, P * K), name = "L3")
  
  objective <- CVXR::Minimize(
    sum((TM_stand[M_new == 1] - Z[M_new == 1])^2) +
      lambda_star_TC * CVXR::norm_nuc(L)
  )
  
  constraints <- list(
    Z[, 1:P] == L[, 1:P] +
      matrix(rep(1, S), nrow = S, ncol = 1) %*% t(delta) +
      gam %*% matrix(rep(1, P), nrow = 1, ncol = P) +
      eta[1],
    
    Z[, (P + 1):(2 * P)] == L[, (P + 1):(2 * P)] +
      matrix(rep(1, S), nrow = S, ncol = 1) %*% t(delta) +
      gam %*% matrix(rep(1, P), nrow = 1, ncol = P) +
      eta[2]
  )
  
  problem <- CVXR::Problem(objective, constraints)
  result <- CVXR::solve(problem)
  
  Z_hat_TC_all <- result$getValue(Z)
  Z_hat_TC <- Z_hat_TC_all[, 1:P]
  
  # Back-transform to the original scale
  Z_backscale <- Z_hat_TC
  
  for (w in 1:P) {
    Z_backscale[, w] <- Z_hat_TC[, w] * scales[w, 1] + centers[w, 1]
  }
  
  fit_TC <- exp(Z_backscale) - 1
  
  ##############################################
  ##### Summary ################################
  ##############################################
  
  pred1 <- predict(
    fit_marginal,
    newdata = df[miss_idx, ],
    type = "response"
  )
  
  pred2 <- predict(
    fit_covariate,
    newdata = df[miss_idx, ],
    type = "response"
  )
  
  pred3 <- predict(
    fit_control,
    newdata = df_y[miss_idx, ],
    type = "response"
  )
  
  pred4 <- fit_MC[policy == 0]
  pred5 <- fit_MC_cov[policy == 0]
  pred6 <- fit_TC[policy == 0]
  
  pred1 <- as.numeric(pred1)
  pred2 <- as.numeric(pred2)
  pred3 <- as.numeric(pred3)
  pred4 <- as.numeric(pred4)
  pred5 <- as.numeric(pred5)
  pred6 <- as.numeric(pred6)
  y_true <- as.numeric(y_true)
  
  mse_vec <- c(
    marginal_lg1 = mean((base::log1p(pred1) - base::log1p(y_true))^2),
    covariate_lg2 = mean((base::log1p(pred2) - base::log1p(y_true))^2),
    control_lg3 = mean((base::log1p(pred3) - base::log1p(y_true))^2),
    MC_1 = mean((base::log1p(pred4) - base::log1p(y_true))^2),
    MC_2 = mean((base::log1p(pred5) - base::log1p(y_true))^2),
    TC = mean((base::log1p(pred6) - base::log1p(y_true))^2)
  )
  
  return(mse_vec)
}
##############################################################################

start_time <- Sys.time()

MSE_est <- future_sapply(
  1:N,
  run_one_sim,
  future.seed = TRUE,
  future.packages = c("MASS", "CVXR")
)

end_time <- Sys.time()

end_time - start_time
apply(MSE_est, 1, mean)

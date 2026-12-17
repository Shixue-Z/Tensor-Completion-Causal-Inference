
library(MASS)
library(tidyverse)
library(ggplot2)
library(cowplot)
library(CVXR)
library(pracma)
library(boot)
library(invgamma)
library(MASS)
library(statmod)


# setwd("C:/Users/Quint/Dropbox/Mac (3)/Desktop/Tensor Data")


############################################
# Part I: Data Read-in #####################
############################################

# mask 
mask_policy_seasons <- read.csv(file = 'mask_policy_season.csv')
mask_policy_seasons <- mask_policy_seasons[,-1]
names(mask_policy_seasons) <- NULL
mask_policy_seasons <- as.matrix(mask_policy_seasons)


# vaccine
vaccine_policy_seasons <- read.csv(file = 'vaccine_policy_season.csv')
vaccine_policy_seasons <- vaccine_policy_seasons[,-1]
names(vaccine_policy_seasons) <- NULL
vaccine_policy_seasons <- as.matrix(vaccine_policy_seasons)


# travel ban
travel_policy_seasons <- read.csv(file = 'travel_policy_season.csv')
travel_policy_seasons <- travel_policy_seasons[,-1]
names(travel_policy_seasons) <- NULL
travel_policy_seasons <- as.matrix(travel_policy_seasons)


# flu deaths
flu_deaths <- read.csv(file = 'flu_deaths_8_seasons.csv')
flu_deaths <- flu_deaths[,-1]
names(flu_deaths) <- NULL
flu_deaths <- as.matrix(flu_deaths)


# temperature
tavg <- read.csv(file = 'tavg_state.csv')
tavg <- tavg[,-1]
names(tavg) <- NULL
tavg <- as.matrix(tavg)*9/50 + 32


# precipitation
prcp <- read.csv(file = 'prcp_state.csv')
prcp <- prcp[,-1]
names(prcp) <- NULL
prcp <- as.matrix(prcp)


# observed COVID-19 deaths
observed_deaths <- read.csv(file = 'observed_deaths.csv')
observed_deaths <- observed_deaths[,-1]
names(observed_deaths) <- NULL
observed_deaths <- as.matrix(observed_deaths)


# CDC covariates
cdc_covariates <- read.csv(file = 'cdc_covariates.csv')
cdc_covariates <- cdc_covariates[,-1]
names(cdc_covariates) <- NULL
cdc_covariates <- as.matrix(cdc_covariates)


# Vaccine Start
vacc_start <- read.csv(file = 'vacc_start_state.csv')
vacc_start <- vacc_start[,7:9]
names(vacc_start) <- NULL
vacc_start <- as.matrix(vacc_start)


# Vaccine End
vacc_end <- read.csv(file = 'vacc_end_state.csv')
vacc_end <- vacc_end[,6:9]
names(vacc_end) <- NULL
vacc_end <- as.matrix(vacc_end)


############################################
# Part II: Data Manipulation ###############
############################################

n <- 50
m <- 8

Cov <- log(cdc_covariates)
Y <- log(observed_deaths + 1)
M <-  1 - travel_policy_seasons

C5 <- matrix(Cov[,5])
Vs <- log(vacc_start)
Ve <- log(vacc_end)

fd <- log(flu_deaths + 1)
ltavg <- log(tavg)
lprcp <- log(prcp)


#############################################################
# Part III: Cross-Validation & Matrix Completion ############
#############################################################

# (1) LOO Cross-Validation

# cross-validation (select lambda)
lambda <- c(2) # after selection, lambda_optimal = 2
MC_MSE <- rep(0, length(lambda))

for (k in 1:length(lambda))
{
  
  cross_MSE <- matrix(0, nrow = n, ncol = m)
  
  for (s in 1:n)
  {
    for (p in 1:m)
    {
      if (M[s,p] == 0) {cross_MSE[s,p] <- 0}
      else if (M[s,p] == 1)
      {
        M_temp <- M
        M_temp[s,p] <- 0
        
        gam <- Variable(n, 1)
        delta <- Variable(m, 1)
        bet <- Variable(m, 1)
        theta_flu <- Variable(m, 1)
        theta_tavg <- Variable(m, 1)
        theta_prcp <- Variable(m, 1)
        theta_start <- Variable(3, 1)
        theta_end <- Variable(4, 1)
        Z <- Variable(n, m)
        L <- Variable(n, m)
        objective <- Minimize( sum((Y[M_temp == 1] - Z[M_temp == 1])^2) + lambda[k] * norm_nuc(L) )
        constraints <- list(Z[,6:8] == L[,6:8] + C5 %*% t(bet[6:8]) + matrix(rep(1, n)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + 
                              cbind(Vs[,1] * theta_start[1], Vs[,2] * theta_start[2], Vs[,3] * theta_start[3]) + 
                              cbind(Ve[,2] * theta_end[2], Ve[,3] * theta_end[3], Ve[,4] * theta_end[4]) + 
                              cbind(fd[,6] * theta_flu[6], fd[,7] * theta_flu[7], fd[,8] * theta_flu[8]) + 
                              cbind(ltavg[,6] * theta_tavg[6], ltavg[,7] * theta_tavg[7], ltavg[,8] * theta_tavg[8]) +
                              cbind(lprcp[,6] * theta_prcp[6], lprcp[,7] * theta_prcp[7], lprcp[,8] * theta_prcp[8]),
                            Z[,5] == L[,5] + C5 * bet[5] + matrix(rep(1, n)) * delta[5] + gam + Ve[,1] * theta_end[1] + 
                              fd[,5] * theta_flu[5] + ltavg[,5] * theta_tavg[5] + lprcp[,5] * theta_prcp[5],
                            Z[,1:4] == L[,1:4] + C5 %*% t(bet[1:4]) + matrix(rep(1, n)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + 
                              cbind(fd[,1] * theta_flu[1], fd[,2] * theta_flu[2], fd[,3] * theta_flu[3], fd[,4] * theta_flu[4]) + 
                              cbind(ltavg[,1] * theta_tavg[1], ltavg[,2] * theta_tavg[2], ltavg[,3] * theta_tavg[3], ltavg[,3] * theta_tavg[4]) +
                              cbind(lprcp[,1] * theta_prcp[1], lprcp[,2] * theta_prcp[2], lprcp[,3] * theta_prcp[3], lprcp[,4] * theta_prcp[4]))
        problem <- Problem(objective, constraints)
        result <- solve(problem)
        
        
        Z_hat <- result[[1]]
        
        cross_MSE[s,p] <- (Z_hat[s,p] - Y[s,p])^2
      }
    }
  }
  
  MC_MSE[k] <- mean(cross_MSE[M == 1])
}



# (2) Matrix Completion

lambda_optimal <- 2

gam <- Variable(n, 1)
delta <- Variable(m, 1)
bet <- Variable(m, 1)
theta_flu <- Variable(m, 1)
theta_tavg <- Variable(m, 1)
theta_prcp <- Variable(m, 1)
theta_start <- Variable(3, 1)
theta_end <- Variable(4, 1)
Z <- Variable(n, m)
L <- Variable(n, m)
objective <- Minimize( sum((Y[M == 1] - Z[M == 1])^2) + lambda_optimal * norm_nuc(L) )
constraints <- list(Z[,6:8] == L[,6:8] + C5 %*% t(bet[6:8]) + matrix(rep(1, n)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + 
                      cbind(Vs[,1] * theta_start[1], Vs[,2] * theta_start[2], Vs[,3] * theta_start[3]) + 
                      cbind(Ve[,2] * theta_end[2], Ve[,3] * theta_end[3], Ve[,4] * theta_end[4]) + 
                      cbind(fd[,6] * theta_flu[6], fd[,7] * theta_flu[7], fd[,8] * theta_flu[8]) + 
                      cbind(ltavg[,6] * theta_tavg[6], ltavg[,7] * theta_tavg[7], ltavg[,8] * theta_tavg[8]) +
                      cbind(lprcp[,6] * theta_prcp[6], lprcp[,7] * theta_prcp[7], lprcp[,8] * theta_prcp[8]),
                    Z[,5] == L[,5] + C5 * bet[5] + matrix(rep(1, n)) * delta[5] + gam + Ve[,1] * theta_end[1] + 
                      fd[,5] * theta_flu[5] + ltavg[,5] * theta_tavg[5] + lprcp[,5] * theta_prcp[5],
                    Z[,1:4] == L[,1:4] + C5 %*% t(bet[1:4]) + matrix(rep(1, n)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + 
                      cbind(fd[,1] * theta_flu[1], fd[,2] * theta_flu[2], fd[,3] * theta_flu[3], fd[,4] * theta_flu[4]) + 
                      cbind(ltavg[,1] * theta_tavg[1], ltavg[,2] * theta_tavg[2], ltavg[,3] * theta_tavg[3], ltavg[,3] * theta_tavg[4]) +
                      cbind(lprcp[,1] * theta_prcp[1], lprcp[,2] * theta_prcp[2], lprcp[,3] * theta_prcp[3], lprcp[,4] * theta_prcp[4]))
problem <- Problem(objective, constraints)
result <- solve(problem)

Z_hat <- result[[1]]


# In-sample MSE
mean( (Z_hat[M==1] - Y[M==1])^2 )


# calculate treatment effect
observed_deaths_travel <- observed_deaths[M==0]
Z_hat_travel <- (exp(Z_hat[M==0])-1)
mean( ( Z_hat_travel[-c(1,2)] - observed_deaths_travel[-c(1,2)]) / observed_deaths_travel[-c(1,2)])



############################################
# Part IV: Inferences ######################
############################################

# Resampling CI

# calculate boot-strap distribution

Z1 <- Z_hat
R1 <- Y - Z1

nboot <- 1000
TX_boot <- rep(0, nboot)

for (b in 1:nboot)
{
  Yb <- Y
  
  # permute within time period
  for (jj in 1:m)
  {
    rj <- R1[M[,jj]==1, jj]
    permj <- sample(length(rj))
    Yb[M[,jj]==1, jj] <- Z1[M[,jj]==1, jj] + rj[permj]
  }
  
  
  gam <- Variable(n, 1)
  delta <- Variable(m, 1)
  bet <- Variable(m, 1)
  theta_flu <- Variable(m, 1)
  theta_tavg <- Variable(m, 1)
  theta_prcp <- Variable(m, 1)
  theta_start <- Variable(3, 1)
  theta_end <- Variable(4, 1)
  Z <- Variable(n, m)
  L <- Variable(n, m)
  objective <- Minimize( sum((Yb[M == 1] - Z[M == 1])^2) + lambda_optimal * norm_nuc(L) )
  constraints <- list(Z[,6:8] == L[,6:8] + C5 %*% t(bet[6:8]) + matrix(rep(1, n)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + 
                        cbind(Vs[,1] * theta_start[1], Vs[,2] * theta_start[2], Vs[,3] * theta_start[3]) + 
                        cbind(Ve[,2] * theta_end[2], Ve[,3] * theta_end[3], Ve[,4] * theta_end[4]) + 
                        cbind(fd[,6] * theta_flu[6], fd[,7] * theta_flu[7], fd[,8] * theta_flu[8]) + 
                        cbind(ltavg[,6] * theta_tavg[6], ltavg[,7] * theta_tavg[7], ltavg[,8] * theta_tavg[8]) +
                        cbind(lprcp[,6] * theta_prcp[6], lprcp[,7] * theta_prcp[7], lprcp[,8] * theta_prcp[8]),
                      Z[,5] == L[,5] + C5 * bet[5] + matrix(rep(1, n)) * delta[5] + gam + Ve[,1] * theta_end[1] + 
                        fd[,5] * theta_flu[5] + ltavg[,5] * theta_tavg[5] + lprcp[,5] * theta_prcp[5],
                      Z[,1:4] == L[,1:4] + C5 %*% t(bet[1:4]) + matrix(rep(1, n)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + 
                        cbind(fd[,1] * theta_flu[1], fd[,2] * theta_flu[2], fd[,3] * theta_flu[3], fd[,4] * theta_flu[4]) + 
                        cbind(ltavg[,1] * theta_tavg[1], ltavg[,2] * theta_tavg[2], ltavg[,3] * theta_tavg[3], ltavg[,3] * theta_tavg[4]) +
                        cbind(lprcp[,1] * theta_prcp[1], lprcp[,2] * theta_prcp[2], lprcp[,3] * theta_prcp[3], lprcp[,4] * theta_prcp[4]))
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  
  Zb_hat <- result[[1]]
  
  Zb_hat_travel <- (exp(Zb_hat[M==0])-1)
  
  
  # estimate
  TX_boot[b] <- mean( ( Zb_hat_travel[-c(1,2)] - observed_deaths_travel[-c(1,2)]) / observed_deaths_travel[-c(1,2)])
  
  
}

permute_CI_95 <- quantile(TX_boot, c(0.025, 0.975))
permute_CI_99 <- quantile(TX_boot, c(0.005, 0.995))
permute_CI_95
permute_CI_99


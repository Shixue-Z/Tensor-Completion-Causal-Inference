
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

setwd("C:/Users/Quint/Dropbox/Mac (3)/Desktop/Tensor Data")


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
tavg <- as.matrix(tavg)/10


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

Cov <- log(cdc_covariates)
Y <- log(observed_deaths + 1)
n <- 50
m <- 8
c <- 4

dims <- c(n, m, c)
T_temp <- array(rep(0, n*m*c), dims)
T_temp[,,1] <- Y
T_temp[,,2] <- tavg
T_temp[,,3] <- prcp
T_temp[,,4] <- log(flu_deaths + 1)

M <- array(rep(0, n*m*c), dims)
M[,,1] <-  1 - mask_policy_seasons
M[,,2] <- matrix(rep(1, n*m), ncol = m)
M[,,3] <- matrix(rep(1, n*m), ncol = m)
M[,,4] <- matrix(rep(1, n*m), ncol = m)

C5 <- matrix(Cov[,5])
Vs <- log(vacc_start)
Ve <- log(vacc_end)


# standardize everything

Tstand <- T_temp

centers <- matrix(rep(0,m*c), ncol = c)
scales <- matrix(rep(0,m*c), ncol = c)

for (i in 1:c)
{
  Ti <- T_temp[,,i]
  Mi <- M[,,i]
  for (j in 1:m)
  {
    muij <- mean(Ti[Mi[,j] == 1,j])
    sigma_ij <- std(Ti[Mi[,j] == 1,j])
    Ti[,j] <- (Ti[,j] - muij) / sigma_ij
    centers[j,i] <- muij
    scales[j,i] <- sigma_ij
  }
  Tstand[,,i] <- Ti
}


#############################################################
# Part III: Cross-Validation & Tensor Completion ############
#############################################################

# (1) LOO Cross-Validation

# convert tensor to matrix
TM_stand <- matrix(Tstand, ncol = m*c)
M_new <- matrix(M, ncol = m*c)
M1 <- M[,,1]
T1 <- T_temp[,,1]


# cross-validation (select lambda)
lambda <- c(2.1) # after selection, lambda_optimal = 2.1
TC_MSE <- rep(0, length(lambda))

for (k in 1:length(lambda))
{
  
  cross_MSE <- matrix(0, nrow = n, ncol = m)
  
  for (s in 1:n)
  {
    for (p in 1:m)
    {
      if (M_new[s,p] == 0) {cross_MSE[s,p] <- 0}
      else if (M_new[s,p] == 1)
      {
        M_new_temp <- M_new
        M_new_temp[s,p] <- 0
     
        gam <- Variable(n, 1)
        delta <- Variable(m, 1)
        eta <- Variable(c, 1)
        bet <- Variable(m, 1)
        bet_flu <- Variable(m, 1)
        theta_start <- Variable(3, 1)
        theta_end <- Variable(4, 1)
        Z <- Variable(n, m*c)
        L <- Variable(n, m*c)
        objective <- Minimize( sum((TM_stand[M_new_temp == 1] - Z[M_new_temp == 1])^2) + lambda[k] * norm_nuc(L) )
        constraints <- list(Z[,6:8] == L[,6:8] + C5 %*% t(bet[6:8]) + matrix(rep(1, n)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + eta[1] + cbind(Vs[,1] * theta_start[1], Vs[,2] * theta_start[2], Vs[,3] * theta_start[3]) + cbind(Ve[,2] * theta_end[2], Ve[,3] * theta_end[3], Ve[,4] * theta_end[4]),
                            Z[,5] == L[,5] + C5 * bet[5] + matrix(rep(1, n)) * delta[5] + gam + eta[1] + Ve[,1] * theta_end[1],
                            Z[,1:4] == L[,1:4] + C5 %*% t(bet[1:4]) + matrix(rep(1, n)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + eta[1],
                            Z[,9:16] == L[,9:16] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[2],
                            Z[,17:24] == L[,17:24] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[3],
                            Z[,25:32] == L[,25:32] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[4] + C5 %*% t(bet_flu))
        problem <- Problem(objective, constraints)
        result <- solve(problem)
        
        Z_hat <- result[[1]]
        Z_hat <- Z_hat[, c(1:m)]

        ## backscale
        
        Z1bs <- Z_hat
        for (w in 1:m)
        {
          Z1bs[,w] <- Z_hat[,w] * scales[w,1] + centers[w,1]
        }
        
        cross_MSE[s,p] <- (Z1bs[s,p] - Y[s,p])^2
      }
    }
  }
  
  TC_MSE[k] <- mean(cross_MSE[M1 == 1])
}


# (2) Tensor Completion

lambda_optimal <- 2.1

gam <- Variable(n, 1)
delta <- Variable(m, 1)
eta <- Variable(c, 1)
bet <- Variable(m, 1)
bet_flu <- Variable(m, 1)
theta_start <- Variable(3, 1)
theta_end <- Variable(4, 1)
Z <- Variable(n, m*c)
L <- Variable(n, m*c)
objective <- Minimize( sum((TM_stand[M_new == 1] - Z[M_new == 1])^2) + lambda_optimal * norm_nuc(L) )
constraints <- list(Z[,6:8] == L[,6:8] + C5 %*% t(bet[6:8]) + matrix(rep(1, n)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + eta[1] + cbind(Vs[,1] * theta_start[1], Vs[,2] * theta_start[2], Vs[,3] * theta_start[3]) + cbind(Ve[,2] * theta_end[2], Ve[,3] * theta_end[3], Ve[,4] * theta_end[4]),
                    Z[,5] == L[,5] + C5 * bet[5] + matrix(rep(1, n)) * delta[5] + gam + eta[1] + Ve[,1] * theta_end[1],
                    Z[,1:4] == L[,1:4] + C5 %*% t(bet[1:4]) + matrix(rep(1, n)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + eta[1],
                    Z[,9:16] == L[,9:16] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[2],
                    Z[,17:24] == L[,17:24] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[3],
                    Z[,25:32] == L[,25:32] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[4] + C5 %*% t(bet_flu))
problem <- Problem(objective, constraints)
result <- solve(problem)


Z_hat <- result[[1]]
Z_hat <- Z_hat[, c(1:m)]

## backscale
Z1_bs <- Z_hat
for (w in 1:m)
{
  Z1_bs[,w] <- Z_hat[,w] * scales[w,1] + centers[w,1]
}

# in-sample MSE
mean( (Z1_bs[M1==1] - T1[M1==1])^2 )

# calculate treatment effect
mean( ( (exp(Z1_bs[M1==0])-1) - observed_deaths[M1==0]) / observed_deaths[M1==0])


############################################
# Part IV: Inferences ######################
############################################

#(1) Resampling CI

# calculate boot-strap distribution

TM_stand1 <- TM_stand[, c(1:m)]
Z1 <- Z_hat
R1 <- TM_stand1 - Z1

nboot <- 1000
TX_boot <- rep(0, nboot)

for (b in 1:nboot)
{
  TM_standb <- TM_stand
  
  # permute within time period
  
  # for (jj in 1:m)
  # {
  #   rj <- R1[M1[,jj]==1, jj]
  #   permj <- sample(length(rj))
  #   TM_standb[M1[,jj]==1, jj] <- Z1[M1[,jj]==1, jj] + rj[permj]
  # }
  
  vec_R1 <- R1[M1 == 1]
  TM_stand1[M1 == 1] <- (Z1[M1 == 1] + vec_R1[sample(length(vec_R1))])
  TM_standb[, c(1:m)] <- TM_stand1
  
  
  gam <- Variable(n, 1)
  delta <- Variable(m, 1)
  eta <- Variable(c, 1)
  bet <- Variable(m, 1)
  bet_flu <- Variable(m, 1)
  theta_start <- Variable(3, 1)
  theta_end <- Variable(4, 1)
  Zb <- Variable(n, m*c)
  L <- Variable(n, m*c)
  objective <- Minimize( sum((TM_standb[M_new == 1] - Zb[M_new == 1])^2) + lambda_optimal * norm_nuc(L) )
  constraints <- list(Zb[,6:8] == L[,6:8] + C5 %*% t(bet[6:8]) + matrix(rep(1, n)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + eta[1] + cbind(Vs[,1] * theta_start[1], Vs[,2] * theta_start[2], Vs[,3] * theta_start[3]) + cbind(Ve[,2] * theta_end[2], Ve[,3] * theta_end[3], Ve[,4] * theta_end[4]),
                      Zb[,5] == L[,5] + C5 * bet[5] + matrix(rep(1, n)) * delta[5] + gam + eta[1] + Ve[,1] * theta_end[1],
                      Zb[,1:4] == L[,1:4] + C5 %*% t(bet[1:4]) + matrix(rep(1, n)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + eta[1],
                      Zb[,9:16] == L[,9:16] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[2],
                      Zb[,17:24] == L[,17:24] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[3],
                      Zb[,25:32] == L[,25:32] + matrix(rep(1, n)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[4] + C5 %*% t(bet_flu))
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  
  Z1b_hat <- result[[1]]
  Z1b_hat <- Z1b_hat[, c(1:m)]
  
  
  ## backscale
  Z1b_bs <- Z1b_hat
  for (w in 1:m)
  {
    Z1b_bs[,w] <- Z1b_hat[,w] * scales[w,1] + centers[w,1]
  }
  
  
  # estimate
  TX_boot[b] <- mean( ( (exp(Z1b_bs[M1==0])-1) - observed_deaths[M1==0]) / observed_deaths[M1==0])
  
}


permute_CI_95 <- quantile(TX_boot, c(0.025, 0.975))
permute_CI_99 <- quantile(TX_boot, c(0.005, 0.995))

permute_CI_95
permute_CI_99

# (2) Rotation-Debiasing CI

#####################
##### Step 1 ########
#####################


# sample splitting

se <- rep(0, n)
Z1d_est <- matrix(0, n, m)


for (r in 1:n)
{
  
  M_temp <- M_new
  Tstand_temp <- TM_stand
  C5_temp <- C5
  Vs_temp <- Vs
  Ve_temp <- Ve
  
  # {r}
  X0 <- M_temp[r,]
  I0 <- Tstand_temp[r,]
  C0 <- C5_temp[r]
  Vs_0 <- Vs_temp[r,]
  Ve_0 <- Ve_temp[r,]
  
  # remove {r}
  M_temp <- M_temp[-r,]
  Tstand_temp <- Tstand_temp[-r,]
  C5_temp <- C5_temp[-r]
  Vs_temp <- Vs_temp[-r,]
  Ve_temp <- Ve_temp[-r,]
  
  
  # sample 1
  X1 <- M_temp[c(1:(n/2-1)),]
  I1 <- Tstand_temp[c(1:(n/2-1)),]
  C1 <- C5_temp[c(1:(n/2-1))]
  Vs_1 <- Vs_temp[c(1:(n/2-1)),]
  Ve_1 <- Ve_temp[c(1:(n/2-1)),]
  
  
  
  # sample 2
  X2 <- M_temp[c((n/2):(n-1)),]
  I2 <- Tstand_temp[c((n/2):(n-1)),]
  C2 <- C5_temp[c((n/2):(n-1))]
  Vs_2 <- Vs_temp[c((n/2):(n-1)),]
  Ve_2 <- Ve_temp[c((n/2):(n-1)),]
  
  
  
  # Tensor Completion
  lambda <- sqrt(n)
  
  gam <- Variable(n/2-1, 1)
  delta <- Variable(m, 1)
  eta <- Variable(c, 1)
  bet <- Variable(m, 1)
  bet_flu <- Variable(m, 1)
  theta_start <- Variable(3, 1)
  theta_end <- Variable(4, 1)
  Z <- Variable(n/2-1, m*c)
  L <- Variable(n/2-1, m*c)
  objective <- Minimize( sum((I1[X1 == 1] - Z[X1 == 1])^2) + lambda * norm_nuc(L) )
  constraints <- list(Z[,6:8] == L[,6:8] + C1 %*% t(bet[6:8]) + matrix(rep(1, n/2-1)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + eta[1] + cbind(Vs_1[,1] * theta_start[1], Vs_1[,2] * theta_start[2], Vs_1[,3] * theta_start[3]) + cbind(Ve_1[,2] * theta_end[2], Ve_1[,3] * theta_end[3], Ve_1[,4] * theta_end[4]),
                      Z[,5] == L[,5] + C1 * bet[5] + matrix(rep(1, n/2-1)) * delta[5] + gam + eta[1] + Ve_1[,1] * theta_end[1],
                      Z[,1:4] == L[,1:4] + C1 %*% t(bet[1:4]) + matrix(rep(1, n/2-1)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + eta[1],
                      Z[,9:16] == L[,9:16] + matrix(rep(1, n/2-1)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[2],
                      Z[,17:24] == L[,17:24] + matrix(rep(1, n/2-1)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[3],
                      Z[,25:32] == L[,25:32] + matrix(rep(1, n/2-1)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[4] + C1 %*% t(bet_flu))
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  
  Z1_hat <- result[[1]]
  
  
  # SVD
  s <- svd(Z1_hat)
  
  U1 <- s$u
  S1 <- s$d
  V1 <- s$v
  
  J1 <- 1
  
  V1_t <- t(V1)
  V1_tilde <- matrix(V1_t[1:J1,], ncol = 1)
  
  
  ###################
  ##### Step 2 ######
  ###################
  
  # combine data
  
  Ic_1 <- rbind(I0, I2)
  Xc_1 <- rbind(X0, X2)

  
  # estimate Gamma
  Gamma1_hat <- matrix(0, length(Ic_1[,1]), J1)
  
  for (k in 1:length(Ic_1[,1]))
  {
    y_temp <- Ic_1[k,]
    x_temp <- Xc_1[k,]
    
    # lm 
    gamma1_tilde <- lm(y_temp[x_temp == 1] ~ V1_tilde[x_temp == 1] - 1)
    Gamma1_hat[k,] <- gamma1_tilde$coefficients
    
  }
  
  
  V1_hat <- matrix(0, nrow = m*c, ncol = J1)
  for (j in 1:(m*c))
  {
    y_temp <- Ic_1[,j]
    x_temp <- Xc_1[,j]
    
    # lm
    v1_temp <- lm(y_temp[x_temp == 1] ~ Gamma1_hat[x_temp == 1] - 1)
    V1_hat[j,] <- v1_temp$coefficients
    
  }
  
  
  ##################
  ##### Step 3 #####
  ##################
  
  ## repeat step 1
  
  # Tensor Completion
  lambda <- sqrt(n)
  
  gam <- Variable(n/2, 1)
  delta <- Variable(m, 1)
  eta <- Variable(c, 1)
  bet <- Variable(m, 1)
  bet_traffic <- Variable(m, 1)
  bet_flu <- Variable(m, 1)
  theta_start <- Variable(3, 1)
  theta_end <- Variable(4, 1)
  Z <- Variable(n/2, m*c)
  L <- Variable(n/2, m*c)
  objective <- Minimize( sum((I2[X2 == 1] - Z[X2 == 1])^2) + lambda * norm_nuc(L) )
  constraints <- list(Z[,6:8] == L[,6:8] + C2 %*% t(bet[6:8]) + matrix(rep(1, n/2)) %*% t(delta[6:8]) + gam %*% matrix(rep(1, 3), ncol=3) + eta[1] + cbind(Vs_2[,1] * theta_start[1], Vs_2[,2] * theta_start[2], Vs_2[,3] * theta_start[3]) + cbind(Ve_2[,2] * theta_end[2], Ve_2[,3] * theta_end[3], Ve_2[,4] * theta_end[4]),
                      Z[,5] == L[,5] + C2 * bet[5] + matrix(rep(1, n/2)) * delta[5] + gam + eta[1] + Ve_2[,1] * theta_end[1],
                      Z[,1:4] == L[,1:4] + C2 %*% t(bet[1:4]) + matrix(rep(1, n/2)) %*% t(delta[1:4]) + gam %*% matrix(rep(1, 4), ncol=4) + eta[1],
                      Z[,9:16] == L[,9:16] + matrix(rep(1, n/2)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[2],
                      Z[,17:24] == L[,17:24] + matrix(rep(1, n/2)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[3],
                      Z[,25:32] == L[,25:32] + matrix(rep(1, n/2)) %*% t(delta) + gam %*% matrix(rep(1, m), ncol=m) + eta[4] + C2 %*% t(bet_flu))
  problem <- Problem(objective, constraints)
  result <- solve(problem)
  
  Z2_hat <- result[[1]]
  
  
  # SVD
  s <- svd(Z2_hat)
  
  U2 <- s$u
  S2 <- s$d
  V2 <- s$v
  
  J2 <- 1
  
  V2_t <- t(V2)
  V2_tilde <- matrix(V2_t[1:J2,], ncol = 1)
  
  
  ## repeat step 2
  
  Ic_2 <- rbind(I0, I1)
  Xc_2 <- rbind(X0, X1)
  
  
  # estimate Gamma
  Gamma2_hat <- matrix(0, length(Ic_2[,1]), J2)
  
  for (k in 1:length(Ic_2[,1]))
  {
    y_temp <- Ic_2[k,]
    x_temp <- Xc_2[k,]
    
    # lm
    gamma2_tilde <- lm(y_temp[x_temp == 1] ~ V2_tilde[x_temp == 1] - 1)
    Gamma2_hat[k,] <- gamma2_tilde$coefficients
  }
  
  
  V2_hat <- matrix(0, nrow = m*c, ncol = J2)
  for (j in 1:(m*c))
  {
    y_temp <- Ic_2[,j]
    x_temp <- Xc_2[,j]
    
    # lm
    v2_temp <- lm(y_temp[x_temp == 1] ~ Gamma2_hat[x_temp == 1] - 1)
    V2_hat[j,] <- v2_temp$coefficients
  }
  
  
  ## calculate estimator for theta_1j
  
  theta_1j <- (Gamma1_hat[1,] * t(V1_hat) + Gamma2_hat[1,] * t(V2_hat))/2
  
  # g
  if (sum(1 - X0) == 0)
  {
    g <- 1 - X0
  }else
  {
    g <- (1 - X0) / sum(1 - X0)
  }
  

  ##############################################
  ##### Standard Errors ########################
  ##############################################
  
  # calculate sigma_hat
  
  sigma_hat <- (colSums((Ic_1 * Xc_1 - Xc_1 * (Gamma1_hat %*% t(V1_hat)))^2) +
                  colSums((Ic_2 * Xc_2 - Xc_2 * (Gamma2_hat %*% t(V2_hat)))^2))/n
  
  
  ## calculate s1
  
  s1_1 <- matrix(0, nrow = 1, ncol = m*c)
  s1_2 <- matrix(0, nrow = 1, ncol = m*c)
  
  for (j in 1:(m*c))
  {
    
    # calculate s1_1
    
    L1_j <- matrix(0, nrow = J1, ncol = J1)
    for (t1 in 1:length(Ic_1[,1]))
    {
      L_temp <- Xc_1[t1, j]^2 %*% (t(Gamma1_hat[t1,]) %*% Gamma1_hat[t1,])
      L1_j <- L1_j + L_temp
    }
    
    for (t2 in 1:length(Ic_1[,1]))
    {
      s1_1_temp <- sigma_hat[j] %*% (t(Gamma1_hat[1,]) %*% solve(L1_j) %*% t(Gamma1_hat[t2,]))^2 %*% Xc_1[t2,j]^2 %*% g[j]^2
      s1_1[j] <- s1_1[j] + s1_1_temp
    }
    
    # calculate s1_2
    
    L2_j <- matrix(0, nrow = J2, ncol = J2)
    for (t1 in 1:length(Ic_2[,1]))
    {
      L_temp <- Xc_1[t1, j]^2 %*% (t(Gamma2_hat[t1,]) %*% Gamma2_hat[t1,])
      L2_j <- L2_j + L_temp
    }
    
    for (t2 in 1:length(Ic_2[,1]))
    {
      s1_2_temp <- sigma_hat[j] %*% (t(Gamma2_hat[1,]) %*% solve(L2_j) %*% t(Gamma2_hat[t2,]))^2 %*% Xc_2[t2,j]^2 %*% g[j]^2
      s1_2[j] <- s1_2[j] + s1_2_temp
    }
    
  }
  
  s1 <- (sum(s1_1) + sum(s1_2))/4
  
  
  ## calculate s2
  
  s2_1 <- matrix(0, nrow = 1, ncol = m*c)
  s2_2 <- matrix(0, nrow = 1, ncol = m*c)
  
  for (j1 in 1:(m*c))
  {
    B1 <- matrix(0, nrow = J1, ncol = J1)
    B2 <- matrix(0, nrow = J2, ncol = J2)
    
    for (j2 in 1:(m*c))
    {
      B1_temp <- Xc_1[1,j2]^2 %*% (t(V1_hat[j2,]) %*% V1_hat[j2,])
      B1 <- B1 + B1_temp
      
      B2_temp <- Xc_2[1,j2]^2 %*% (t(V2_hat[j2,]) %*% V2_hat[j2,])
      B2 <- B2 + B2_temp
    }
    
    s2_1[j1] <- sigma_hat[j1] * Xc_1[1,j1]^2 %*% (V1_hat[j1,] %*% solve(B1) %*% t(V1_hat) %*% g)^2
    s2_2[j1] <- sigma_hat[j1] * Xc_2[1,j1]^2 %*% (V2_hat[j1,] %*% solve(B2) %*% t(V2_hat) %*% g)^2
    
  }
  
  s2 <- (sum(s2_1[1:8]) + sum(s2_2[1:8]))/2
  
  ## standard error
  se[r] <- sqrt(s1 + s2)
  Z1d_est[r, ] <- theta_1j[1:8]
}


## backscale

Z1d_bs <- Z1d_est
for (k in 1:m)
{
  Z1d_bs[,k] <- Z1d_est[,k] * scales[k,1] + centers[k,1]
}


TE_row <- rep(0, n)
for (i in 1:n)
{
  Z1d_bs_i <- Z1d_bs[i,]
  M1_i <- M1[i,]
  observed_deaths_i <- observed_deaths[i,]
  
  TE_row[i] <- mean( ( (exp(Z1d_bs_i[M1_i==0])-1) - observed_deaths_i[M1_i==0]) / observed_deaths_i[M1_i==0])
}
mean(na.omit(TE_row))





debias_CI_99 <- rep(0, 2)
debias_CI_95 <- rep(0, 2)


# (1) upper CI

# 99% CI
Z1d_bs <- Z1d_est
for (k in 1:m)
{
  Z1d_bs[,k] <- (Z1d_est[,k] + 2.576 *se) * scales[k,1] + centers[k,1]
}


TE_row_upper <- rep(0, n)
for (i in 1:n)
{
  Z1d_bs_i <- Z1d_bs[i,]
  M1_i <- M1[i,]
  observed_deaths_i <- observed_deaths[i,]
  
  TE_row_upper[i] <- mean( ( (exp(Z1d_bs_i[M1_i==0])-1) - observed_deaths_i[M1_i==0]) / observed_deaths_i[M1_i==0])
}
debias_CI_99[2] <- mean(na.omit(TE_row_upper))




# 95% CI
Z1d_bs <- Z1d_est
for (k in 1:m)
{
  Z1d_bs[,k] <- (Z1d_est[,k] + 1.96 *se) * scales[k,1] + centers[k,1]
}


TE_row_upper <- rep(0, n)
for (i in 1:n)
{
  Z1d_bs_i <- Z1d_bs[i,]
  M1_i <- M1[i,]
  observed_deaths_i <- observed_deaths[i,]
  
  TE_row_upper[i] <- mean( ( (exp(Z1d_bs_i[M1_i==0])-1) - observed_deaths_i[M1_i==0]) / observed_deaths_i[M1_i==0])
}
debias_CI_95[2] <- mean(na.omit(TE_row_upper))





# (2) lower

Z1d_bs <- Z1d_est
for (k in 1:m)
{
  Z1d_bs[,k] <- (Z1d_est[,k] - 2.576 *se) * scales[k,1] + centers[k,1]
}


TE_row_lower <- rep(0, n)
for (i in 1:n)
{
  Z1d_bs_i <- Z1d_bs[i,]
  M1_i <- M1[i,]
  observed_deaths_i <- observed_deaths[i,]
  
  TE_row_lower[i] <- mean( ( (exp(Z1d_bs_i[M1_i==0])-1) - observed_deaths_i[M1_i==0]) / observed_deaths_i[M1_i==0])
}
debias_CI_99[1] <- mean(na.omit(TE_row_lower))






Z1d_bs <- Z1d_est
for (k in 1:m)
{
  Z1d_bs[,k] <- (Z1d_est[,k] - 1.96 *se) * scales[k,1] + centers[k,1]
}


TE_row_lower <- rep(0, n)
for (i in 1:n)
{
  Z1d_bs_i <- Z1d_bs[i,]
  M1_i <- M1[i,]
  observed_deaths_i <- observed_deaths[i,]
  
  TE_row_lower[i] <- mean( ( (exp(Z1d_bs_i[M1_i==0])-1) - observed_deaths_i[M1_i==0]) / observed_deaths_i[M1_i==0])
}
debias_CI_95[1] <- mean(na.omit(TE_row_lower))


debias_CI_95
debias_CI_99



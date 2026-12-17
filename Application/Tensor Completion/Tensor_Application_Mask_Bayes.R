

library(pracma)
library(boot)
library(invgamma)
library(MASS)
library(statmod)

# setwd("/Users/zhangshixue/Library/CloudStorage/Dropbox/Mac (3)/Desktop/Tensor Data")

#########################################################
# Sampling from Von Mises-Fisher Distribution ###########
#########################################################

rvmf<-function(kmu) { 
  kap<-sqrt(sum(kmu^2)) ; mu<-kmu/kap
  m<-length(mu)
  if(m==1){ u<-rvmf.1(kap,mu) }
  if(m>1) { u<-rvmf.m(kap,mu) }
  u}

rvmf.m<-function(kap,mu) {
  m<-length(mu)
  b<-( -2*kap + (4*kap^2+(m-1)^2)^.5 )/(m-1)
  
  x0<-(1-b)/(1+b)
  c<- kap*x0 +(m-1)*log(1-x0^2)
  done<-F
  while(!done) {
    Z<-rbeta(1, (m-1)/2, (m-1)/2)
    W<-( 1-(1+b)*Z)/(1-(1-b)*Z)
    done<- (     kap*W+(m-1)*log(1-x0*W)-c > log(runif(1)) )
  }
  V<-rnorm(m-1) ;  V<-V/sqrt(sum(V^2))
  
  x1<-c((1-W^2)^.5*t(V),W)
  R<-cbind( Null(mu),mu)
  R%*%x1
}

rvmf.1<-function(kap,mu) {  (-1)^rbinom( 1,1,1/(1+exp(2*kap*mu))) }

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

X <- log(cdc_covariates)
Y <- log(observed_deaths + 1)
n <- 50
m <- 8
c <- 4

dims <- c(n, m, c)
T_temp <- array(rep(0, n*m*c), dims)
T_temp[,,2] <- tavg
T_temp[,,3] <- prcp
T_temp[,,4] <- log(flu_deaths + 1)

M <- array(rep(0, n*m*c), dims)
M[,,1] <-  1 - mask_policy_seasons
M[,,2] <- matrix(rep(1, n*m), ncol = m)
M[,,3] <- matrix(rep(1, n*m), ncol = m)
M[,,4] <- matrix(rep(1, n*m), ncol = m)

Y_obs <- Y * M[,,1]

# fill missing positions with column means
W_temp <- W <- 1 - M[,,1]
for (j in 1:m)
{
  Yj <- Y_obs[,j]
  W_temp[,j] <- matrix(W[,j] * mean(Yj[Yj != 0]), ncol =1)
}
T_temp[,,1] <- Y_temp <- Y_obs + W_temp

X5 <- matrix(X[,5])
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

# prior parameters calculation
TM_stand <- matrix(Tstand, ncol = m*c)
M_new <- matrix(M, ncol = m*c)
TM_obs <- TM_stand * M_new

nu0 <- 2

bet <- rnorm(m, mean = 0, sd = 1)
bet_flu <- rnorm(m, mean = 0, sd = 1)
gam <- rnorm(n, mean = 0, sd = 0.5)
delta <- rnorm(m, mean = 0, sd = 1)
eta <- rnorm(c, mean = 0, sd = 1)
theta_start <- rnorm(3, mean = 0, sd = 1)
theta_end <- rnorm(4, mean = 0, sd = 1)

# X5 (bet, bet_flu)
dims_1 <- c(n,m*c,m*c)
dims_2 <- c(n, 1, m*c)
X5_temp <- array(rep(0, n*(m*c)), dims_1)

for (j in 1:(m*c))
{
  zero_temp <- array(rep(0, n*(m*c)), dims_2)
  zero_temp[,,j] <- X5
  
  X5_temp[,,j] <- matrix(zero_temp, ncol = m*c)
}

# row effects (gam)
dims_1 <- c(n,m*c,n)
dims_2 <- c(n,m*c)
row_temp <- array(rep(0, n*(m*c)*n), dims_1)

for (i in 1:n)
{
  zero_temp <- array(rep(0, n*(m*c)), dims_2)
  zero_temp[i,] <- rep(1,m*c)
  
  row_temp[,,i] <- zero_temp
}

# column effects (delta)
dims_1 <- c(n,m*c,m)
dims_2 <- c(n,m)
column_temp <- array(rep(0, n*(m*c)*m), dims_1)

for (j in 1:m)
{
  zero_temp <- array(rep(0, n*m), dims_2)
  zero_temp[,j] <- rep(1,n)
  
  column_temp[,,j] <- rep(zero_temp,c)
}

# intercepts (eta)
dims_1 <- c(n,m*c,c)
dims_2 <- c(n,m*c)
intercept_temp <- array(rep(0, n*(m*c)*m), dims_1)

for (k in 1:c)
{
  zero_temp <- array(rep(0, n*(m*c)), dims_2)
  zero_temp[,(m*(k-1)+1):(m*k)] <- matrix(rep(1,n*m), ncol = m)
  
  intercept_temp[,,k] <- zero_temp
}

# Vs effects (theta_start)
dims_1 <- c(n,m*c,3)
dims_2 <- c(n,m*c)
Vs_temp <- array(rep(0, n*(m*c)*3), dims_1)

for (s in 1:3)
{
  zero_temp <- array(rep(0, n*(m*c)), dims_2)
  zero_temp[,(s+5)] <- Vs[,s]
  
  Vs_temp[,,s] <- zero_temp
}

# Ve effects (theta_end)
dims_1 <- c(n,m*c,4)
dims_2 <- c(n,m*c)
Ve_temp <- array(rep(0, n*(m*c)*4), dims_1)

for (e in 1:4)
{
  zero_temp <- array(rep(0, n*(m*c)), dims_2)
  zero_temp[,(e+4)] <- Ve[,e]
  
  Ve_temp[,,e] <- zero_temp
}

# initialize A

X5_effects <- matrix(0, nrow = n, ncol = (m*c))
for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet[j]}

X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu[j]}

row_effects <- matrix(0, nrow = n, ncol = (m*c))
for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam[i]}

column_effects <- matrix(0, nrow = n, ncol = (m*c))
for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta[j]}

intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta[k]}

Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start[s]}

Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end[s]}

A_initial <- TM_stand - X5_effects - X5_flu_effects - 
  row_effects - column_effects - intercept_effects - 
  Vs_effects - Ve_effects

s <- svd(A_initial)
U0 <- s$u
D0 <- s$d
V0 <- s$v

sigma_sq <- rep(0, min(n,m*c))

A0 <- D0[1] * matrix(U0[,1]) %*% t(V0[, 1])
sigma_sq[1] <- mean((A_initial - A0)^2) 

for (k in 2:min(n,m*c))
{
  A0 <- U0[,1:k] %*% diag(D0[1:k]) %*% t(V0[, 1:k])
  sigma_sq[k] <- mean((A_initial - A0)^2)
}

sigma0_sq <- mean(sigma_sq)
lambda0 <- min(n,m*c) * sqrt(sigma0_sq) / sum(abs(D0))

##############################################
# Bayesian Tensor Completion (Gibbs Sampler) #
##############################################

phi <- 1/sigma0_sq
lambda <- lambda0

bet_temp <- bet
bet_flu_temp <- bet_flu
gam_temp <- gam
delta_temp <- delta
eta_temp <- eta
theta_start_temp <- theta_start
theta_end_temp <- theta_end

K <- min(n, m*c) - 2
Uh <- U0[,1:K]
Dh <- D0[1:K]
Vh <- V0[,1:K]

tau_sq <- rexp(K, rate = 1/(2/lambda^2))

N <- 10000
TE <- rep(0, N)
log_post <- rep(0, N)


start_time <- Sys.time()
for (sim in 1:N)
{
  
  # sample phi
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  res <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects -
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh)
  
  phi_temp <- rgamma(1, shape = (nu0 + m*n + K)/2, 
                     rate = (nu0 * sigma0_sq + sum(res^2) + sum(Dh^2 / tau_sq))/2)
  
  
  # sample tau
  inv_tau_sq <- apply(matrix(Dh), 1, 
                      function(z) rinvgauss(1, mean = sqrt(lambda^2 / (z^2*phi_temp)), shape = lambda^2))
  
  tau_sq <- 1/inv_tau_sq
  
  # update lambda  
  lambda <- sqrt(2*K / sum(tau_sq))
  
  
  Theta <- Uh %*% diag(Dh) %*% t(Vh)
  # sample U, V, and D
  for (j in 1:K)
  {
    Eminusj <- res + Theta - Uh[, -j] %*% diag(Dh[-j]) %*% t(Vh[, -j])
    
    # sample U[,j]
    Nu <- Null(Uh[, -j])
    Uh[, j] <- Nu %*% rvmf( Dh[j] * t(Nu) %*% Eminusj %*% Vh[, j] * phi_temp)
    
    # sample V[, j]
    Nv <- Null(Vh[, -j])
    Vh[, j] <- Nv %*% rvmf( Dh[j] * t(Nv) %*% t(Eminusj) %*% Uh[, j] * phi_temp)
    
    # sample D[j,j]
    dj <- rnorm(1, mean = (Uh[, j] %*% Eminusj %*% Vh[, j]) / (1 + 1/tau_sq[j]),
                sd = sqrt(1 / (phi_temp + phi_temp/tau_sq[j])))
    Dh[j] <- dj
  }
  
  
  # update bet[1]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R1 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,1] * bet_temp[1]
  
  bet_temp[1] <- rnorm(1, mean = (phi_temp * sum(R1*X5_temp[,,1]))/(1.0 + sum(X5_temp[,,1]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,1]^2)*phi_temp)) )
  
  
  
  # update bet[2]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R2 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,2] * bet_temp[2]
  
  bet_temp[2] <- rnorm(1, mean = (phi_temp * sum(R2*X5_temp[,,2]))/(1.0 + sum(X5_temp[,,2]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,2]^2)*phi_temp)) )
  
  
  # update bet[3]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R3 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,3] * bet_temp[3]
  
  bet_temp[3] <- rnorm(1, mean = (phi_temp * sum(R3*X5_temp[,,3]))/(1.0 + sum(X5_temp[,,3]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,3]^2)*phi_temp)) )
  
  
  
  # update bet[4]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R4 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,4] * bet_temp[4]
  
  bet_temp[4] <- rnorm(1, mean = (phi_temp * sum(R4*X5_temp[,,4]))/(1.0 + sum(X5_temp[,,4]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,4]^2)*phi_temp)) )
  
  
  # update bet[5]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R5 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,5] * bet_temp[5]
  
  bet_temp[5] <- rnorm(1, mean = (phi_temp * sum(R5*X5_temp[,,5]))/(1.0 + sum(X5_temp[,,5]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,5]^2)*phi_temp)) )
  
  
  # update bet[6]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R6 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,6] * bet_temp[6]
  
  bet_temp[6] <- rnorm(1, mean = (phi_temp * sum(R6*X5_temp[,,6]))/(1.0 + sum(X5_temp[,,6]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,6]^2)*phi_temp)) )
  
  
  # update bet[7]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R7 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,7] * bet_temp[7]
  
  bet_temp[7] <- rnorm(1, mean = (phi_temp * sum(R7*X5_temp[,,7]))/(1.0 + sum(X5_temp[,,7]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,7]^2)*phi_temp)) )
  
  
  # update bet[8]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R8 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,8] * bet_temp[8]
  
  bet_temp[8] <- rnorm(1, mean = (phi_temp * sum(R8*X5_temp[,,8]))/(1.0 + sum(X5_temp[,,8]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(X5_temp[,,8]^2)*phi_temp)) )
  
  
  # update bet_flu[1]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R9 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+1)] * bet_flu_temp[1]
  
  bet_flu_temp[1] <- rnorm(1, mean = (phi_temp * sum(R9*X5_temp[,,(3*m+1)]))/(1.0 + sum(X5_temp[,,(3*m+1)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+1)]^2)*phi_temp)) )
  
  
  # update bet_flu[2]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R10 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+2)] * bet_flu_temp[2]
  
  bet_flu_temp[2] <- rnorm(1, mean = (phi_temp * sum(R10*X5_temp[,,(3*m+2)]))/(1.0 + sum(X5_temp[,,(3*m+2)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+2)]^2)*phi_temp)) )
  
  
  
  # update bet_flu[3]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R11 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+3)] * bet_flu_temp[3]
  
  bet_flu_temp[3] <- rnorm(1, mean = (phi_temp * sum(R11*X5_temp[,,(3*m+3)]))/(1.0 + sum(X5_temp[,,(3*m+3)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+3)]^2)*phi_temp)) )
  
  
  # update bet_flu[4]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R12 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+4)] * bet_flu_temp[4]
  
  bet_flu_temp[4] <- rnorm(1, mean = (phi_temp * sum(R12*X5_temp[,,(3*m+4)]))/(1.0 + sum(X5_temp[,,(3*m+4)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+4)]^2)*phi_temp)) )
  
  
  # update bet_flu[5]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R13 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+5)] * bet_flu_temp[5]
  
  bet_flu_temp[5] <- rnorm(1, mean = (phi_temp * sum(R13*X5_temp[,,(3*m+5)]))/(1.0 + sum(X5_temp[,,(3*m+5)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+5)]^2)*phi_temp)) )
  
  
  # update bet_flu[6]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R14 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+6)] * bet_flu_temp[6]
  
  bet_flu_temp[6] <- rnorm(1, mean = (phi_temp * sum(R14*X5_temp[,,(3*m+6)]))/(1.0 + sum(X5_temp[,,(3*m+6)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+6)]^2)*phi_temp)) )
  
  
  
  # update bet_flu[7]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R15 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+7)] * bet_flu_temp[7]
  
  bet_flu_temp[7] <- rnorm(1, mean = (phi_temp * sum(R15*X5_temp[,,(3*m+7)]))/(1.0 + sum(X5_temp[,,(3*m+7)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+7)]^2)*phi_temp)) )
  
  
  # update bet_flu[8]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R16 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    X5_temp[,,(3*m+8)] * bet_flu_temp[8]
  
  bet_flu_temp[8] <- rnorm(1, mean = (phi_temp * sum(R16*X5_temp[,,(3*m+8)]))/(1.0 + sum(X5_temp[,,(3*m+8)]^2)*phi_temp),
                           sd = sqrt(1/(1.0 + sum(X5_temp[,,(3*m+8)]^2)*phi_temp)) )
  
  
  # update delta[1] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R17 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,1] * delta_temp[1]
  
  delta_temp[1] <- rnorm(1, mean = (phi_temp * sum(R17*column_temp[,,1]))/(1.0 + sum(column_temp[,,1]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,1]^2)*phi_temp)) )
  
  
  # update delta[2] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R18 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,2] * delta_temp[2]
  
  delta_temp[2] <- rnorm(1, mean = (phi_temp * sum(R18*column_temp[,,2]))/(1.0 + sum(column_temp[,,2]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,2]^2)*phi_temp)) )
  
  
  # update delta[3] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R19 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,3] * delta_temp[3]
  
  delta_temp[3] <- rnorm(1, mean = (phi_temp * sum(R19*column_temp[,,3]))/(1.0 + sum(column_temp[,,3]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,3]^2)*phi_temp)) )
  
  
  # update delta[4] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R20 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,4] * delta_temp[4]
  
  delta_temp[4] <- rnorm(1, mean = (phi_temp * sum(R20*column_temp[,,4]))/(1.0 + sum(column_temp[,,4]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,4]^2)*phi_temp)) )
  
  
  # update delta[5] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R21 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,5] * delta_temp[5]
  
  delta_temp[5] <- rnorm(1, mean = (phi_temp * sum(R21*column_temp[,,5]))/(1.0 + sum(column_temp[,,5]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,5]^2)*phi_temp)) )
  
  
  # update delta[6] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R22 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,6] * delta_temp[6]
  
  delta_temp[6] <- rnorm(1, mean = (phi_temp * sum(R22*column_temp[,,6]))/(1.0 + sum(column_temp[,,6]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,6]^2)*phi_temp)) )
  
  
  # update delta[7] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R23 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,7] * delta_temp[7]
  
  delta_temp[7] <- rnorm(1, mean = (phi_temp * sum(R23*column_temp[,,7]))/(1.0 + sum(column_temp[,,7]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,7]^2)*phi_temp)) )
  
  
  
  # update delta[8] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R24 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    column_temp[,,8] * delta_temp[8]
  
  delta_temp[8] <- rnorm(1, mean = (phi_temp * sum(R24*column_temp[,,8]))/(1.0 + sum(column_temp[,,8]^2)*phi_temp),
                         sd = sqrt(1/(1.0 + sum(column_temp[,,8]^2)*phi_temp)) )
  
  
  
  
  # update eta[1] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R25 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    intercept_temp[,,1] * eta_temp[1]
  
  eta_temp[1] <- rnorm(1, mean = (phi_temp * sum(R25*intercept_temp[,,1]))/(1.0 + sum(intercept_temp[,,1]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(intercept_temp[,,1]^2)*phi_temp)) )
  
  
  # update eta[2] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R26 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    intercept_temp[,,2] * eta_temp[2]
  
  eta_temp[2] <- rnorm(1, mean = (phi_temp * sum(R26*intercept_temp[,,2]))/(1.0 + sum(intercept_temp[,,2]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(intercept_temp[,,2]^2)*phi_temp)) )
  
  
  # update eta[3] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R27 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    intercept_temp[,,3] * eta_temp[3]
  
  eta_temp[3] <- rnorm(1, mean = (phi_temp * sum(R27*intercept_temp[,,3]))/(1.0 + sum(intercept_temp[,,3]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(intercept_temp[,,3]^2)*phi_temp)) )
  
  
  # update eta[4] 
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R28 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    intercept_temp[,,4] * eta_temp[4]
  
  eta_temp[4] <- rnorm(1, mean = (phi_temp * sum(R28*intercept_temp[,,4]))/(1.0 + sum(intercept_temp[,,4]^2)*phi_temp),
                       sd = sqrt(1/(1.0 + sum(intercept_temp[,,4]^2)*phi_temp)) )
  
  
  
  
  # update theta_start[1]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R29 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Vs_temp[,,1] * theta_start_temp[1]
  
  theta_start_temp[1] <- rnorm(1, mean = (phi_temp * sum(R29*Vs_temp[,,1]))/(1.0 + sum(Vs_temp[,,1]^2)*phi_temp),
                               sd = sqrt(1/(1.0 + sum(Vs_temp[,,1]^2)*phi_temp)) )
  
  
  # update theta_start[2]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R30 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Vs_temp[,,2] * theta_start_temp[2]
  
  theta_start_temp[2] <- rnorm(1, mean = (phi_temp * sum(R30*Vs_temp[,,2]))/(1.0 + sum(Vs_temp[,,2]^2)*phi_temp),
                               sd = sqrt(1/(1.0 + sum(Vs_temp[,,2]^2)*phi_temp)) )
  
  
  # update theta_start[3]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R31 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Vs_temp[,,3] * theta_start_temp[3]
  
  theta_start_temp[3] <- rnorm(1, mean = (phi_temp * sum(R31*Vs_temp[,,3]))/(1.0 + sum(Vs_temp[,,3]^2)*phi_temp),
                               sd = sqrt(1/(1.0 + sum(Vs_temp[,,3]^2)*phi_temp)) )
  
  
  # update theta_end[1]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R32 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Ve_temp[,,1] * theta_end_temp[1]
  
  theta_end_temp[1] <- rnorm(1, mean = (phi_temp * sum(R32*Ve_temp[,,1]))/(1.0 + sum(Ve_temp[,,1]^2)*phi_temp),
                             sd = sqrt(1/(1.0 + sum(Ve_temp[,,1]^2)*phi_temp)) )
  
  
  # update theta_end[2]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R33 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Ve_temp[,,2] * theta_end_temp[2]
  
  theta_end_temp[2] <- rnorm(1, mean = (phi_temp * sum(R33*Ve_temp[,,2]))/(1.0 + sum(Ve_temp[,,2]^2)*phi_temp),
                             sd = sqrt(1/(1.0 + sum(Ve_temp[,,2]^2)*phi_temp)) )
  
  
  # update theta_end[3]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R34 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Ve_temp[,,3] * theta_end_temp[3]
  
  theta_end_temp[3] <- rnorm(1, mean = (phi_temp * sum(R34*Ve_temp[,,3]))/(1.0 + sum(Ve_temp[,,3]^2)*phi_temp),
                             sd = sqrt(1/(1.0 + sum(Ve_temp[,,3]^2)*phi_temp)) )
  
  
  # update theta_end[4]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R35 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    Ve_temp[,,4] * theta_end_temp[4]
  
  theta_end_temp[4] <- rnorm(1, mean = (phi_temp * sum(R35*Ve_temp[,,4]))/(1.0 + sum(Ve_temp[,,4]^2)*phi_temp),
                             sd = sqrt(1/(1.0 + sum(Ve_temp[,,4]^2)*phi_temp)) )
  
  # update gam[1]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R36 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,1] * gam_temp[1]
  
  gam_temp[1] <- rnorm(1, mean = (phi_temp * sum(R36*row_temp[,,1]))/(4.0 + sum(row_temp[,,1]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,1]^2)*phi_temp)) )
  
  
  # update gam[2]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R37 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,2] * gam_temp[2]
  
  gam_temp[2] <- rnorm(1, mean = (phi_temp * sum(R37*row_temp[,,2]))/(4.0 + sum(row_temp[,,2]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,2]^2)*phi_temp)) )
  
  
  # update gam[3]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R38 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,3] * gam_temp[3]
  
  gam_temp[3] <- rnorm(1, mean = (phi_temp * sum(R38*row_temp[,,3]))/(4.0 + sum(row_temp[,,3]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,3]^2)*phi_temp)) )
  
  
  # update gam[4]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R39 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,4] * gam_temp[4]
  
  gam_temp[4] <- rnorm(1, mean = (phi_temp * sum(R39*row_temp[,,4]))/(4.0 + sum(row_temp[,,4]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,4]^2)*phi_temp)) )
  
  
  # update gam[5]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R40 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,5] * gam_temp[5]
  
  gam_temp[5] <- rnorm(1, mean = (phi_temp * sum(R40*row_temp[,,5]))/(4.0 + sum(row_temp[,,5]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,5]^2)*phi_temp)) )
  
  
  # update gam[6]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R41 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,6] * gam_temp[6]
  
  gam_temp[6] <- rnorm(1, mean = (phi_temp * sum(R41*row_temp[,,6]))/(4.0 + sum(row_temp[,,6]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,6]^2)*phi_temp)) )
  
  
  # update gam[7]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R42 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,7] * gam_temp[7]
  
  gam_temp[7] <- rnorm(1, mean = (phi_temp * sum(R42*row_temp[,,7]))/(4.0 + sum(row_temp[,,7]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,7]^2)*phi_temp)) )
  
  
  # update gam[8]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R43 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,8] * gam_temp[8]
  
  gam_temp[8] <- rnorm(1, mean = (phi_temp * sum(R43*row_temp[,,8]))/(4.0 + sum(row_temp[,,8]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,8]^2)*phi_temp)) )
  
  
  
  # update gam[9]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R44 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,9] * gam_temp[9]
  
  gam_temp[9] <- rnorm(1, mean = (phi_temp * sum(R44*row_temp[,,9]))/(4.0 + sum(row_temp[,,9]^2)*phi_temp),
                       sd = sqrt(1/(4.0 + sum(row_temp[,,9]^2)*phi_temp)) )
  
  
  # update gam[10]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R45 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,10] * gam_temp[10]
  
  gam_temp[10] <- rnorm(1, mean = (phi_temp * sum(R45*row_temp[,,10]))/(4.0 + sum(row_temp[,,10]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,10]^2)*phi_temp)) )
  
  
  # update gam[11]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R46 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,11] * gam_temp[11]
  
  gam_temp[11] <- rnorm(1, mean = (phi_temp * sum(R46*row_temp[,,11]))/(4.0 + sum(row_temp[,,11]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,11]^2)*phi_temp)) )
  
  
  # update gam[12]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R47 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,12] * gam_temp[12]
  
  gam_temp[12] <- rnorm(1, mean = (phi_temp * sum(R47*row_temp[,,12]))/(4.0 + sum(row_temp[,,12]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,12]^2)*phi_temp)) )
  
  
  # update gam[13]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R48 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,13] * gam_temp[13]
  
  gam_temp[13] <- rnorm(1, mean = (phi_temp * sum(R48*row_temp[,,13]))/(4.0 + sum(row_temp[,,13]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,13]^2)*phi_temp)) )
  
  
  # update gam[14]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R49 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,14] * gam_temp[14]
  
  gam_temp[14] <- rnorm(1, mean = (phi_temp * sum(R49*row_temp[,,14]))/(4.0 + sum(row_temp[,,14]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,14]^2)*phi_temp)) )
  
  
  # update gam[15]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R50 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,15] * gam_temp[15]
  
  gam_temp[15] <- rnorm(1, mean = (phi_temp * sum(R50*row_temp[,,15]))/(4.0 + sum(row_temp[,,15]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,15]^2)*phi_temp)) )
  
  
  # update gam[16]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R51 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,16] * gam_temp[16]
  
  gam_temp[16] <- rnorm(1, mean = (phi_temp * sum(R51*row_temp[,,16]))/(4.0 + sum(row_temp[,,16]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,16]^2)*phi_temp)) )
  
  
  # update gam[17]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R52 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,17] * gam_temp[17]
  
  gam_temp[17] <- rnorm(1, mean = (phi_temp * sum(R52*row_temp[,,17]))/(4.0 + sum(row_temp[,,17]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,17]^2)*phi_temp)) )
  
  
  # update gam[18]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R53 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,18] * gam_temp[18]
  
  gam_temp[18] <- rnorm(1, mean = (phi_temp * sum(R53*row_temp[,,18]))/(4.0 + sum(row_temp[,,18]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,18]^2)*phi_temp)) )
  
  
  
  # update gam[19]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R54 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,19] * gam_temp[19]
  
  gam_temp[19] <- rnorm(1, mean = (phi_temp * sum(R54*row_temp[,,19]))/(4.0 + sum(row_temp[,,19]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,19]^2)*phi_temp)) )
  
  
  # update gam[20]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R55 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,20] * gam_temp[20]
  
  gam_temp[20] <- rnorm(1, mean = (phi_temp * sum(R55*row_temp[,,20]))/(4.0 + sum(row_temp[,,20]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,20]^2)*phi_temp)) )
  
  
  
  
  # update gam[21]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R56 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,21] * gam_temp[21]
  
  gam_temp[21] <- rnorm(1, mean = (phi_temp * sum(R56*row_temp[,,21]))/(4.0 + sum(row_temp[,,21]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,21]^2)*phi_temp)) )
  
  
  # update gam[22]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R57 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,22] * gam_temp[22]
  
  gam_temp[22] <- rnorm(1, mean = (phi_temp * sum(R57*row_temp[,,22]))/(4.0 + sum(row_temp[,,22]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,22]^2)*phi_temp)) )
  
  
  # update gam[23]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R58 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,23] * gam_temp[23]
  
  gam_temp[23] <- rnorm(1, mean = (phi_temp * sum(R58*row_temp[,,23]))/(4.0 + sum(row_temp[,,23]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,23]^2)*phi_temp)) )
  
  
  # update gam[24]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R59 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,24] * gam_temp[24]
  
  gam_temp[24] <- rnorm(1, mean = (phi_temp * sum(R59*row_temp[,,24]))/(4.0 + sum(row_temp[,,24]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,24]^2)*phi_temp)) )
  
  
  # update gam[25]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R60 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,25] * gam_temp[25]
  
  gam_temp[25] <- rnorm(1, mean = (phi_temp * sum(R60*row_temp[,,25]))/(4.0 + sum(row_temp[,,25]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,25]^2)*phi_temp)) )
  
  
  # update gam[26]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R61 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,26] * gam_temp[26]
  
  gam_temp[26] <- rnorm(1, mean = (phi_temp * sum(R61*row_temp[,,26]))/(4.0 + sum(row_temp[,,26]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,26]^2)*phi_temp)) )
  
  
  # update gam[27]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R62 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,27] * gam_temp[27]
  
  gam_temp[27] <- rnorm(1, mean = (phi_temp * sum(R62*row_temp[,,27]))/(4.0 + sum(row_temp[,,27]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,27]^2)*phi_temp)) )
  
  
  # update gam[28]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R63 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,28] * gam_temp[28]
  
  gam_temp[28] <- rnorm(1, mean = (phi_temp * sum(R63*row_temp[,,28]))/(4.0 + sum(row_temp[,,28]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,28]^2)*phi_temp)) )
  
  
  
  # update gam[29]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R64 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,29] * gam_temp[29]
  
  gam_temp[29] <- rnorm(1, mean = (phi_temp * sum(R64*row_temp[,,29]))/(4.0 + sum(row_temp[,,29]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,29]^2)*phi_temp)) )
  
  
  # update gam[30]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R65 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,30] * gam_temp[30]
  
  gam_temp[30] <- rnorm(1, mean = (phi_temp * sum(R65*row_temp[,,30]))/(4.0 + sum(row_temp[,,30]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,30]^2)*phi_temp)) )
  
  
  # update gam[31]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R66 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,31] * gam_temp[31]
  
  gam_temp[31] <- rnorm(1, mean = (phi_temp * sum(R66*row_temp[,,31]))/(4.0 + sum(row_temp[,,31]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,31]^2)*phi_temp)) )
  
  
  # update gam[32]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R67 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,32] * gam_temp[32]
  
  gam_temp[32] <- rnorm(1, mean = (phi_temp * sum(R67*row_temp[,,32]))/(4.0 + sum(row_temp[,,32]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,32]^2)*phi_temp)) )
  
  
  # update gam[33]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R68 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,33] * gam_temp[33]
  
  gam_temp[33] <- rnorm(1, mean = (phi_temp * sum(R68*row_temp[,,33]))/(4.0 + sum(row_temp[,,33]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,33]^2)*phi_temp)) )
  
  
  # update gam[34]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R69 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,34] * gam_temp[34]
  
  gam_temp[34] <- rnorm(1, mean = (phi_temp * sum(R69*row_temp[,,34]))/(4.0 + sum(row_temp[,,34]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,34]^2)*phi_temp)) )
  
  
  # update gam[35]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R70 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,35] * gam_temp[35]
  
  gam_temp[35] <- rnorm(1, mean = (phi_temp * sum(R70*row_temp[,,35]))/(4.0 + sum(row_temp[,,35]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,35]^2)*phi_temp)) )
  
  
  # update gam[36]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R71 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,36] * gam_temp[36]
  
  gam_temp[36] <- rnorm(1, mean = (phi_temp * sum(R71*row_temp[,,36]))/(4.0 + sum(row_temp[,,36]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,36]^2)*phi_temp)) )
  
  
  # update gam[37]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R72 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,37] * gam_temp[37]
  
  gam_temp[37] <- rnorm(1, mean = (phi_temp * sum(R72*row_temp[,,37]))/(4.0 + sum(row_temp[,,37]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,37]^2)*phi_temp)) )
  
  
  # update gam[38]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R73 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,38] * gam_temp[38]
  
  gam_temp[38] <- rnorm(1, mean = (phi_temp * sum(R73*row_temp[,,38]))/(4.0 + sum(row_temp[,,38]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,38]^2)*phi_temp)) )
  
  
  
  # update gam[39]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R74 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,39] * gam_temp[39]
  
  gam_temp[39] <- rnorm(1, mean = (phi_temp * sum(R74*row_temp[,,39]))/(4.0 + sum(row_temp[,,39]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,39]^2)*phi_temp)) )
  
  
  # update gam[40]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R75 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,40] * gam_temp[40]
  
  gam_temp[40] <- rnorm(1, mean = (phi_temp * sum(R75*row_temp[,,40]))/(4.0 + sum(row_temp[,,40]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,40]^2)*phi_temp)) )
  
  
  
  # update gam[41]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R76 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,41] * gam_temp[41]
  
  gam_temp[41] <- rnorm(1, mean = (phi_temp * sum(R76*row_temp[,,41]))/(4.0 + sum(row_temp[,,41]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,41]^2)*phi_temp)) )
  
  
  # update gam[42]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R77 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,42] * gam_temp[42]
  
  gam_temp[42] <- rnorm(1, mean = (phi_temp * sum(R77*row_temp[,,42]))/(4.0 + sum(row_temp[,,42]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,42]^2)*phi_temp)) )
  
  
  # update gam[43]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R78 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,43] * gam_temp[43]
  
  gam_temp[43] <- rnorm(1, mean = (phi_temp * sum(R78*row_temp[,,43]))/(4.0 + sum(row_temp[,,43]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,43]^2)*phi_temp)) )
  
  
  # update gam[44]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R79 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,44] * gam_temp[44]
  
  gam_temp[44] <- rnorm(1, mean = (phi_temp * sum(R79*row_temp[,,44]))/(4.0 + sum(row_temp[,,44]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,44]^2)*phi_temp)) )
  
  
  # update gam[45]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R80 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,45] * gam_temp[45]
  
  gam_temp[45] <- rnorm(1, mean = (phi_temp * sum(R80*row_temp[,,45]))/(4.0 + sum(row_temp[,,45]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,45]^2)*phi_temp)) )
  
  
  # update gam[46]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R81 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,46] * gam_temp[46]
  
  gam_temp[46] <- rnorm(1, mean = (phi_temp * sum(R81*row_temp[,,46]))/(4.0 + sum(row_temp[,,46]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,46]^2)*phi_temp)) )
  
  
  # update gam[47]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R82 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,47] * gam_temp[47]
  
  gam_temp[47] <- rnorm(1, mean = (phi_temp * sum(R82*row_temp[,,47]))/(4.0 + sum(row_temp[,,47]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,47]^2)*phi_temp)) )
  
  
  # update gam[48]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R83 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,48] * gam_temp[48]
  
  gam_temp[48] <- rnorm(1, mean = (phi_temp * sum(R83*row_temp[,,48]))/(4.0 + sum(row_temp[,,48]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,48]^2)*phi_temp)) )
  
  
  
  # update gam[49]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R84 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,49] * gam_temp[49]
  
  gam_temp[49] <- rnorm(1, mean = (phi_temp * sum(R84*row_temp[,,49]))/(4.0 + sum(row_temp[,,49]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,49]^2)*phi_temp)) )
  
  
  # update gam[50]
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  R85 <- TM_stand - X5_effects - X5_flu_effects -
    row_effects - column_effects - intercept_effects - 
    Vs_effects - Ve_effects - Uh %*% diag(Dh) %*% t(Vh) +
    row_temp[,,50] * gam_temp[50]
  
  gam_temp[50] <- rnorm(1, mean = (phi_temp * sum(R85*row_temp[,,50]))/(4.0 + sum(row_temp[,,50]^2)*phi_temp),
                        sd = sqrt(1/(4.0 + sum(row_temp[,,50]^2)*phi_temp)) )
  
  
  # update TM_stand
  X5_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_effects <- X5_effects + X5_temp[,,j] * bet_temp[j]}
  
  X5_flu_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){X5_flu_effects <- X5_flu_effects + X5_temp[,,(3*m+j)] * bet_flu_temp[j]}
  
  row_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(i in 1:n){row_effects <- row_effects + row_temp[,,i] * gam_temp[i]}
  
  column_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(j in 1:m){column_effects <- column_effects + column_temp[,,j] * delta_temp[j]}
  
  intercept_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(k in 1:c){intercept_effects <- intercept_effects + intercept_temp[,,k] * eta_temp[k]}
  
  Vs_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(s in 1:3){Vs_effects <- Vs_effects + Vs_temp[,,s] * theta_start_temp[s]}
  
  Ve_effects <- matrix(0, nrow = n, ncol = (m*c))
  for(e in 1:4){Vs_effects <- Ve_effects + Ve_temp[,,s] * theta_end_temp[s]}
  
  TM_stand <- (X5_effects + X5_flu_effects +
                 row_effects + column_effects + intercept_effects +
                 Vs_effects + Ve_effects +
                 Uh %*% diag(Dh) %*% t(Vh) + res) * (1 - M_new) + TM_obs * M_new
  
  Z <- array(c(TM_stand), dims)
  Zbackscale <- Z
  
  for (i in 1:c)
  {
    Zi <- Z[,,i]
    for (k in 1:m)
    {
      Zi[,k] <- Zi[,k] * scales[k,i] + centers[k,i]
    }
    Zbackscale[,,i] = Zi
  }
  
  M1 <- M[,,1]
  Z1bs <- Zbackscale[,,1]
  
  
  # treatment effects
  TE[sim] <- mean(( (exp(Z1bs[M1==0])-1) - observed_deaths[M1==0]) / observed_deaths[M1==0])
  
}

end_time <- Sys.time()
end_time - start_time


quantile(TE[5001:10000], c(0.025,0.975))
quantile(TE[5001:10000], c(0.005,0.995))




















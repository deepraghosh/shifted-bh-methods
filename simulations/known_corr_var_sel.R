library(psych)    ## for harmonic.mean
## install.packages("future.apply")  # Run once
library(future.apply)   ## for parallel computation
library(MASS)   ## for mvrnorm
library(nleqslv)  ## for nleqslv
library(dbh)    ## for fBH functions
library(ggplot2)    ## for ggplot
library(simstudy)   ## for genCorMat
library(Matrix)   ## for bdiag
library(parallel) ## for detectCores()
library(tidyr)    ## for pivot_longer()
library(dplyr)    ## for filter() and mutate()
library(pracma)   ## for eye() and eig()

### =========================
#### Correlation Matrix function ####
### =========================
corrFun = function(p, rho, prefix = NULL, factorNum, method){
  
  ####### Equi-correlation  ##########
  if(method == "Equi"){
    Sigma = matrix(rho,p,p)
    diag(Sigma) = 1
  }else if(method == "AR"){
    ####### Auto Regression  ##########
    Sigma = toeplitz(rho^(0:(p-1)))
  }else if(method == "IAR"){
    ####### Inverse Auto Regression  ##########
    U = toeplitz(rho^(0:(p-1)))
    Sigma = round(cov2cor(chol2inv(chol(U))),5)
    #Sigma = chol2inv(chol(U))
  }else if(method == "Random"){
    ####### Random  ##########
    #B = matrix(runif(p^2)*2-1, ncol=p)
    #U =  t(B) %*% B
    #Sigma = round(cov2cor(U),5)
    Sigma = randcorr(p = p)
  }else if(method == "Factor"){
    ####### Factor model  ##########
    B = matrix(0,p,factorNum)
    for (i in 1:factorNum){
      B[,i] = rnorm(p)
    }
    SigmaU = diag(0.5,p)
    U = B %*% t(B) + SigmaU
    Sigma = round(cov2cor(U),5)
  }else if(method == "Cluster"){
    #clust = as.vector(rmultinom(1, size = p, prob = rep(0.25,k)))
    clust = rep(p/factorNum,factorNum)
    r = runif(factorNum,0,0.5)
    RC = genCorMat(nvars = clust, rho = r, corstr = "cs", nclusters = factorNum)
    S = bdiag(RC)
    Sigma = as.matrix(S)
  }else if(method == "Sparse"){
    sparsity = .2
    # generate the symmetric sparsity mask
    library(pracma)
    mask = rand(p)
    mask = mask * (mask < 0.1)    ## change to 0.1 if not working
    mask[lower.tri(mask, diag = TRUE)] = 0
    mask = mask + t(mask) + eye(p)
    mask[mask > 0] = 1
    
    # generate the symmetric precision matrix
    theta = matrix(runif(p^2,-0.2,0.2), p)    #runif with 0.4 is good choice; change to 0.2 and 0.5 for small and big correlations
    theta[lower.tri(theta, diag = TRUE)] = 0
    theta = theta + t(theta) + eye(p)
    
    # apply the reqired sparsity
    theta = theta * mask
    # is.positive.definite(theta)
    
    # force it to be positive definite
    theta = theta - (min(eig(theta))-.1) * eye(p)
    
    # generate the correlation matrix
    Sigma = round(cov2cor(theta), 3)
  }else if(method == "Prefixed Corr 1"){
    ## chosen variables are related to every other variable
    # choosing the set of indices which will be correlated
    if(is.null(prefix) == TRUE){
      ind = sample(1:p, factorNum, replace=FALSE)
    }else{
      ind = prefix
    }
    
    # generate the symmetric sparsity mask
    mask = eye(p)
    for(i in 1:length(ind)){
      mask[ind[i],] = 1
      mask[,ind[i]] = 1
    }
    
    # generate the symmetric correlation matrix
    theta = matrix(runif(p^2,-0.5,0.5), nrow = p)
    theta[lower.tri(theta, diag = TRUE)] = 0
    theta = theta + t(theta) + eye(p)
    
    # apply the reqired sparsity
    theta = theta * mask
    # is.positive.definite(theta) 
    
    # force it to be positive definite
    theta = theta - (min(eig(theta))-.1) * eye(p)
    
    # generate the correlation matrix
    Sigma = round(cov2cor(theta), 3)
  }else if(method == "Prefixed Corr 3"){
    ## chosen variables are independent and remaining are correlated among themselves
    # choosing the set of indices which will be correlated
    if(is.null(prefix) == TRUE){
      ind = sample(1:p, factorNum, replace=FALSE)
    }else{
      ind = c(1:p)[-prefix]
    }
    
    # generate the symmetric sparsity mask
    mask = eye(p)
    for(i in 1:length(ind)){
      for(j in 1:length(ind)){
        mask[ind[i],ind[j]] = 1
        mask[ind[j],ind[i]] = 1
      }
    }
    
    # generate the symmetric correlation matrix
    theta = matrix(runif(p^2,-0.5,0.5), nrow = p)
    theta[lower.tri(theta, diag = TRUE)] = 0
    theta = theta + t(theta) + eye(p)
    
    # apply the reqired sparsity
    theta = theta * mask
    # is.positive.definite(theta) 
    
    # force it to be positive definite
    theta = theta - (min(eig(theta))-.1) * eye(p)
    
    # generate the correlation matrix
    Sigma = round(cov2cor(theta), 3)
  }else if(method == "Prefixed Corr 2"){
    ##### correlation matrix where prefixed number of variables have correlation ouside themselves
    # factorNum = 3
    # p =10
    # prefix = c(2,4,7)
    
    # choosing the set of indices which will be correlated
    if(is.null(prefix) == TRUE){
      ind = sample(1:p, factorNum, replace=FALSE)
    }else{
      ind = prefix
    }
    
    # generate the symmetric sparsity mask
    mask = eye(p)
    for(i in 1:length(ind)){
      for(j in 1:(p-length(ind))){
        mask[ind[i],(c(1:p)[-ind])[j]] = 1
        mask[(c(1:p)[-ind])[j],ind[i]] = 1
      }
    }
    
    # generate the symmetric correlation matrix
    theta = matrix(runif(p^2,-0.5,0.5), nrow = p)
    theta[lower.tri(theta, diag = TRUE)] = 0
    theta = theta + t(theta) + eye(p)
    
    # apply the reqired sparsity
    theta = theta * mask
    # is.positive.definite(theta) 
    
    # force it to be positive definite
    theta = theta - (min(eig(theta))-.1) * eye(p)
    
    # generate the correlation matrix
    Sigma = round(cov2cor(theta), 3)
  }else if(method == "IN-DNN"){
    ## chosen variables are related to every other variable
    # choosing the set of indices which will be correlated
    if(is.null(prefix) == TRUE){
      ind = sample(1:p, factorNum, replace=FALSE)
    }else{
      ind = prefix
    }
    
    # generate the symmetric sparsity mask 
    # p=10 , ind=c(3,5,7,9)
    mask = eye(p)
    for(i in 1:length(ind)){
      for(j in 1:length(ind)){
        mask[ind[i],ind[j]] = 1
        mask[ind[j],ind[i]] = 1
      }
    }
    
    # generate the symmetric equicorrelated matrix  rho=0.96238
    theta = matrix(rho,p,p)
    diag(theta) = 1
    
    # apply the reqired sparsity
    Sigma = theta * mask
  }
  return(Sigma)
}

# =======================
###  Inverse a matrix
# =======================
inv = function(x){
  return(chol2inv(chol(x)))
}

#### ========================
##### Testing Functions #####
#### ========================
fast_BH <- function(pvalue, alpha) {
  d <- length(pvalue)
  zero <- which(pvalue == 0)
  
  if (length(zero) > 0) {
    nz <- setdiff(seq_len(d), zero)
    sorted <- sort(pvalue[nz])
    n0 <- length(zero)
    
    ok <- which(sorted <= ((seq_along(sorted) + n0) * alpha / d))
    if (!length(ok)) return(zero)
    
    cutoff <- sorted[max(ok)]
    return(which(pvalue <= cutoff))
  }
  
  sorted <- sort(pvalue)
  ok <- which(sorted <= seq_len(d) * alpha / d)
  if (!length(ok)) return(NULL)
  
  cutoff <- sorted[max(ok)]
  which(pvalue <= cutoff)
}

fast_BY <- function(pvalue, alpha) {
  d <- length(pvalue)
  
  c_by <- log(d) - digamma(1) + 1 / (2 * d)
  cutoff_scale <- alpha / (c_by * d)
  
  o <- order(pvalue)
  sorted <- pvalue[o]
  
  pass <- sorted <= seq_len(d) * cutoff_scale
  r <- max(which(pass), 0)
  
  if (r == 0) {
    return(NULL)
  }
  
  threshold <- sorted[r]
  which(pvalue <= threshold)
}

fast_BH2 <- function(pvalue, a1) {
  d <- length(pvalue)
  
  zero <- which(pvalue == 0)
  n0 <- length(zero)
  
  if (n0 > 0) {
    nonzero <- pvalue[-zero]
    sorted <- sort(nonzero)
    
    crit <- (seq_along(sorted) + n0) * a1
    ok <- which(sorted <= crit)
    
    if (!length(ok)) {
      return(zero)
    }
    
    cutoff <- sorted[max(ok)]
    return(which(pvalue <= cutoff))
  }
  
  sorted <- sort(pvalue)
  
  crit <- seq_len(d) * a1
  ok <- which(sorted <= crit)
  
  if (!length(ok)) {
    return(NULL)
  }
  
  cutoff <- sorted[max(ok)]
  which(pvalue <= cutoff)
}

### =====================================
#### Necessary functions for calculating pvalues and thresholds ####
### =====================================

prepare_VS <- function(X) {
  n <- nrow(X)
  p <- ncol(X)
  S <- crossprod(X)
  
  # Faster than inv(S) for positive definite S
  invS <- chol2inv(chol(S))
  
  list(
    X = X,
    n = n,
    p = p,
    df = n - p,
    S = S,
    invS = invS,
    a_ii = diag(invS),
    diagS = diag(S)
  )
}

VS_GSBH_fast <- function(X, y, tau, cache = NULL) {
  if (is.null(cache)) cache <- prepare_VS(X)
  
  n <- cache$n
  p <- cache$p
  df <- cache$df
  S <- cache$S
  invS <- cache$invS
  a_ii <- cache$a_ii
  
  Xty <- crossprod(cache$X, y)
  beta_hat <- invS %*% Xty
  
  sigma_hat <- as.numeric(
    (sum(y^2) - crossprod(beta_hat, S %*% beta_hat)) / df
  )
  
  T2 <- as.numeric(beta_hat)^2 / (a_ii * sigma_hat)
  w1 <- 1 / a_ii
  
  list(
    P  = pf(T2,      df1 = 1, df2 = df, lower.tail = FALSE),
    P1 = pf(T2 / w1, df1 = 1, df2 = df, lower.tail = FALSE),
    P2 = pf(T2 / tau, df1 = 1, df2 = df, lower.tail = FALSE)
  )
}

a1_SBH1_VS_fast <- function(alpha, X, cache = NULL, tol = 1e-6) {
  if (is.null(cache)) cache <- prepare_VS(X)
  
  p <- cache$p
  df <- cache$df
  wi <- 1 / cache$a_ii
  tau <- sort(wi)
  
  qcrit <- qf(alpha / p, df1 = 1, df2 = df, lower.tail = FALSE)
  
  y_fun <- function(s) {
    sum(pf((wi / s) * qcrit, df1 = 1, df2 = df, lower.tail = FALSE))
  }
  
  # Find largest r such that y_fun(tau[r]) <= alpha
  lo <- 1L
  hi <- p
  
  while (lo < hi) {
    mid <- ceiling((lo + hi) / 2)
    
    if (y_fun(tau[mid]) <= alpha) {
      lo <- mid
    } else {
      hi <- mid - 1L
    }
  }
  
  r <- lo
  
  if (r == p) {
    s_star <- tau[p]
  } else {
    s_star <- uniroot(
      function(s) y_fun(s) - alpha,
      interval = c(tau[r], tau[r + 1]),
      tol = tol
    )$root
  }
  
  pf((1 / s_star) * qcrit, df1 = 1, df2 = df, lower.tail = FALSE)
}

H_VS_fast <- function(w, u, df) {
  pf(
    w * qf(u, df1 = 1, df2 = df, lower.tail = FALSE),
    df1 = 1,
    df2 = df,
    lower.tail = FALSE
  )
}

a1_GSBH_VS_fast <- function(tau, alpha, X, cache = NULL, err = 1e-6) {
  if (is.null(cache)) cache <- prepare_VS(X)
  
  d <- cache$p
  df <- cache$df
  
  w1 <- 1 / (cache$diagS * cache$a_ii)
  
  if (tau <= min(w1)) {
    return(
      pf(
        qf(alpha / d, df1 = 1, df2 = df, lower.tail = FALSE) / tau,
        df1 = 1,
        df2 = df,
        lower.tail = FALSE
      )
    )
  }
  
  high_idx <- tau > w1
  low_count <- sum(!high_idx)
  
  w_high <- w1[high_idx]
  tau_over_w_high <- tau / w_high
  
  upp_bd_fun <- function(x) {
    total <- 0
    
    if (length(w_high) > 0) {
      inner <- pf(
        tau_over_w_high * qf(d * x, df1 = 1, df2 = df, lower.tail = FALSE),
        df1 = 1,
        df2 = df,
        lower.tail = FALSE
      ) / d
      
      total <- total + sum(
        pf(
          w_high * qf(inner, df1 = 1, df2 = df, lower.tail = FALSE),
          df1 = 1,
          df2 = df,
          lower.tail = FALSE
        )
      )
    }
    
    if (low_count > 0) {
      total <- total + low_count * pf(
        tau * qf(x, df1 = 1, df2 = df, lower.tail = FALSE),
        df1 = 1,
        df2 = df,
        lower.tail = FALSE
      )
    }
    
    total
  }
  
  f <- function(x) upp_bd_fun(x) - alpha
  
  j <- 5
  while (f(10^(-j)) > 0) {
    j <- j + 1
  }
  
  lower <- 10^(-j)
  upper <- 10^(-j + 1)
  
  uniroot(f, interval = c(lower, upper), tol = err)$root
}

### ======================
#### Core Algorithms ####
### ======================

### ===================
#### Varying test sizes ####
### ===================

d_size = c(100, 150, 200, 250, 300)
n_size = d_size + 50
# K = c(0.5*p,0.4*p,0.3*p,0.2*p,0.1*p)
a = 0.5
## h = 1
rho = 0.5
alpha = 0.05
simN = 200
method = "Sparse"
# factorNum = p/4
sig = 2

FDP1 = matrix(0,nrow = simN, ncol = length(d_size))
Power1 = matrix(0,nrow = simN, ncol = length(d_size))
FDP2 = matrix(0,nrow = simN, ncol = length(d_size))
Power2 = matrix(0,nrow = simN, ncol = length(d_size))
FDP3 = matrix(0,nrow = simN, ncol = length(d_size))
Power3 = matrix(0,nrow = simN, ncol = length(d_size))
FDP4 = matrix(0,nrow = simN, ncol = length(d_size))
Power4 = matrix(0,nrow = simN, ncol = length(d_size))
FDP5 = matrix(0,nrow = simN, ncol = length(d_size))
Power5 = matrix(0,nrow = simN, ncol = length(d_size))
FDP6 = matrix(0,nrow = simN, ncol = length(d_size))
Power6 = matrix(0,nrow = simN, ncol = length(d_size))
FDP7 = matrix(0,nrow = simN, ncol = length(d_size))
Power7 = matrix(0,nrow = simN, ncol = length(d_size))
FDP8 = matrix(0,nrow = simN, ncol = length(d_size))
Power8 = matrix(0,nrow = simN, ncol = length(d_size))
FDP9 = matrix(0,nrow = simN, ncol = length(d_size))
Power9 = matrix(0,nrow = simN, ncol = length(d_size))
FDP10 = matrix(0,nrow = simN, ncol = length(d_size))
Power10 = matrix(0,nrow = simN, ncol = length(d_size))
FDP11 = matrix(0,nrow = simN, ncol = length(d_size))
Power11 = matrix(0,nrow = simN, ncol = length(d_size))
FDP12 = matrix(0,nrow = simN, ncol = length(d_size))
Power12 = matrix(0,nrow = simN, ncol = length(d_size))
for(no in 1:length(d_size)){ # no=4
  n = n_size[no]
  p = d_size[no]
  K = c(0.5*p,0.4*p,0.3*p,0.2*p,0.1*p)
  factorNum = p/5
  k = K[5]
  Sigma = corrFun(p, factorNum = factorNum, prefix = ind, rho = rho, method = method)

  
  for(sim in 1:simN){
    ind = sample(1:p, k, replace=FALSE)
    mu = rep(0,p)

    ## generate X all at once
    X <- mvrnorm(n = n, mu = mu, Sigma = Sigma)
    
    ## get beta
    beta <- numeric(p)
    beta[ind] <- a
    
    ## generate response
    y <- as.numeric(X %*% beta + rnorm(n, sd = sqrt(sig)))
    
    ## normalize columns of X
    col_norms <- sqrt(colSums(X^2))
    X_norm <- sweep(X, 2, col_norms, "/")
    
    ## compute S, inverse, w1, and lmin
    S <- crossprod(X)
    invS <- chol2inv(chol(S))   # faster than inv(S), if S is positive definite
    
    w1 <- 1 / (diag(S) * diag(invS))
    
    ## smallest eigenvalue only
    lmin <- min(eigen(cov2cor(invS), symmetric = TRUE, only.values = TRUE)$values)
    
    # ## OLS without lm()
    # S_norm <- crossprod(X_norm)
    # Xty_norm <- crossprod(X_norm, y)
    # 
    # beta_ols <- solve(S_norm, Xty_norm)
    # 
    # resid <- y - X_norm %*% beta_ols
    # sig_hat <- as.numeric(crossprod(resid) / (n - p))
    
    ## obtain p-values for SBH
    P = VS_GSBH_fast(X = X_norm, y = y, tau = 1)$P
    P1 = VS_GSBH_fast(X = X_norm, y = y, tau = 1)$P1
    P2 = VS_GSBH_fast(X = X_norm, y = y, tau = lmin)$P2
    P3 = VS_GSBH_fast(X = X_norm, y = y, tau = min(w1))$P2
    P4 = VS_GSBH_fast(X = X_norm, y = y, tau = max(w1))$P2
    P5 = VS_GSBH_fast(X = X_norm, y = y, tau = median(w1))$P2
    P6 = VS_GSBH_fast(X = X_norm, y = y, tau = mean(w1))$P2
    P7 = VS_GSBH_fast(X = X_norm, y = y, tau = geometric.mean(w1))$P2
    P8 = VS_GSBH_fast(X = X_norm, y = y, tau = harmonic.mean(w1))$P2
    
    ## obtain alpha1 s
    a1_SBH1 = a1_SBH1_VS_fast(alpha, X = X_norm)
    a1_SBH2 = a1_GSBH_VS_fast(tau = lmin, alpha, X = X_norm)
    a1_SBH3 = a1_GSBH_VS_fast(tau = min(w1), alpha, X = X_norm)
    a1_SBH4 = a1_GSBH_VS_fast(tau = max(w1), alpha, X = X_norm)
    a1_SBH5 = a1_GSBH_VS_fast(tau = median(w1), alpha, X = X_norm)
    a1_SBH6 = a1_GSBH_VS_fast(tau = mean(w1), alpha, X = X_norm)
    a1_SBH7 = a1_GSBH_VS_fast(tau = geometric.mean(w1), alpha, X = X_norm)
    a1_SBH8 = a1_GSBH_VS_fast(tau = harmonic.mean(w1), alpha, X = X_norm)
    
    
    ###########################################################################
    #### Define FDP and Power function
    ###########################################################################
    fdp = function(selected) sum(beta[selected] == 0) / max(1, length(selected))
    ttp = function (selected) sum(beta[selected]!=0) / max(1,k) 
    fnp = function(selected){
      if(is.null(selected)){
        return(sum(beta!=0)/max(1, p))
      }else{
        return(sum(beta[-selected]!=0)/max(1, p-length(selected)))}}
    ###########################################################################
    
    # =========================
    ####         SBH1 
    # =========================
    selected_SBH1 = fast_BH2(P1, a1_SBH1)
    # =========================
    ####         SBH2
    # =========================
    selected_SBH2 = fast_BH2(P2, a1_SBH2)
    # =========================
    ####         SBH3 
    # =========================
    selected_SBH3 = fast_BH2(P3, a1_SBH3)
    # =========================
    ####         SBH4 
    # =========================
    selected_SBH4 = fast_BH2(P4, a1_SBH4)
    # =========================
    ####         SBH5
    # =========================
    selected_SBH5 = fast_BH2(P5, a1_SBH5)
    # =========================
    ####         SBH6
    # =========================
    selected_SBH6 = fast_BH2(P6, a1_SBH6)
    # =========================
    ####         SBH7
    # =========================
    selected_SBH7 = fast_BH2(P7, a1_SBH7)
    # =========================
    ####         SBH6
    # =========================
    selected_SBH8 = fast_BH2(P8, a1_SBH8)
    
    
    # =========================
    #### BH method
    # =========================
    selected_BH = fast_BH(P, alpha)
    # =========================
    #### BY method
    # =========================
    selected_BY = fast_BY(P, alpha)
    
    # =========================
    ####      dBH method
    # =========================
    selected_dBH = dBH_lm(y = y, X = X_norm, side = "two", alpha = alpha,
                          gamma = 1, niter = 1, avals_type = "BH") $rejs
    # =========================
    #### dBY method
    # =========================
    selected_dBY = dBH_lm(y = y, X = X_norm, side = "two", alpha = alpha,
                          gamma = NULL, niter = 1, avals_type = "BH") $rejs
    
    ##### SBH1
    FDP1[sim,no] = fdp(selected = selected_SBH1)
    Power1[sim,no] = ttp(selected = selected_SBH1)
    ##### SBH2
    FDP2[sim,no] = fdp(selected = selected_SBH2)
    Power2[sim,no] = ttp(selected = selected_SBH2)
    ##### SBH3
    FDP3[sim,no] = fdp(selected = selected_SBH3)
    Power3[sim,no] = ttp(selected = selected_SBH3)
    ##### SBH4
    FDP4[sim,no] = fdp(selected = selected_SBH4)
    Power4[sim,no] = ttp(selected = selected_SBH4)
    ##### SBH5
    FDP5[sim,no] = fdp(selected = selected_SBH5)
    Power5[sim,no] = ttp(selected = selected_SBH5)
    ##### SBH6
    FDP6[sim,no] = fdp(selected = selected_SBH6)
    Power6[sim,no] = ttp(selected = selected_SBH6)
    ##### SBH7
    FDP7[sim,no] = fdp(selected = selected_SBH7)
    Power7[sim,no] = ttp(selected = selected_SBH7)
    ##### SBH8
    FDP8[sim,no] = fdp(selected = selected_SBH8)
    Power8[sim,no] = ttp(selected = selected_SBH8)
    ##### BH
    FDP9[sim,no] = fdp(selected = selected_BH)
    Power9[sim,no] = ttp(selected = selected_BH)
    ##### BY
    FDP10[sim,no] = fdp(selected = selected_BY)
    Power10[sim,no] = ttp(selected = selected_BY)
    ##### dBH
    FDP11[sim,no] = fdp(selected = selected_dBH)
    Power11[sim,no] = ttp(selected = selected_dBH)
    ##### dBY
    FDP12[sim,no] = fdp(selected = selected_dBY)
    Power12[sim,no] = ttp(selected = selected_dBY)
    
    
    
    if(sim == simN/5 & no == 1){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/2 & no == 1){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/5 & no == 2){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/2 & no == 2){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/5 & no == 3){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/2 & no == 3){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/5 & no == 4){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/2 & no == 4){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/5 & no == 5){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }else if(sim == simN/2 & no == 5){
      print(paste("Iteration is at step", sim, "and test number index", no))
    }
  }
}

### ==============================
#### Visual Representation with color #### 
### ==============================
df <- data.frame(
  a = d_size,
  Pow1 = colMeans(Power1),   Fdp1 = colMeans(FDP1),
  Pow2 = colMeans(Power2),   Fdp2 = colMeans(FDP2),
  Pow3 = colMeans(Power3),   Fdp3 = colMeans(FDP3),
  Pow4 = colMeans(Power4),   Fdp4 = colMeans(FDP4),
  Pow5 = colMeans(Power5),   Fdp5 = colMeans(FDP5),
  Pow6 = colMeans(Power6),   Fdp6 = colMeans(FDP6),
  Pow7 = colMeans(Power7),   Fdp7 = colMeans(FDP7),
  Pow8 = colMeans(Power8),   Fdp8 = colMeans(FDP8),
  Pow9 = colMeans(Power9),   Fdp9 = colMeans(FDP9),
  Pow10 = colMeans(Power10), Fdp10 = colMeans(FDP10),
  Pow11 = colMeans(Power11), Fdp11 = colMeans(FDP11),
  Pow12 = colMeans(Power12), Fdp12 = colMeans(FDP12)
)

df_long <- df |>
  pivot_longer(
    cols = -a,
    names_to = c("metric", "method_num"),
    names_pattern = "([A-Za-z]+)([0-9]+)",
    values_to = "value"
  ) |>
  mutate(
    method_num = as.integer(method_num),
    metric = recode(metric, Pow = "Power", Fdp = "FDR")
  )

plot_theme <- theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

pow1 <- df_long |>
  filter(metric == "Power") |>
  ggplot(aes(x = a, y = value, group = method_num)) +
  geom_line(
    aes(color = method_num),
    linetype = "longdash"
  ) +
  geom_point(
    aes(color = method_num, shape = method_num),
    size = 2.7
  ) +
  scale_color_identity() +
  scale_shape_identity() +
  labs(
    x = "Number of tests",
    y = "Simulated power"
  ) +
  plot_theme

fdp1 <- df_long |>
  filter(metric == "FDR") |>
  ggplot(aes(x = a, y = value, group = method_num)) +
  geom_line(
    aes(color = method_num),
    linetype = "longdash"
  ) +
  geom_point(
    aes(color = method_num, shape = method_num),
    size = 2.7
  ) +
  geom_line(
    aes(y = alpha),
    color = "black",
    linewidth = 0.9
  ) +
  scale_color_identity() +
  scale_shape_identity() +
  labs(
    x = "Number of tests",
    y = "Simulated FDR"
  ) +
  plot_theme

# ### ==============================
# ### Visual Representation on Greyscale
# ### ==============================
# df <- data.frame(
#   a = d_size,
#   Pow1 = colMeans(Power1),   Fdp1 = colMeans(FDP1),
#   Pow2 = colMeans(Power2),   Fdp2 = colMeans(FDP2),
#   Pow3 = colMeans(Power3),   Fdp3 = colMeans(FDP3),
#   Pow4 = colMeans(Power4),   Fdp4 = colMeans(FDP4),
#   Pow5 = colMeans(Power5),   Fdp5 = colMeans(FDP5),
#   Pow6 = colMeans(Power6),   Fdp6 = colMeans(FDP6),
#   Pow7 = colMeans(Power7),   Fdp7 = colMeans(FDP7),
#   Pow8 = colMeans(Power8),   Fdp8 = colMeans(FDP8),
#   Pow9 = colMeans(Power9),   Fdp9 = colMeans(FDP9),
#   Pow10 = colMeans(Power10), Fdp10 = colMeans(FDP10),
#   Pow11 = colMeans(Power11), Fdp11 = colMeans(FDP11),
#   Pow12 = colMeans(Power12), Fdp12 = colMeans(FDP12)
# )
# 
# df_long <- df |>
#   pivot_longer(
#     cols = -a,
#     names_to = c("metric", "method_num"),
#     names_pattern = "([A-Za-z]+)([0-9]+)",
#     values_to = "value"
#   ) |>
#   mutate(
#     method_num = as.integer(method_num),
#     metric = recode(metric, Pow = "Power", Fdp = "FDR")
#   )
# 
# plot_theme <- theme_bw(base_size = 14) +
#   theme(
#     plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
#     axis.title = element_text(face = "bold"),
#     axis.text = element_text(color = "black"),
#     panel.grid.minor = element_blank(),
#     legend.position = "none"
#   )
# 
# pow1 <- df_long |>
#   filter(metric == "Power") |>
#   ggplot(aes(x = a, y = value, group = method_num)) +
#   geom_line(
#     aes(color = method_num),
#     linetype = "longdash"
#   ) +
#   geom_point(
#     aes(color = method_num, shape = method_num),
#     size = 2.7
#   ) +
#   scale_color_gradient(low = "gray75", high = "black") +
#   scale_shape_identity() +
#   labs(
#     title = paste(method),
#     x = "Number of tests",
#     y = "Simulated power"
#   ) +
#   plot_theme
# 
# fdp1 <- df_long |>
#   filter(metric == "FDR") |>
#   ggplot(aes(x = a, y = value, group = method_num)) +
#   geom_line(
#     aes(color = method_num),
#     linetype = "longdash"
#   ) +
#   geom_point(
#     aes(color = method_num, shape = method_num),
#     size = 2.7
#   ) +
#   geom_line(
#     aes(y = alpha),
#     color = "black",
#     linewidth = 0.9
#   ) +
#   scale_color_gradient(low = "gray75", high = "black") +
#   scale_shape_identity() +
#   labs(
#     title = paste(method),
#     x = "Number of tests",
#     y = "Simulated FDR"
#   ) +
#   plot_theme

### =============
## Notes 
### ============

### less powerful when null proportion decreases, i.e. K[1], or K[2] is used
### less powerful than dBY when signal strength increases a lot i.e. 4,5 is used
### signal strength a = 2 and proportion K[5] is used for simulations with varying number of tests

### ===================
#### Varying null proportions ####
### ===================
d_size = c(100, 150, 200, 250, 300)
p <- d_size[1]
n_size = d_size + 50
n <- n_size[1]
K = c(0.5*p,0.4*p,0.3*p,0.2*p,0.1*p)
a = 0.5
## h = 1
rho = 0.5
alpha = 0.05
simN = 200
method = "Cluster"
factorNum = p/5
sig = 2
Sigma = corrFun(p, factorNum = factorNum, prefix = ind, rho = rho, method = method)


FDP1 = matrix(0,nrow = simN, ncol = length(K))
Power1 = matrix(0,nrow = simN, ncol = length(K))
FDP2 = matrix(0,nrow = simN, ncol = length(K))
Power2 = matrix(0,nrow = simN, ncol = length(K))
FDP3 = matrix(0,nrow = simN, ncol = length(K))
Power3 = matrix(0,nrow = simN, ncol = length(K))
FDP4 = matrix(0,nrow = simN, ncol = length(K))
Power4 = matrix(0,nrow = simN, ncol = length(K))
FDP5 = matrix(0,nrow = simN, ncol = length(K))
Power5 = matrix(0,nrow = simN, ncol = length(K))
FDP6 = matrix(0,nrow = simN, ncol = length(K))
Power6 = matrix(0,nrow = simN, ncol = length(K))
FDP7 = matrix(0,nrow = simN, ncol = length(K))
Power7 = matrix(0,nrow = simN, ncol = length(K))
FDP8 = matrix(0,nrow = simN, ncol = length(K))
Power8 = matrix(0,nrow = simN, ncol = length(K))
FDP9 = matrix(0,nrow = simN, ncol = length(K))
Power9 = matrix(0,nrow = simN, ncol = length(K))
FDP10 = matrix(0,nrow = simN, ncol = length(K))
Power10 = matrix(0,nrow = simN, ncol = length(K))
FDP11 = matrix(0,nrow = simN, ncol = length(K))
Power11 = matrix(0,nrow = simN, ncol = length(K))
FDP12 = matrix(0,nrow = simN, ncol = length(K))
Power12 = matrix(0,nrow = simN, ncol = length(K))
for(no in 1:length(K)){ #h=1
  k <- K[no]
  for(sim in 1:simN){
    mu <- rep(0,p)
    
    ## generate X all at once
    X <- mvrnorm(n = n, mu = mu, Sigma = Sigma)
    
    ## get beta
    beta <- numeric(p)
    ind <- sample(1:p, k, replace=FALSE)
    beta[ind] <- a
    
    ## generate response
    y <- as.numeric(X %*% beta + rnorm(n, sd = sqrt(sig)))
    
    ## normalize columns of X
    col_norms <- sqrt(colSums(X^2))
    X_norm <- sweep(X, 2, col_norms, "/")
    
    ## compute S, inverse, w1, and lmin
    S <- crossprod(X)
    invS <- chol2inv(chol(S))   # faster than inv(S), if S is positive definite
    
    w1 <- 1 / (diag(S) * diag(invS))
    
    ## smallest eigenvalue only
    lmin <- min(eigen(cov2cor(invS), symmetric = TRUE, only.values = TRUE)$values)
    
    # ## OLS without lm()
    # S_norm <- crossprod(X_norm)
    # Xty_norm <- crossprod(X_norm, y)
    # 
    # beta_ols <- solve(S_norm, Xty_norm)
    # 
    # resid <- y - X_norm %*% beta_ols
    # sig_hat <- as.numeric(crossprod(resid) / (n - p))
    
    ## obtain p-values for SBH
    P = VS_GSBH_fast(X = X_norm, y = y, tau = 1)$P
    P1 = VS_GSBH_fast(X = X_norm, y = y, tau = 1)$P1
    P2 = VS_GSBH_fast(X = X_norm, y = y, tau = lmin)$P2
    P3 = VS_GSBH_fast(X = X_norm, y = y, tau = min(w1))$P2
    P4 = VS_GSBH_fast(X = X_norm, y = y, tau = max(w1))$P2
    P5 = VS_GSBH_fast(X = X_norm, y = y, tau = median(w1))$P2
    P6 = VS_GSBH_fast(X = X_norm, y = y, tau = mean(w1))$P2
    P7 = VS_GSBH_fast(X = X_norm, y = y, tau = geometric.mean(w1))$P2
    P8 = VS_GSBH_fast(X = X_norm, y = y, tau = harmonic.mean(w1))$P2
    
    ## obtain alpha1 s
    a1_SBH1 = a1_SBH1_VS_fast(alpha, X = X_norm)
    a1_SBH2 = a1_GSBH_VS_fast(tau = lmin, alpha, X = X_norm)
    a1_SBH3 = a1_GSBH_VS_fast(tau = min(w1), alpha, X = X_norm)
    a1_SBH4 = a1_GSBH_VS_fast(tau = max(w1), alpha, X = X_norm)
    a1_SBH5 = a1_GSBH_VS_fast(tau = median(w1), alpha, X = X_norm)
    a1_SBH6 = a1_GSBH_VS_fast(tau = mean(w1), alpha, X = X_norm)
    a1_SBH7 = a1_GSBH_VS_fast(tau = geometric.mean(w1), alpha, X = X_norm)
    a1_SBH8 = a1_GSBH_VS_fast(tau = harmonic.mean(w1), alpha, X = X_norm)
    
    
    ###########################################################################
    #### Define FDP and Power function
    ###########################################################################
    fdp = function(selected) sum(beta[selected] == 0) / max(1, length(selected))
    ttp = function (selected) sum(beta[selected]!=0) / max(1,k) 
    fnp = function(selected){
      if(is.null(selected)){
        return(sum(beta!=0)/max(1, p))
      }else{
        return(sum(beta[-selected]!=0)/max(1, p-length(selected)))}}
    ###########################################################################
    
    # =========================
    ####         SBH1 
    # =========================
    selected_SBH1 = fast_BH2(P1, a1_SBH1)
    # =========================
    ####         SBH2
    # =========================
    selected_SBH2 = fast_BH2(P2, a1_SBH2)
    # =========================
    ####         SBH3 
    # =========================
    selected_SBH3 = fast_BH2(P3, a1_SBH3)
    # =========================
    ####         SBH4 
    # =========================
    selected_SBH4 = fast_BH2(P4, a1_SBH4)
    # =========================
    ####         SBH5
    # =========================
    selected_SBH5 = fast_BH2(P5, a1_SBH5)
    # =========================
    ####         SBH6
    # =========================
    selected_SBH6 = fast_BH2(P6, a1_SBH6)
    # =========================
    ####         SBH7
    # =========================
    selected_SBH7 = fast_BH2(P7, a1_SBH7)
    # =========================
    ####         SBH6
    # =========================
    selected_SBH8 = fast_BH2(P8, a1_SBH8)
    
    
    # =========================
    #### BH method
    # =========================
    selected_BH = fast_BH(P, alpha)
    # =========================
    #### BY method
    # =========================
    selected_BY = fast_BY(P, alpha)
    
    # =========================
    ####      dBH method
    # =========================
    selected_dBH = dBH_lm(y = y, X = X_norm, side = "two", alpha = alpha,
                          gamma = 1, niter = 1, avals_type = "BH") $rejs
    # =========================
    #### dBY method
    # =========================
    selected_dBY = dBH_lm(y = y, X = X_norm, side = "two", alpha = alpha,
                          gamma = NULL, niter = 1, avals_type = "BH") $rejs
    
    ##### SBH1
    FDP1[sim,no] = fdp(selected = selected_SBH1)
    Power1[sim,no] = ttp(selected = selected_SBH1)
    ##### SBH2
    FDP2[sim,no] = fdp(selected = selected_SBH2)
    Power2[sim,no] = ttp(selected = selected_SBH2)
    ##### SBH3
    FDP3[sim,no] = fdp(selected = selected_SBH3)
    Power3[sim,no] = ttp(selected = selected_SBH3)
    ##### SBH4
    FDP4[sim,no] = fdp(selected = selected_SBH4)
    Power4[sim,no] = ttp(selected = selected_SBH4)
    ##### SBH5
    FDP5[sim,no] = fdp(selected = selected_SBH5)
    Power5[sim,no] = ttp(selected = selected_SBH5)
    ##### SBH6
    FDP6[sim,no] = fdp(selected = selected_SBH6)
    Power6[sim,no] = ttp(selected = selected_SBH6)
    ##### SBH7
    FDP7[sim,no] = fdp(selected = selected_SBH7)
    Power7[sim,no] = ttp(selected = selected_SBH7)
    ##### SBH8
    FDP8[sim,no] = fdp(selected = selected_SBH8)
    Power8[sim,no] = ttp(selected = selected_SBH8)
    ##### BH
    FDP9[sim,no] = fdp(selected = selected_BH)
    Power9[sim,no] = ttp(selected = selected_BH)
    ##### BY
    FDP10[sim,no] = fdp(selected = selected_BY)
    Power10[sim,no] = ttp(selected = selected_BY)
    ##### dBH
    FDP11[sim,no] = fdp(selected = selected_dBH)
    Power11[sim,no] = ttp(selected = selected_dBH)
    ##### dBY
    FDP12[sim,no] = fdp(selected = selected_dBY)
    Power12[sim,no] = ttp(selected = selected_dBY)
    
    
    
    if(sim == simN/5 & no == 1){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/2 & no == 1){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/5 & no == 2){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/2 & no == 2){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/5 & no == 3){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/2 & no == 3){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/5 & no == 4){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/2 & no == 4){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/5 & no == 5){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }else if(sim == simN/2 & no == 5){
      print(paste("Iteration is at step", sim, "and null proportion index", no))
    }
  }
}

### ==============================
#### Visual Representation with color #### 
### ==============================
df <- data.frame(
  a = 1 - K / p,
  Pow1 = colMeans(Power1),   Fdp1 = colMeans(FDP1),
  Pow2 = colMeans(Power2),   Fdp2 = colMeans(FDP2),
  Pow3 = colMeans(Power3),   Fdp3 = colMeans(FDP3),
  Pow4 = colMeans(Power4),   Fdp4 = colMeans(FDP4),
  Pow5 = colMeans(Power5),   Fdp5 = colMeans(FDP5),
  Pow6 = colMeans(Power6),   Fdp6 = colMeans(FDP6),
  Pow7 = colMeans(Power7),   Fdp7 = colMeans(FDP7),
  Pow8 = colMeans(Power8),   Fdp8 = colMeans(FDP8),
  Pow9 = colMeans(Power9),   Fdp9 = colMeans(FDP9),
  Pow10 = colMeans(Power10), Fdp10 = colMeans(FDP10),
  Pow11 = colMeans(Power11), Fdp11 = colMeans(FDP11),
  Pow12 = colMeans(Power12), Fdp12 = colMeans(FDP12)
)

df_long <- df |>
  pivot_longer(
    cols = -a,
    names_to = c("metric", "method_num"),
    names_pattern = "([A-Za-z]+)([0-9]+)",
    values_to = "value"
  ) |>
  mutate(
    method_num = as.integer(method_num),
    metric = recode(metric, Pow = "Power", Fdp = "FDR")
  )

plot_theme <- theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

pow1 <- df_long |>
  filter(metric == "Power") |>
  ggplot(aes(x = a, y = value, group = method_num)) +
  geom_line(
    aes(color = method_num),
    linetype = "longdash"
  ) +
  geom_point(
    aes(color = method_num, shape = method_num),
    size = 2.7
  ) +
  scale_color_identity() +
  scale_shape_identity() +
  labs(
    x = "Proportion of nulls",
    y = "Simulated power"
  ) +
  plot_theme

fdp1 <- df_long |>
  filter(metric == "FDR") |>
  ggplot(aes(x = a, y = value, group = method_num)) +
  geom_line(
    aes(color = method_num),
    linetype = "longdash"
  ) +
  geom_point(
    aes(color = method_num, shape = method_num),
    size = 2.7
  ) +
  geom_line(
    aes(y = alpha),
    color = "black",
    linewidth = 0.9
  ) +
  scale_color_identity() +
  scale_shape_identity() +
  labs(
    x = "Proportion of nulls",
    y = "Simulated FDR"
  ) +
  plot_theme

# ### ==============================
# ### Visual Representation on Greyscale
# ### ==============================
# df <- data.frame(
#   a = d_size,
#   Pow1 = colMeans(Power1),   Fdp1 = colMeans(FDP1),
#   Pow2 = colMeans(Power2),   Fdp2 = colMeans(FDP2),
#   Pow3 = colMeans(Power3),   Fdp3 = colMeans(FDP3),
#   Pow4 = colMeans(Power4),   Fdp4 = colMeans(FDP4),
#   Pow5 = colMeans(Power5),   Fdp5 = colMeans(FDP5),
#   Pow6 = colMeans(Power6),   Fdp6 = colMeans(FDP6),
#   Pow7 = colMeans(Power7),   Fdp7 = colMeans(FDP7),
#   Pow8 = colMeans(Power8),   Fdp8 = colMeans(FDP8),
#   Pow9 = colMeans(Power9),   Fdp9 = colMeans(FDP9),
#   Pow10 = colMeans(Power10), Fdp10 = colMeans(FDP10),
#   Pow11 = colMeans(Power11), Fdp11 = colMeans(FDP11),
#   Pow12 = colMeans(Power12), Fdp12 = colMeans(FDP12)
# )
# 
# df_long <- df |>
#   pivot_longer(
#     cols = -a,
#     names_to = c("metric", "method_num"),
#     names_pattern = "([A-Za-z]+)([0-9]+)",
#     values_to = "value"
#   ) |>
#   mutate(
#     method_num = as.integer(method_num),
#     metric = recode(metric, Pow = "Power", Fdp = "FDR")
#   )
# 
# plot_theme <- theme_bw(base_size = 14) +
#   theme(
#     plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
#     axis.title = element_text(face = "bold"),
#     axis.text = element_text(color = "black"),
#     panel.grid.minor = element_blank(),
#     legend.position = "none"
#   )
# 
# pow1 <- df_long |>
#   filter(metric == "Power") |>
#   ggplot(aes(x = a, y = value, group = method_num)) +
#   geom_line(
#     aes(color = method_num),
#     linetype = "longdash"
#   ) +
#   geom_point(
#     aes(color = method_num, shape = method_num),
#     size = 2.7
#   ) +
#   scale_color_gradient(low = "gray75", high = "black") +
#   scale_shape_identity() +
#   labs(
#     title = paste(method),
#     x = "Number of tests",
#     y = "Simulated power"
#   ) +
#   plot_theme
# 
# fdp1 <- df_long |>
#   filter(metric == "FDR") |>
#   ggplot(aes(x = a, y = value, group = method_num)) +
#   geom_line(
#     aes(color = method_num),
#     linetype = "longdash"
#   ) +
#   geom_point(
#     aes(color = method_num, shape = method_num),
#     size = 2.7
#   ) +
#   geom_line(
#     aes(y = alpha),
#     color = "black",
#     linewidth = 0.9
#   ) +
#   scale_color_gradient(low = "gray75", high = "black") +
#   scale_shape_identity() +
#   labs(
#     title = paste(method),
#     x = "Number of tests",
#     y = "Simulated FDR"
#   ) +
#   plot_theme

## ==========
# Notes
## ==========

### choose test size = 100 and change null proportions to larger fractions than previous section
### signal strength = 2

# ## ===================
# ## # Varying signals ####
# ## ===================
# ### =========================
# # Correlation Matrix function
# ### =========================
# corrFun = function(p, rho, prefix = NULL, factorNum, method){
# 
#   ####### Equi-correlation  ##########
#   if(method == "Equi"){
#     Sigma = matrix(rho,p,p)
#     diag(Sigma) = 1
#   }else if(method == "AR"){
#     ####### Auto Regression  ##########
#     Sigma = toeplitz(rho^(0:(p-1)))
#   }else if(method == "IAR"){
#     ####### Inverse Auto Regression  ##########
#     U = toeplitz(rho^(0:(p-1)))
#     Sigma = round(cov2cor(chol2inv(chol(U))),5)
#     #Sigma = chol2inv(chol(U))
#   }else if(method == "Random"){
#     ####### Random  ##########
#     #B = matrix(runif(p^2)*2-1, ncol=p)
#     #U =  t(B) %*% B
#     #Sigma = round(cov2cor(U),5)
#     Sigma = randcorr(p = p)
#   }else if(method == "Factor"){
#     ####### Factor model  ##########
#     B = matrix(0,p,factorNum)
#     for (i in 1:factorNum){
#       B[,i] = rnorm(p)
#     }
#     SigmaU = diag(0.5,p)
#     U = B %*% t(B) + SigmaU
#     Sigma = round(cov2cor(U),5)
#   }else if(method == "Cluster"){
#     #clust = as.vector(rmultinom(1, size = p, prob = rep(0.25,k)))
#     clust = rep(p/factorNum,factorNum)
#     r = runif(factorNum,0,0.5)
#     RC = genCorMat(nvars = clust, rho = r, corstr = "cs", nclusters = factorNum)
#     S = bdiag(RC)
#     Sigma = as.matrix(S)
#   }else if(method == "Sparse"){
#     sparsity = .2
#     # generate the symmetric sparsity mask
#     library(pracma)
#     mask = rand(p)
#     mask = mask * (mask < 0.2)    ## change to 0.1 if not working
#     mask[lower.tri(mask, diag = TRUE)] = 0
#     mask = mask + t(mask) + eye(p)
#     mask[mask > 0] = 1
# 
#     # generate the symmetric precision matrix
#     theta = matrix(runif(p^2,-0.2,0.2), p)    #runif with 0.4 is good choice; change to 0.2 and 0.5 for small and big correlations
#     theta[lower.tri(theta, diag = TRUE)] = 0
#     theta = theta + t(theta) + eye(p)
# 
#     # apply the reqired sparsity
#     theta = theta * mask
#     # is.positive.definite(theta)
# 
#     # force it to be positive definite
#     theta = theta - (min(eig(theta))-.1) * eye(p)
# 
#     # generate the correlation matrix
#     Sigma = round(cov2cor(theta), 3)
#   }else if(method == "Prefixed Corr 1"){
#     ## chosen variables are related to every other variable
#     # choosing the set of indices which will be correlated
#     if(is.null(prefix) == TRUE){
#       ind = sample(1:p, factorNum, replace=FALSE)
#     }else{
#       ind = prefix
#     }
# 
#     # generate the symmetric sparsity mask
#     mask = eye(p)
#     for(i in 1:length(ind)){
#       mask[ind[i],] = 1
#       mask[,ind[i]] = 1
#     }
# 
#     # generate the symmetric correlation matrix
#     theta = matrix(runif(p^2,-0.5,0.5), nrow = p)
#     theta[lower.tri(theta, diag = TRUE)] = 0
#     theta = theta + t(theta) + eye(p)
# 
#     # apply the reqired sparsity
#     theta = theta * mask
#     # is.positive.definite(theta)
# 
#     # force it to be positive definite
#     theta = theta - (min(eig(theta))-.1) * eye(p)
# 
#     # generate the correlation matrix
#     Sigma = round(cov2cor(theta), 3)
#   }else if(method == "Prefixed Corr 3"){
#     ## chosen variables are independent and remaining are correlated among themselves
#     # choosing the set of indices which will be correlated
#     if(is.null(prefix) == TRUE){
#       ind = sample(1:p, factorNum, replace=FALSE)
#     }else{
#       ind = c(1:p)[-prefix]
#     }
# 
#     # generate the symmetric sparsity mask
#     mask = eye(p)
#     for(i in 1:length(ind)){
#       for(j in 1:length(ind)){
#         mask[ind[i],ind[j]] = 1
#         mask[ind[j],ind[i]] = 1
#       }
#     }
# 
#     # generate the symmetric correlation matrix
#     theta = matrix(runif(p^2,-0.5,0.5), nrow = p)
#     theta[lower.tri(theta, diag = TRUE)] = 0
#     theta = theta + t(theta) + eye(p)
# 
#     # apply the reqired sparsity
#     theta = theta * mask
#     # is.positive.definite(theta)
# 
#     # force it to be positive definite
#     theta = theta - (min(eig(theta))-.1) * eye(p)
# 
#     # generate the correlation matrix
#     Sigma = round(cov2cor(theta), 3)
#   }else if(method == "Prefixed Corr 2"){
#     ##### correlation matrix where prefixed number of variables have correlation ouside themselves
#     # factorNum = 3
#     # p =10
#     # prefix = c(2,4,7)
# 
#     # choosing the set of indices which will be correlated
#     if(is.null(prefix) == TRUE){
#       ind = sample(1:p, factorNum, replace=FALSE)
#     }else{
#       ind = prefix
#     }
# 
#     # generate the symmetric sparsity mask
#     mask = eye(p)
#     for(i in 1:length(ind)){
#       for(j in 1:(p-length(ind))){
#         mask[ind[i],(c(1:p)[-ind])[j]] = 1
#         mask[(c(1:p)[-ind])[j],ind[i]] = 1
#       }
#     }
# 
#     # generate the symmetric correlation matrix
#     theta = matrix(runif(p^2,-0.5,0.5), nrow = p)
#     theta[lower.tri(theta, diag = TRUE)] = 0
#     theta = theta + t(theta) + eye(p)
# 
#     # apply the reqired sparsity
#     theta = theta * mask
#     # is.positive.definite(theta)
# 
#     # force it to be positive definite
#     theta = theta - (min(eig(theta))-.1) * eye(p)
# 
#     # generate the correlation matrix
#     Sigma = round(cov2cor(theta), 3)
#   }else if(method == "IN-DNN"){
#     ## chosen variables are related to every other variable
#     # choosing the set of indices which will be correlated
#     if(is.null(prefix) == TRUE){
#       ind = sample(1:p, factorNum, replace=FALSE)
#     }else{
#       ind = prefix
#     }
# 
#     # generate the symmetric sparsity mask
#     # p=10 , ind=c(3,5,7,9)
#     mask = eye(p)
#     for(i in 1:length(ind)){
#       for(j in 1:length(ind)){
#         mask[ind[i],ind[j]] = 1
#         mask[ind[j],ind[i]] = 1
#       }
#     }
# 
#     # generate the symmetric equicorrelated matrix  rho=0.96238
#     theta = matrix(rho,p,p)
#     diag(theta) = 1
# 
#     # apply the reqired sparsity
#     Sigma = theta * mask
#   }
#   return(Sigma)
# }
# d_size = c(100, 150, 200, 250, 300)
# p = d_size[1]
# K = c(0.25*p,0.20*p,0.15*p,0.10*p,0.05*p)
# k = K[4]
# A = c(1, 2, 3, 4, 5)
# ## h = 1
# rho = 0.3
# alpha = 0.05
# simN = 500
# method = "Sparse"
# factorNum = p/5
# 
# FDP1 = matrix(0,nrow = simN, ncol = length(A))
# Power1 = matrix(0,nrow = simN, ncol = length(A))
# FDP2 = matrix(0,nrow = simN, ncol = length(A))
# Power2 = matrix(0,nrow = simN, ncol = length(A))
# FDP3 = matrix(0,nrow = simN, ncol = length(A))
# Power3 = matrix(0,nrow = simN, ncol = length(A))
# FDP4 = matrix(0,nrow = simN, ncol = length(A))
# Power4 = matrix(0,nrow = simN, ncol = length(A))
# FDP5 = matrix(0,nrow = simN, ncol = length(A))
# Power5 = matrix(0,nrow = simN, ncol = length(A))
# FDP6 = matrix(0,nrow = simN, ncol = length(A))
# Power6 = matrix(0,nrow = simN, ncol = length(A))
# FDP7 = matrix(0,nrow = simN, ncol = length(A))
# Power7 = matrix(0,nrow = simN, ncol = length(A))
# FDP8 = matrix(0,nrow = simN, ncol = length(A))
# Power8 = matrix(0,nrow = simN, ncol = length(A))
# FDP9 = matrix(0,nrow = simN, ncol = length(A))
# Power9 = matrix(0,nrow = simN, ncol = length(A))
# FDP10 = matrix(0,nrow = simN, ncol = length(A))
# Power10 = matrix(0,nrow = simN, ncol = length(A))
# FDP11 = matrix(0,nrow = simN, ncol = length(A))
# Power11 = matrix(0,nrow = simN, ncol = length(A))
# FDP12 = matrix(0,nrow = simN, ncol = length(A))
# Power12 = matrix(0,nrow = simN, ncol = length(A))
# for(a in 1:length(A)){ #h=1
#   Sigma = corrFun(p, factorNum = factorNum, prefix = ind, rho = rho, method = method)
#   Omega = inv(Sigma)
#   wi = 1/diag(Omega)
#   eg = eigen(Sigma)
#   lmin = min(eg$values)
# 
#   ### critical thresholds
#   a1_SBH1 = find_a1_SBH1_new_fast(alpha, Sigma, scenario = 1)
#   a1_SBH2 = a1_GSBH_fast(tau = lmin, alpha, Sigma)
#   a1_SBH3 = a1_GSBH_fast(tau = min(wi), alpha, Sigma)
#   a1_SBH4 = a1_GSBH_fast(tau = max(wi), alpha, Sigma)
#   a1_SBH5 = a1_GSBH_fast(tau = median(wi), alpha, Sigma)
#   a1_SBH6 = a1_GSBH_fast(tau = mean(wi), alpha, Sigma)
#   a1_SBH7 = a1_GSBH_fast(tau = geometric.mean(wi), alpha, Sigma)
#   a1_SBH8 = a1_GSBH_fast(tau = harmonic.mean(wi), alpha, Sigma)
# 
#   for(sim in 1:simN){
#     ind = sample(1:p, k, replace=FALSE)
#     mu = rep(0,p)
#     mu[ind] = A[a]
#     ## generate X
#     X = mvrnorm(1,mu = mu, Sigma = Sigma)
# 
#     ## obtain p-values for SBH
#     P = GSBH_fast(X = X, tau = 1)$P
#     P1 = S1_SBH_fast(X = X, Sigma = Sigma)
#     P2 = GSBH_fast(X = X, tau = lmin)$P1
#     P3 = GSBH_fast(X = X, tau = min(wi))$P1
#     P4 = GSBH_fast(X = X, tau = max(wi))$P1
#     P5 = GSBH_fast(X = X, tau = median(wi))$P1
#     P6 = GSBH_fast(X = X, tau = mean(wi))$P1
#     P7 = GSBH_fast(X = X, tau = geometric.mean(wi))$P1
#     P8 = GSBH_fast(X = X, tau = harmonic.mean(wi))$P1
# 
# 
#     ###########################################################################
#     #### Define FDP and Power function
#     ###########################################################################
#     fdp = function(selected) sum(mu[selected] == 0) / max(1, length(selected))
#     ttp = function (selected) sum(mu[selected]!=0) / max(1,k)
#     fnp = function(selected){
#       if(is.null(selected)){
#         return(sum(mu!=0)/max(1, p))
#       }else{
#         return(sum(mu[-selected]!=0)/max(1, p-length(selected)))}}
#     ###########################################################################
# 
#     # =========================
#     ####         SBH1
#     # =========================
#     selected_SBH1 = fast_BH2(P1, a1_SBH1)
#     # =========================
#     ####         SBH2
#     # =========================
#     selected_SBH2 = fast_BH2(P2, a1_SBH2)
#     # =========================
#     ####         SBH3
#     # =========================
#     selected_SBH3 = fast_BH2(P3, a1_SBH3)
#     # =========================
#     ####         SBH4
#     # =========================
#     selected_SBH4 = fast_BH2(P4, a1_SBH4)
#     # =========================
#     ####         SBH5
#     # =========================
#     selected_SBH5 = fast_BH2(P5, a1_SBH5)
#     # =========================
#     ####         SBH6
#     # =========================
#     selected_SBH6 = fast_BH2(P6, a1_SBH6)
#     # =========================
#     ####         SBH7
#     # =========================
#     selected_SBH7 = fast_BH2(P7, a1_SBH7)
#     # =========================
#     ####         SBH6
#     # =========================
#     selected_SBH8 = fast_BH2(P8, a1_SBH8)
# 
# 
#     # =========================
#     #### BH method
#     # =========================
#     selected_BH = fast_BH(P, alpha)
#     # =========================
#     #### BY method
#     # =========================
#     selected_BY = fast_BY(P, alpha)
# 
#     # =========================
#     #### dBH method
#     # =========================
#     selected_dBH = dBH_mvgauss(zvals = X, Sigma = Sigma, side = "two", alpha = alpha,
#                                gamma = 1, niter = 1, avals_type = "BH") $rejs
#     # =========================
#     #### dBY method
#     # =========================
#     selected_dBY = dBH_mvgauss(zvals = X, Sigma = Sigma, side = "two", alpha = alpha,
#                                gamma = NULL, niter = 1, avals_type = "BH") $rejs
# 
# 
#     ##### SBH1
#     FDP1[sim,a] = fdp(selected = selected_SBH1)
#     Power1[sim,a] = ttp(selected = selected_SBH1)
#     ##### SBH2
#     FDP2[sim,a] = fdp(selected = selected_SBH2)
#     Power2[sim,a] = ttp(selected = selected_SBH2)
#     ##### SBH3
#     FDP3[sim,a] = fdp(selected = selected_SBH3)
#     Power3[sim,a] = ttp(selected = selected_SBH3)
#     ##### SBH4
#     FDP4[sim,a] = fdp(selected = selected_SBH4)
#     Power4[sim,a] = ttp(selected = selected_SBH4)
#     ##### SBH5
#     FDP5[sim,a] = fdp(selected = selected_SBH5)
#     Power5[sim,a] = ttp(selected = selected_SBH5)
#     ##### SBH6
#     FDP6[sim,a] = fdp(selected = selected_SBH6)
#     Power6[sim,a] = ttp(selected = selected_SBH6)
#     ##### SBH7
#     FDP7[sim,a] = fdp(selected = selected_SBH7)
#     Power7[sim,a] = ttp(selected = selected_SBH7)
#     ##### SBH8
#     FDP8[sim,a] = fdp(selected = selected_SBH8)
#     Power8[sim,a] = ttp(selected = selected_SBH8)
#     ##### BH
#     FDP9[sim,a] = fdp(selected = selected_BH)
#     Power9[sim,a] = ttp(selected = selected_BH)
#     ##### BY
#     FDP10[sim,a] = fdp(selected = selected_BY)
#     Power10[sim,a] = ttp(selected = selected_BY)
#     ##### dBH
#     FDP11[sim,a] = fdp(selected = selected_dBH)
#     Power11[sim,a] = ttp(selected = selected_dBH)
#     ##### dBY
#     FDP12[sim,a] = fdp(selected = selected_dBY)
#     Power12[sim,a] = ttp(selected = selected_dBY)
# 
# 
# 
#     if(sim == simN/5 & a == 1){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/2 & a == 1){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/5 & a == 2){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/2 & a == 2){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/5 & a == 3){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/2 & a == 3){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/5 & a == 4){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/2 & a == 4){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/5 & a == 5){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }else if(sim == simN/2 & a == 5){
#       print(paste("Iteration is at step", sim, "and signal strength index", a))
#     }
#   }
# }
# 
# ### ==============================
# #### Visual Representation with color ####
# ### ==============================
# df <- data.frame(
#   a = A,
#   Pow1 = colMeans(Power1),   Fdp1 = colMeans(FDP1),
#   Pow2 = colMeans(Power2),   Fdp2 = colMeans(FDP2),
#   Pow3 = colMeans(Power3),   Fdp3 = colMeans(FDP3),
#   Pow4 = colMeans(Power4),   Fdp4 = colMeans(FDP4),
#   Pow5 = colMeans(Power5),   Fdp5 = colMeans(FDP5),
#   Pow6 = colMeans(Power6),   Fdp6 = colMeans(FDP6),
#   Pow7 = colMeans(Power7),   Fdp7 = colMeans(FDP7),
#   Pow8 = colMeans(Power8),   Fdp8 = colMeans(FDP8),
#   Pow9 = colMeans(Power9),   Fdp9 = colMeans(FDP9),
#   Pow10 = colMeans(Power10), Fdp10 = colMeans(FDP10),
#   Pow11 = colMeans(Power11), Fdp11 = colMeans(FDP11),
#   Pow12 = colMeans(Power12), Fdp12 = colMeans(FDP12)
# )
# 
# df_long <- df |>
#   pivot_longer(
#     cols = -a,
#     names_to = c("metric", "method_num"),
#     names_pattern = "([A-Za-z]+)([0-9]+)",
#     values_to = "value"
#   ) |>
#   mutate(
#     method_num = as.integer(method_num),
#     metric = recode(metric, Pow = "Power", Fdp = "FDR")
#   )
# 
# plot_theme <- theme_bw(base_size = 14) +
#   theme(
#     plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
#     axis.title = element_text(face = "bold"),
#     axis.text = element_text(color = "black"),
#     panel.grid.minor = element_blank(),
#     legend.position = "none"
#   )
# 
# pow1 <- df_long |>
#   filter(metric == "Power") |>
#   ggplot(aes(x = a, y = value, group = method_num)) +
#   geom_line(
#     aes(color = method_num),
#     linetype = "longdash"
#   ) +
#   geom_point(
#     aes(color = method_num, shape = method_num),
#     size = 2.7
#   ) +
#   scale_color_identity() +
#   scale_shape_identity() +
#   labs(
#     x = "Signal strength",
#     y = "Simulated power"
#   ) +
#   plot_theme
# 
# fdp1 <- df_long |>
#   filter(metric == "FDR") |>
#   ggplot(aes(x = a, y = value, group = method_num)) +
#   geom_line(
#     aes(color = method_num),
#     linetype = "longdash"
#   ) +
#   geom_point(
#     aes(color = method_num, shape = method_num),
#     size = 2.7
#   ) +
#   geom_line(
#     aes(y = alpha),
#     color = "black",
#     linewidth = 0.9
#   ) +
#   scale_color_identity() +
#   scale_shape_identity() +
#   labs(
#     x = "Signal strength",
#     y = "Simulated FDR"
#   ) +
#   plot_theme
# 
# # ### ==============================
# # ### Visual Representation on Greyscale
# # ### ==============================
# # df <- data.frame(
# #   a = d_size,
# #   Pow1 = colMeans(Power1),   Fdp1 = colMeans(FDP1),
# #   Pow2 = colMeans(Power2),   Fdp2 = colMeans(FDP2),
# #   Pow3 = colMeans(Power3),   Fdp3 = colMeans(FDP3),
# #   Pow4 = colMeans(Power4),   Fdp4 = colMeans(FDP4),
# #   Pow5 = colMeans(Power5),   Fdp5 = colMeans(FDP5),
# #   Pow6 = colMeans(Power6),   Fdp6 = colMeans(FDP6),
# #   Pow7 = colMeans(Power7),   Fdp7 = colMeans(FDP7),
# #   Pow8 = colMeans(Power8),   Fdp8 = colMeans(FDP8),
# #   Pow9 = colMeans(Power9),   Fdp9 = colMeans(FDP9),
# #   Pow10 = colMeans(Power10), Fdp10 = colMeans(FDP10),
# #   Pow11 = colMeans(Power11), Fdp11 = colMeans(FDP11),
# #   Pow12 = colMeans(Power12), Fdp12 = colMeans(FDP12)
# # )
# #
# # df_long <- df |>
# #   pivot_longer(
# #     cols = -a,
# #     names_to = c("metric", "method_num"),
# #     names_pattern = "([A-Za-z]+)([0-9]+)",
# #     values_to = "value"
# #   ) |>
# #   mutate(
# #     method_num = as.integer(method_num),
# #     metric = recode(metric, Pow = "Power", Fdp = "FDR")
# #   )
# #
# # plot_theme <- theme_bw(base_size = 14) +
# #   theme(
# #     plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
# #     axis.title = element_text(face = "bold"),
# #     axis.text = element_text(color = "black"),
# #     panel.grid.minor = element_blank(),
# #     legend.position = "none"
# #   )
# #
# # pow1 <- df_long |>
# #   filter(metric == "Power") |>
# #   ggplot(aes(x = a, y = value, group = method_num)) +
# #   geom_line(
# #     aes(color = method_num),
# #     linetype = "longdash"
# #   ) +
# #   geom_point(
# #     aes(color = method_num, shape = method_num),
# #     size = 2.7
# #   ) +
# #   scale_color_gradient(low = "gray75", high = "black") +
# #   scale_shape_identity() +
# #   labs(
# #     title = paste(method),
# #     x = "Number of tests",
# #     y = "Simulated power"
# #   ) +
# #   plot_theme
# #
# # fdp1 <- df_long |>
# #   filter(metric == "FDR") |>
# #   ggplot(aes(x = a, y = value, group = method_num)) +
# #   geom_line(
# #     aes(color = method_num),
# #     linetype = "longdash"
# #   ) +
# #   geom_point(
# #     aes(color = method_num, shape = method_num),
# #     size = 2.7
# #   ) +
# #   geom_line(
# #     aes(y = alpha),
# #     color = "black",
# #     linewidth = 0.9
# #   ) +
# #   scale_color_gradient(low = "gray75", high = "black") +
# #   scale_shape_identity() +
# #   labs(
# #     title = paste(method),
# #     x = "Number of tests",
# #     y = "Simulated FDR"
# #   ) +
# #   plot_theme
# 
# ## ==========
# # Notes
# ## ==========
# 

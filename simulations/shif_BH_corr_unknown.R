library(psych)    ## for harmonic.mean
## install.packages("future.apply")  # Run once
library(future)
library(future.apply)   ## for parallel computation
library(MASS)   ## for mvrnorm
library(nleqslv)  ## for nleqslv
library(dbh)    ## for fBH functions
library(ggplot2)    ## for ggplot
library(simstudy)   ## for genCorMat
library(Matrix)   ## for bdiag
library(parallel) ## for detectCores()
library(tidyr)    ## for pivot_longer()
library(pracma)   ## for eye() and eig()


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
    r = runif(factorNum,0,0.7)
    RC = genCorMat(nvars = clust, rho = r, corstr = "cs", nclusters = factorNum)
    S = bdiag(RC)
    Sigma = as.matrix(S)
  }else if(method == "Sparse"){
    sparsity = .2
    # generate the symmetric sparsity mask
    library(pracma)
    mask = rand(p)
    mask = mask * (mask < 0.2)    ## change to 0.1 if not working
    mask[lower.tri(mask, diag = TRUE)] = 0
    mask = mask + t(mask) + eye(p)
    mask[mask > 0] = 1
    
    # generate the symmetric precision matrix
    theta = matrix(runif(p^2,-0.5,0.5), p)    #runif with 0.4 is good choice; change to 0.2 and 0.5 for small and big correlations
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

## put in the testing functions to test in next lines
myBH <- function(pvalue,alpha){
  d = length(pvalue)
  # if there are any 0 p-values
  if(sum(pvalue == 0) > 0){
    
    # find the 0 set, this set definitely will be reject
    Zero_set = which(pvalue == 0) # the 0 p-value definitely will be rejected
    n0 = length(Zero_set)
    # perform BH on non-zero values
    sorted = sort(pvalue[-Zero_set])
    n1 = length(sorted)
    if(sum(sorted <= c((n0+1):d)*alpha/d)>0){
      for (i in 1:n1){
        # step down, from the right to left
        r = n1-i+1
        if(sorted[r] <= (r+n0)*alpha/d){break}
      }
    }else{
      r = 0
    }
    
    if(r){
      Psorted_max = sorted[r]
      select = c(Zero_set, match(sorted[which(sorted <= Psorted_max)],pvalue))
      
    }else{
      select = Zero_set
    }
    
  }else{
    # if no 0 p-value
    sorted = sort(pvalue)
    # the there is at least one ordered p-value <= critical value
    if(sum(sorted <= c(1:d)*alpha/d)>0){
      for (i in 1:d){
        # step down, from the right to left
        r = d-i+1
        if(sorted[r] <= r*alpha/d){break}
      }
    }else{
      r = 0
    }
    if(r){
      Psorted_max = sort(pvalue)[r]
      select = match(pvalue[which(pvalue <= Psorted_max)],pvalue)
    }else{
      select = NULL
    }
  } # end of no 0 p-value case
  return(select)
}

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

############  original BY method #################
BY <- function(pvalue,alpha){
  d = length(pvalue)
  c = log(d) + (-digamma(1)) + 1/(2*d)
  # if there are any 0 p-values
  if(sum(pvalue == 0) > 0){
    
    # find the 0 set, this set definitely will be reject
    Zero_set = which(pvalue == 0) # the 0 p-value definitely will be rejected
    n0 = length(Zero_set)
    # perform BH on non-zero values
    sorted = sort(pvalue[-Zero_set])
    n1 = length(sorted)
    if(sum(sorted <= c((n0+1):d)*alpha/(c*d))>0){
      for (i in 1:n1){
        # step down, from the right to left
        r = n1-i+1
        if(sorted[r] <= (r+n0)*alpha/(c*d)){break}
      }
    }else{
      r = 0
    }
    
    if(r){
      Psorted_max = sorted[r]
      select = c(Zero_set, match(sorted[which(sorted <= Psorted_max)],pvalue))
      
    }else{
      select = Zero_set
    }
    
  }else{
    # if no 0 p-value
    sorted = sort(pvalue)
    # the there is at least one ordered p-value <= critical value
    if(sum(sorted <= c(1:d)*alpha/(c*d))>0){
      for (i in 1:d){
        # step down, from the right to left
        r = d-i+1
        if(sorted[r] <= r*alpha/(c*d)){break}
      }
    }else{
      r = 0
    }
    if(r){
      Psorted_max = sort(pvalue)[r]
      select = match(pvalue[which(pvalue <= Psorted_max)],pvalue)
    }else{
      select = NULL
    }
  } # end of no 0 p-value case
  return(select)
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

############ new BH method new critical values
BH2 <- function(pvalue,a1){
  d = length(pvalue)
  # if there are any 0 p-values
  if(sum(pvalue == 0) > 0){
    # find the 0 set, this set definitely will be reject
    Zero_set = which(pvalue == 0) # the 0 p-value definitely will be rejected
    n0 = length(Zero_set)
    # perform BH on non-zero values
    sorted = sort(pvalue[-Zero_set])
    n1 = length(sorted)
    if(sum(sorted <= c((n0+1):d)*a1)>0){
      for (i in 1:n1){
        # step down, from the right to left
        r = n1-i+1
        if(sorted[r] <= (r+n0)*a1){break}
      }
    }else{
      r = 0
    }
    if(r){
      Psorted_max = sorted[r]
      select = c(Zero_set, match(sorted[which(sorted <= Psorted_max)],pvalue))
      
    }else{
      select = Zero_set
    }
  }else{
    # if no 0 p-value
    sorted = sort(pvalue)
    # the there is at least one ordered p-value <= critical value
    if(sum(sorted <= c(1:d)*a1)>0){
      for (i in 1:d){
        # step down, from the right to left
        r = d-i+1
        if(sorted[r] <= r*a1){break}
      }
    }else{
      r = 0
    }
    if(r){
      Psorted_max = sort(pvalue)[r]
      select = match(pvalue[which(pvalue <= Psorted_max)],pvalue)
    }else{
      select = NULL
    }
  } # end of no 0 p-value case
  return(select)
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

######## Shift G-function #########
G = function(l, u){
  return(pchisq(l*qchisq(u, 1, lower.tail = FALSE), 1, lower.tail = FALSE))
}

######## new aL_BH function ########
aLBH <- function(conf_bd, alpha, shifts) { ## alpha = fdr , conf_bd = cb , shifts = indiv_shift_bon
  d <- length(shifts)
  
  # # Faster/clearer than inv(Sigma), unless inv() is your own required wrapper
  # Omega <- inv(Sigma)
  
  G_L_bar <- function(x) {
    total <- 0
    for(i in 1:d){
      total = total + G(shifts[i], x)
    }
    return(total/d)
  }
  ## G_L_bar(0.00000005)
  
  f <- function(x) G_L_bar(x) - ((alpha-conf_bd)/d) 
  ## f(0.000000000000000005)
  
  j <- 3
  while (f(10^(-j)) > 0) {
    j <- j + 3
  }
  
  lower <- 10^(-j)
  upper <- 10^(-j + 3)
  
  return(uniroot(f, interval = c(lower, upper), tol = 10^(-j))$root)
}

### codex modified code for G(.) and aLBH
G <- function(l, u) {
  pchisq(l * qchisq(u, 1, lower.tail = FALSE), 1, lower.tail = FALSE)
}
aLBH_fast <- function(conf_bd, alpha, shifts) {
  d <- length(shifts)
  
  f <- function(x) {
    mean(G(shifts, x)) - ((alpha - conf_bd) / d)
  }
  
  j <- 3
  while (f(10^(-j)) > 0) {
    j <- j + 3
  }
  
  uniroot(
    f,
    interval = c(10^(-j), 10^(-j + 3)),
    tol = 10^(-j)
  )$root
}

n_size = c(600, 700, 800, 900, 1000)
n = n_size[5]
relative_d_size = c(0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)*n

rho = 0.7
method = "AR"
Nsim = 500
fdr = 0.05
cb = 0.0001

d_size = c(100, 200, 300, 400, 500)
d = d_size[1]
relative_n_size = c(2, 3, 4, 5, 6, 7, 8, 9, 10)*d

FDP1 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power1 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP2 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power2 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP3 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power3 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP4 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power4 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP5 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power5 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP6 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power6 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP7 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power7 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP8 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power8 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))

detectCores()

for(no in seq_along(relative_d_size)){ # no = 1
  d = relative_d_size[no]
  mu = rep(0, d)
  k = 0.1*d
  ind = sample(1:d, k, replace=FALSE)
  mu[ind] = 2
  Sigma = corrFun(d, rho = rho,factorNum = 10, method = method)
  indiv_cb_bon = cb / d
  indiv_cb_wtd = c(1:d)*cb/sum(c(1:d))
  indiv_cb_Holm = cb/(sum(1/c(1:d))*(d-c(1:d)+1))
  indiv_cb_BH = 2*c(1:d)*cb/(d*(d+1))
  for(sim in 1:Nsim){
    X = mvrnorm(1, mu, Sigma)
    A = rWishart(1, n, Sigma)
    B = inv(A[,,1])
    A_Schur = 1/diag(B)

    indiv_shift_bon = A_Schur / qchisq(indiv_cb_bon, df = n-d+1, lower.tail = FALSE)
    indiv_shift_wtd = A_Schur / qchisq(indiv_cb_wtd, df = n-d+1, lower.tail = FALSE)
    indiv_shift_Holm = A_Schur / qchisq(indiv_cb_Holm, df = n-d+1, lower.tail = FALSE)
    indiv_shift_BH = A_Schur / qchisq(indiv_cb_BH, df = n-d+1, lower.tail = FALSE)
    P = pchisq(X^2, 1, lower.tail = FALSE)
    P_L_bon = pchisq(X^2/indiv_shift_bon, 1, lower.tail = FALSE)
    a_L_bon = aLBH_fast(conf_bd = cb, alpha = fdr, shifts = indiv_shift_bon)
    
    P_L_wtd = pchisq(X^2/indiv_shift_wtd, 1, lower.tail = FALSE)
    a_L_wtd = aLBH_fast(conf_bd = cb, alpha = fdr, shifts = indiv_shift_wtd)
    
    P_L_Holm = pchisq(X^2/indiv_shift_Holm, 1, lower.tail = FALSE)
    a_L_Holm = aLBH_fast(conf_bd = cb, alpha = fdr, shifts = indiv_shift_Holm)
    
    P_L_BH = pchisq(X^2/indiv_shift_BH, 1, lower.tail = FALSE)
    a_L_BH = aLBH_fast(conf_bd = cb, alpha = fdr, shifts = indiv_shift_BH)
    
    ###########################################################################
    #### Define FDP and Power function
    ###########################################################################
    fdp = function(selected) sum(mu[selected] == 0) / max(1, length(selected))
    ttp = function (selected) sum(mu[selected]!=0) / max(1,k) 
    fnp = function(selected){
      if(is.null(selected)){
        return(sum(mu!=0)/max(1, p))
      }else{
        return(sum(mu[-selected]!=0)/max(1, p-length(selected)))}}
    ###########################################################################
    
    # =========================
    #### BH method
    # =========================
    selected_BH = fast_BH(P, fdr)
    # =========================
    #### BY method
    # =========================
    selected_BY = fast_BY(P, fdr)
    
    # # =========================
    # #### dBH method
    # # =========================
    # selected_dBH = dBH_mvgauss(zvals = X, Sigma = Sigma, side = "two", alpha = fdr,
    #                            gamma = 1, niter = 1, avals_type = "BH") $rejs
    # # =========================
    # #### dBY method
    # # =========================
    # selected_dBY = dBH_mvgauss(zvals = X, Sigma = Sigma, side = "two", alpha = fdr,
    #                            gamma = NULL, niter = 1, avals_type = "BH") $rejs
    # =========================
    #### Shifted LBH - Bon
    # =========================
    selected_SLBH_bon = fast_BH2(P_L_bon, a_L_bon)
    
    # =========================
    #### Shifted LBH - Weighted
    # =========================
    selected_SLBH_wtd = fast_BH2(P_L_wtd, a_L_wtd)
    
    # =========================
    #### Shifted LBH - Holm
    # =========================
    selected_SLBH_Holm = fast_BH2(P_L_Holm, a_L_Holm)
    
    # =========================
    #### Shifted LBH - BH
    # =========================
    selected_SLBH_BH = fast_BH2(P_L_BH, a_L_BH)
    
    # # =========================
    # #### logBH method
    # # =========================
    # selected_logBH = logBH(P, fdr)
    
    ##### BH
    FDP1[sim,no] = fdp(selected = selected_BH)
    Power1[sim,no] = ttp(selected = selected_BH)
    ##### BY
    FDP2[sim,no] = fdp(selected = selected_BY)
    Power2[sim,no] = ttp(selected = selected_BY)
    ##### SLBH_bon
    FDP3[sim,no] = fdp(selected = selected_SLBH_bon)
    Power3[sim,no] = ttp(selected = selected_SLBH_bon)
    ##### SLBH_wtd
    FDP4[sim,no] = fdp(selected = selected_SLBH_wtd)
    Power4[sim,no] = ttp(selected = selected_SLBH_wtd)
    ##### SLBH_Holm
    FDP5[sim,no] = fdp(selected = selected_SLBH_Holm)
    Power5[sim,no] = ttp(selected = selected_SLBH_Holm)
    ##### SLBH_BH
    FDP6[sim,no] = fdp(selected = selected_SLBH_BH)
    Power6[sim,no] = ttp(selected = selected_SLBH_BH)
    # ##### SLBH_wtd
    # FDP7[sim,ntest] = fdp(selected = selected_logBH)
    # Power7[sim,ntest] = ttp(selected = selected_logBH)
    
    if(sim == Nsim/5 & no == 1){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/2 & no == 1){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/5 & no == 3){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/2 & no == 3){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/5 & no == 5){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/2 & no == 5){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/5 & no == 7){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/2 & no == 7){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/5 & no == 9){
      print(paste("Iteration is at step", sim, "and size index", no))
    }else if(sim == Nsim/2 & no == 9){
      print(paste("Iteration is at step", sim, "and size index", no))
    }
  }
}

# df = data.frame(a = Ntest, Pow1 = apply(Power1,2,mean), Fdp1 = apply(FDP1,2,mean),
#                 Pow2 = apply(Power2,2,mean), Fdp2 = apply(FDP2,2,mean),
#                 Pow3 = apply(Power3,2,mean), Fdp3 = apply(FDP3,2,mean),
#                 Pow4 = apply(Power4,2,mean), Fdp4 = apply(FDP4,2,mean),
#                 Pow5 = apply(Power5,2,mean), Fdp5 = apply(FDP5,2,mean),
#                 Pow6 = apply(Power6,2,mean), Fdp6 = apply(FDP6,2,mean))
# 
# pow1 = ggplot(data = df, aes(x = a)) + ggtitle(paste(method)) + labs(x = "Number of tests", y = "Simulated power") +
#   geom_point(aes(y = Pow1), color = 1, shape = 1) +
#   geom_line(aes(y = Pow1), color = 1, linetype="longdash") + 
#   geom_point(aes(y = Pow2), color = 2, shape = 2) +
#   geom_line(aes(y = Pow2), color = 2, linetype="longdash") +
#   geom_point(aes(y = Pow3), color = 3, shape = 3) +
#   geom_line(aes(y = Pow3), color = 3, linetype="longdash") +
#   geom_point(aes(y = Pow4), color = 4, shape = 4) +
#   geom_line(aes(y = Pow4), color = 4, linetype="longdash") +
#   geom_point(aes(y = Pow5), color = 5, shape = 5) +
#   geom_line(aes(y = Pow5), color = 5, linetype="longdash") +
#   geom_point(aes(y = Pow6), color = 6, shape = 6) +
#   geom_line(aes(y = Pow6), color = 6, linetype="longdash")
# 
# fdp1 = ggplot(data = df, aes(x = a)) + ggtitle(paste(method)) + labs(x = "Number of tests", y = "Simulated FDR") +
#   geom_point(aes(y = Fdp1), color = 1, shape = 1) +
#   geom_line(aes(y = Fdp1), color = 1, linetype="longdash") + 
#   geom_point(aes(y = Fdp2), color = 2, shape = 2) +
#   geom_line(aes(y = Fdp2), color = 2, linetype="longdash") +
#   geom_point(aes(y = Fdp3), color = 3, shape = 3) +
#   geom_line(aes(y = Fdp3), color = 3, linetype="longdash") +
#   geom_point(aes(y = Fdp4), color = 4, shape = 4) +
#   geom_line(aes(y = Fdp4), color = 4, linetype="longdash") +
#   geom_point(aes(y = Fdp5), color = 5, shape = 5) +
#   geom_line(aes(y = Fdp5), color = 5, linetype="longdash") + 
#   geom_point(aes(y = Fdp6), color = 6, shape = 6) +
#   geom_line(aes(y = Fdp6), color = 6, linetype="longdash") +
#   # geom_point(aes(y = Fdp7), color = 7, shape = 7) +
#   # geom_line(aes(y = Fdp7), color = 7, linetype="longdash") +
#   geom_line(aes(y = fdr), color="black")

### different visual representation ###

### gray scale ###
# method_levels <- c("BH", "BY", "dBH", "dBY", "SLBH-Bon", "SLBH-Wtd")
# 
# gray_values <- c(
#   "BH"       = "black",
#   "BY"       = "gray20",
#   "dBH"      = "gray35",
#   "dBY"      = "gray50",
#   "SLBH-Bon" = "gray65",
#   "SLBH-Wtd" = "gray80"
# )
# 
# shape_values <- c(
#   "BH"       = 16,
#   "BY"       = 17,
#   "dBH"      = 15,
#   "dBY"      = 18,
#   "SLBH-Bon" = 1,
#   "SLBH-Wtd" = 2
# )
# 
# linetype_values <- c(
#   "BH"       = "solid",
#   "BY"       = "dashed",
#   "dBH"      = "dotdash",
#   "dBY"      = "longdash",
#   "SLBH-Bon" = "twodash",
#   "SLBH-Wtd" = "dotted"
# )
# 
# journal_theme <- theme_classic(base_size = 13, base_family = "sans") +
#   theme(
#     plot.title = element_text(hjust = 0.5),
#     axis.title = element_text(color = "black"),
#     axis.text = element_text(color = "black"),
#     legend.position = "bottom",
#     legend.title = element_blank(),
#     legend.key.width = unit(1.4, "cm"),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4)
#   )
# 
# pow1 <- df_long |>
#   filter(type == "Power") |>
#   mutate(method = factor(method, levels = method_levels)) |>
#   ggplot(aes(a, value, group = method,
#              color = method, shape = method, linetype = method)) +
#   geom_line(linewidth = 0.65) +
#   geom_point(size = 2.3, stroke = 0.8) +
#   scale_color_manual(values = gray_values) +
#   scale_shape_manual(values = shape_values) +
#   scale_linetype_manual(values = linetype_values) +
#   labs(
#     title = method,
#     x = "Number of tests",
#     y = "Simulated power"
#   ) +
#   journal_theme
# 
# fdp1 <- df_long |>
#   filter(type == "FDR") |>
#   mutate(method = factor(method, levels = method_levels)) |>
#   ggplot(aes(a, value, group = method,
#              color = method, shape = method, linetype = method)) +
#   geom_hline(yintercept = fdr, color = "black", linewidth = 0.5) +
#   geom_line(linewidth = 0.65) +
#   geom_point(size = 2.3, stroke = 0.8) +
#   scale_color_manual(values = gray_values) +
#   scale_shape_manual(values = shape_values) +
#   scale_linetype_manual(values = linetype_values) +
#   labs(
#     title = method,
#     x = "Number of tests",
#     y = "Simulated FDR"
#   ) +
#   journal_theme

### Parallel Computation ####

#### Varying Test Sizes ####

#### Parameters and Initial Setup ###
n_size = c(600, 700, 800, 900, 1000)
n = n_size[5]
relative_d_size = c(0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)*n

rho = 0.5
method = "Sparse"
Nsim = 500
fdr = 0.05
cb = 0.01

d_size = c(100, 200, 300, 400, 500)
d = d_size[1]
relative_n_size = c(2, 3, 4, 5, 6, 7, 8, 9, 10)*d

FDP1 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power1 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP2 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power2 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP3 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power3 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP4 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power4 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP5 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power5 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP6 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power6 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP7 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power7 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
FDP8 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))
Power8 = matrix(0,nrow = Nsim, ncol = length(relative_n_size))

# Four workers is a conservative starting point because each worker
# holds and manipulates several d x d matrices.
run_scenario <- function(d, scenario_id) {
  df_shift <- n - d + 1L
  if (df_shift <= 0L) stop("Each scenario requires d <= n.", call. = FALSE)
  
  # Use the same signal configuration across replicates for this value of d.
  set.seed(1000L + scenario_id)
  k <- as.integer(round(0.1 * d))
  mu <- numeric(d)
  mu[sample.int(d, k)] <- 2
  
  Sigma <- corrFun(d, rho = rho, factorNum = 10, method = method)
  q_bon <- qchisq(cb / d, df = df_shift, lower.tail = FALSE)
  
  simulate_once <- function(sim) {
    X <- MASS::mvrnorm(1L, mu, Sigma)
    A <- stats::rWishart(1L, n, Sigma)[, , 1L]
    schur <- 1 / diag(chol2inv(chol(A)))
    shift <- schur / q_bon
    
    P <- pchisq(X^2, 1L, lower.tail = FALSE)
    P_L <- pchisq(X^2 / shift, 1L, lower.tail = FALSE)
    a_L <- aLBH_fast(conf_bd = cb, alpha = fdr, shifts = shift)
    
    rejected <- list(
      BH = fast_BH(P, fdr),
      BY = fast_BY(P, fdr),
      `SLBH-Bon` = fast_BH2(P_L, a_L)
    )
    
    metrics <- function(index) {
      if (is.null(index)) index <- integer(0L)
      if (is.logical(index)) index <- which(index)
      index <- as.integer(index)
      
      c(
        FDR = sum(mu[index] == 0) / max(1L, length(index)),
        Power = sum(mu[index] != 0) / k
      )
    }
    
    unlist(lapply(rejected, metrics))
  }
  
  simulations <- future.apply::future_lapply(
    seq_len(Nsim),
    simulate_once,
    future.seed = 100000L + scenario_id,
    future.scheduling = 1
  )
  do.call(rbind, simulations)
}

# Parallel execution ----------------------------------------------------------
results <- local({
  workers <- min(4L, max(1L, future::availableCores() - 1L))
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(future::sequential), add = TRUE)
  
  lapply(seq_along(relative_d_size), function(i) {
    d <- relative_d_size[i]
    message(sprintf("Scenario %d/%d: d = %d", i, length(relative_d_size), d))
    run_scenario(d, i)
  })
})

# Simulation averages ---------------------------------------------------------
summary_data <- as.data.frame(
  do.call(rbind, lapply(results, colMeans)),
  check.names = FALSE
)

summary_data$d <- relative_d_size

plot_data <- tidyr::pivot_longer(
  summary_data,
  cols = -d,
  names_to = c("Procedure", ".value"),
  names_pattern = "^(BH|BY|SLBH-Bon)\\.(FDR|Power)$"
)
plot_data$Procedure <- factor(
  plot_data$Procedure,
  levels = c("BH", "BY", "SLBH-Bon")
)

# Plots -----------------------------------------------------------------------
colors <- c(BH = "#000000", BY = "#0072B2", `SLBH-Bon` = "#D55E00")
shapes <- c(BH = 16, BY = 17, `SLBH-Bon` = 15)
line_types <- c(BH = "solid", BY = "dashed", `SLBH-Bon` = "dotdash")

make_plot <- function(metric, y_label, reference = NULL) {
  p <- ggplot(
    plot_data,
    aes(
      x = d,
      y = .data[[metric]],
      color = Procedure,
      shape = Procedure,
      linetype = Procedure
    )
  ) +
    geom_line(linewidth = 0.75) +
    geom_point(size = 2.5, stroke = 0.9) +
    scale_x_continuous(breaks = relative_d_size) +
    scale_color_manual(values = colors) +
    scale_shape_manual(values = shapes) +
    scale_linetype_manual(values = line_types) +
    expand_limits(y = 0) +
    labs(
      title = NULL,
      x = "Number of hypotheses",
      y = y_label,
      color = NULL,
      shape = NULL,
      linetype = NULL
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid.major = element_line(color = "grey82", linewidth = 0.40),
      panel.grid.minor = element_line(color = "grey92", linewidth = 0.25),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.55),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.position = ""
    )
  
  if (!is.null(reference)) {
    p <- p + geom_hline(
      yintercept = reference,
      color = "grey25",
      linetype = "longdash",
      linewidth = 0.65
    )
  }
  
  p
}

power_plot <- make_plot("Power", "Simulated power")
fdr_plot <- make_plot("FDR", "Simulated FDR", reference = fdr)

print(power_plot)
print(fdr_plot)

#### Varying Sample Sizes #### ----------------------------------

#### Parameters and Initial Setup ###
d_size <- c(100, 200, 300, 400, 500)
d <- d_size[2]
relative_n_size <- as.integer(c(2, 3, 4, 5, 6, 7, 8, 9, 10) * d)

rho <- 0.5
method <- "Sparse"
Nsim <- 500L
fdr <- 0.05
cb <- 0.01

# Fixed data-generating components -------------------------------------------
# These must remain unchanged when n varies.
set.seed(1000L)
k <- as.integer(round(0.1 * d))
signal_index <- sample.int(d, k)
Sigma <- corrFun(d, rho = rho, factorNum = 10, method = method)

# One value of n --------------------------------------------------------------
run_scenario <- function(n) {
  df_shift <- n - d + 1L
  if (df_shift <= 0L) stop("Each scenario requires n >= d.", call. = FALSE)
  
  # A fixed raw effect gives a standardized signal proportional to sqrt(n).
  mu <- numeric(d)
  mu[signal_index] <- 2 * sqrt(n / mean(relative_n_size))
  
  # The confidence-bound quantile also changes with n.
  q_bon <- qchisq(cb / d, df = df_shift, lower.tail = FALSE)
  
  simulate_once <- function(sim) {
    X <- MASS::mvrnorm(1L, mu, Sigma)
    A <- stats::rWishart(1L, n, Sigma)[, , 1L]
    shift <- (1 / diag(chol2inv(chol(A)))) / q_bon
    
    P <- pchisq(X^2, 1L, lower.tail = FALSE)
    P_L <- pchisq(X^2 / shift, 1L, lower.tail = FALSE)
    a_L <- aLBH_fast(conf_bd = cb, alpha = fdr, shifts = shift)
    
    rejected <- list(
      BH = fast_BH(P, fdr),
      BY = fast_BY(P, fdr),
      `SLBH-Bon` = fast_BH2(P_L, a_L)
    )
    
    metrics <- function(index) {
      if (is.null(index)) index <- integer(0L)
      if (is.logical(index)) index <- which(index)
      index <- as.integer(index)
      
      c(
        FDR = sum(mu[index] == 0) / max(1L, length(index)),
        Power = sum(mu[index] != 0) / k
      )
    }
    
    unlist(lapply(rejected, metrics))
  }
  
  simulations <- future.apply::future_lapply(
    seq_len(Nsim),
    simulate_once,
    # Reusing this seed across n gives paired Monte Carlo samples.
    future.seed = 100000L,
    future.scheduling = 1
  )
  
  do.call(rbind, simulations)
}

# Parallel execution ----------------------------------------------------------
results <- local({
  workers <- min(4L, max(1L, future::availableCores() - 1L))
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(future::sequential), add = TRUE)
  
  lapply(seq_along(relative_n_size), function(i) {
    n <- relative_n_size[i]
    signal_n <- 2 * sqrt(n / mean(relative_n_size))
    message(sprintf(
      "Scenario %d/%d: n = %d, non-null mean = %.3f",
      i, length(relative_n_size), n, signal_n
    ))
    run_scenario(n)
  })
})

# Simulation averages ---------------------------------------------------------
summary_data <- as.data.frame(
  do.call(rbind, lapply(results, colMeans)),
  check.names = FALSE
)
summary_data$n <- relative_n_size
summary_data$signal_strength <-
  2 * sqrt(relative_n_size / mean(relative_n_size))

plot_data <- tidyr::pivot_longer(
  summary_data,
  cols = -c(n, signal_strength),
  names_to = c("Procedure", ".value"),
  names_pattern = "^(BH|BY|SLBH-Bon)\\.(FDR|Power)$"
)
plot_data$Procedure <- factor(
  plot_data$Procedure,
  levels = c("BH", "BY", "SLBH-Bon")
)

# Plots -----------------------------------------------------------------------
colors <- c(BH = "#000000", BY = "#0072B2", `SLBH-Bon` = "#D55E00")
shapes <- c(BH = 16, BY = 17, `SLBH-Bon` = 15)
line_types <- c(BH = "solid", BY = "dashed", `SLBH-Bon` = "dotdash")

make_plot <- function(metric, y_label, reference = NULL) {
  p <- ggplot(
    plot_data,
    aes(
      x = n,
      y = .data[[metric]],
      color = Procedure,
      shape = Procedure,
      linetype = Procedure
    )
  ) +
    geom_line(linewidth = 0.75) +
    geom_point(size = 2.5, stroke = 0.9) +
    scale_x_continuous(breaks = relative_n_size) +
    scale_color_manual(values = colors) +
    scale_shape_manual(values = shapes) +
    scale_linetype_manual(values = line_types) +
    expand_limits(y = 0) +
    labs(
      title = NULL,
      x = "Degrees of freedom",
      y = y_label,
      color = NULL,
      shape = NULL,
      linetype = NULL
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid.major = element_line(color = "grey88", linewidth = 0.30),
      panel.grid.minor = element_line(color = "grey95", linewidth = 0.20),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.55),
      axis.title = element_text(face = "plain"),
      axis.text = element_text(color = "black"),
      legend.position = ""
    )
  
  if (!is.null(reference)) {
    p <- p + geom_hline(
      yintercept = reference,
      color = "grey25",
      linetype = "longdash",
      linewidth = 0.65
    )
  }
  
  p
}

power_plot <- make_plot("Power", "Simulated power")
fdr_plot <- make_plot("FDR", "Simulated FDR", reference = fdr)

print(power_plot)
print(fdr_plot)

# #### Varying Confidence Bounds #### -------------------------------
# # Parameters ------------------------------------------------------------------
# n <- 1000L
# d <- 100L
# rho <- 0.5
# method <- "Sparse"
# Nsim <- 500L
# fdr <- 0.05
# cb_grid <- c(1e-2, 5e-3, 1e-3, 5e-4, 1e-4, 5e-5, 1e-5, 5e-6, 1e-6)
# 
# if (n < d) stop("The simulation requires n >= d.", call. = FALSE)
# 
# # Fixed data-generating configuration -----------------------------------------
# set.seed(1000L)
# k <- as.integer(round(0.1 * d))
# signal_index <- sample.int(d, k)
# mu <- numeric(d)
# mu[signal_index] <- 2
# 
# Sigma <- corrFun(d, rho = rho, factorNum = 10, method = method)
# q_bon <- qchisq(cb_grid / d, n - d + 1L, lower.tail = FALSE)
# 
# metrics <- function(index) {
#   if (is.null(index)) index <- integer(0L)
#   if (is.logical(index)) index <- which(index)
# 
#   c(
#     FDR = sum(mu[index] == 0) / max(1L, length(index)),
#     Power = sum(mu[index] != 0) / k
#   )
# }
# 
# # Apply every cb value to the same data within a replicate.
# simulate_once <- function(sim) {
#   X <- MASS::mvrnorm(1L, mu, Sigma)
#   A <- stats::rWishart(1L, n, Sigma)[, , 1L]
#   schur <- 1 / diag(chol2inv(chol(A)))
# 
#   result <- vapply(seq_along(cb_grid), function(j) {
#     shift <- schur / q_bon[j]
#     P_L <- pchisq(X^2 / shift, 1L, lower.tail = FALSE)
#     a_L <- aLBH_fast(conf_bd = cb_grid[j], alpha = fdr, shifts = shift)
#     metrics(fast_BH2(P_L, a_L))
#   }, numeric(2L))
# 
#   t(result)
# }
# 
# # Parallel Monte Carlo simulation --------------------------------------------
# results <- local({
#   workers <- min(4L, max(1L, future::availableCores() - 1L))
#   future::plan(future::multisession, workers = workers)
#   on.exit(future::plan(future::sequential), add = TRUE)
# 
#   future.apply::future_lapply(
#     seq_len(Nsim),
#     simulate_once,
#     future.seed = 100000L,
#     future.scheduling = 1
#   )
# })
# 
# # Rows are simulations; columns are cb values.
# FDP <- do.call(rbind, lapply(results, function(x) x[, "FDR"]))
# Power <- do.call(rbind, lapply(results, function(x) x[, "Power"]))
# 
# summary_data <- data.frame(
#   cb = cb_grid,
#   FDR = colMeans(FDP),
#   Power = colMeans(Power)
# )
# 
# # Plots -----------------------------------------------------------------------
# cb_breaks <- sort(cb_grid)
# cb_labels <- c(
#   "0.000001", "0.000005", "0.00001", "0.00005", "0.0001",
#   "0.0005", "0.001", "0.005", "0.01"
# )
# 
# make_plot <- function(metric, y_label, reference = NULL) {
#   p <- ggplot(summary_data, aes(cb, .data[[metric]])) +
#     geom_line(color = "#D55E00", linewidth = 0.75) +
#     geom_point(color = "#D55E00", shape = 15, size = 2.5) +
#     scale_x_log10(breaks = cb_breaks, labels = cb_labels) +
#     expand_limits(y = 0) +
#     labs(x = "Confidence level", y = y_label) +
#     theme_bw(base_size = 13) +
#     theme(
#       panel.grid.major = element_line(color = "grey88", linewidth = 0.30),
#       panel.grid.minor = element_line(color = "grey95", linewidth = 0.20),
#       axis.title = element_text(face = "plain"),
#       axis.text = element_text(color = "black"),
#       axis.text.x = element_text(angle = 45, hjust = 1),
#       legend.position = "none"
#     )
# 
#   if (!is.null(reference)) {
#     p <- p + geom_hline(
#       yintercept = reference,
#       color = "grey25",
#       linetype = "longdash",
#       linewidth = 0.65
#     )
#   }
# 
#   p
# }
# 
# power_plot <- make_plot("Power", "Simulated power")
# fdr_plot <- make_plot("FDR", "Simulated FDR", fdr)
# 
# print(power_plot)
# print(fdr_plot)

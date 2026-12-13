##---------------------------------------------------------------------------
# MF-VAR Granger causality test of Ghysels, Hill and Motegi (2016, Journal of
# Econometrics 192(1), 207-230): wald_test, causality_test_GK4, VAR_est1, CTGK_all1,
# sim_VAR, mf_causal_test_GK4, MFCTGK_all1. Requires pracma.
##---------------------------------------------------------------------------

suppressPackageStartupMessages(library(pracma))

wald_test <- function(result_VAR_est, R, r) {
  
  # Number of restrictions
  q <- nrow(R)
  
  # Extract VAR dimensions
  p <- result_VAR_est$nlag      # number of lags
  K <- result_VAR_est$ndim      # VAR dimension
  n_obs <- result_VAR_est$nobs  # number of observations
  
  # Error checking
  if (ncol(R) != p * K^2) {
    stop(sprintf("Wrong number of columns for R: expected %d, got %d", 
                 p * K^2, ncol(R)))
  }
  
  if (nrow(r) != q) {
    stop(sprintf("Wrong number of rows for r: expected %d, got %d", 
                 q, nrow(r)))
  }
  
  # Wald test statistic
  # See Eq. (2.9) in Ghysels, Hill & Motegi (2013)
  
  # Vectorize the OLSE coefficient matrix
  # In MATLAB: reshape(OLSE, p*K^2, 1) stacks columns
  # In R: c() or as.vector() does the same (column-major order)
  OLSE_vec <- as.vector(result_VAR_est$OLSE)
  
  # Compute R * vec(B) - r
  temp1 <- R %*% OLSE_vec - r
  
  # Compute R * Sigma * R'
  temp2 <- R %*% result_VAR_est$Sigma %*% t(R)
  
  # Wald statistic: W = n * (R*vec(B) - r)' * (R*Sigma*R')^(-1) * (R*vec(B) - r)
  # Note: solve(A, b) in R is equivalent to A \ b in MATLAB
  W <- n_obs * t(temp1) %*% solve(temp2, temp1)
  
  # Convert from 1x1 matrix to scalar
  W <- as.numeric(W)
  
  # Associated P-value
  # Asymptotic distribution under null hypothesis is chi-squared(q)
  # See Theorem 2.2 in Ghysels, Hill & Motegi (2013)
  P_value <- 1 - pchisq(W, df = q)
  
  # Return results as a list
  return(list(
    W = W,
    P_value = P_value,
    df = q,
    nobs = n_obs
  ))
}

################################################################################
# PURPOSE: Test for Granger noncausality from "from" variables to
#          "to" variables in VAR models
#
# USAGE: result <- causality_test_GK4(result_VAR_est, from, to, iota, iotap, bs)
#
# INPUTS:
#   result_VAR_est = result of VAR_est function (list)
#   from           = index for "from" variables (scalar or 2-element vector)
#   to             = index for "to" variables (scalar or 2-element vector)
#   iota           = increment for "to" variables (scalar; default = 1)
#   iotap          = increment for "from" variables (scalar; default = 1)
#   bs             = number of bootstrap replications
#                    'off' if you do not use bootstrap (default = 'off')
#
# RETURNS:
#   W       = Wald statistic
#   P_value = Associated P-value
#
# REFERENCES:
#   E. Ghysels, J.B. Hill, & K. Motegi (2013)
#   "Testing for Granger Causality with Mixed Frequency Data"
#   Working Paper at UNC.
#
# NOTE:
#   Null hypothesis is no causality from the from[1]-th,
#   (from[1] + iotap)-th, (from[1] + 2*iotap)-th, ..., from[end]-th
#   variables to to[1]-th, (to[1] + iota)-th, (to[1] + 2*iota)-th, ...,
#   to[end]-th variables.
#   This code can only deal with constant increments.
#   (e.g., it cannot test no causality from the first, second, and fourth variables.)
#
# SEE ALSO: VAR_est1.R, Wald_test.R, sim_phauto.R
#
# Written by: Kaiji Motegi, UNC Chapel Hill (Jun. 28, 2013)
# Transcribed to R by: [Your Name] (Feb. 18, 2026)
################################################################################

causality_test_GK4 <- function(result_VAR_est, from, to, iota = 1, 
                               iotap = 1, bs = "off") {
  
  # Error checking for dimensions
  if (length(from) > 2) {
    stop('The dimension of "from" must be at most 2.')
  }
  
  if (length(to) > 2) {
    stop('The dimension of "to" must be at most 2.')
  }
  
  # The null hypothesis can be written as:
  # A_{k}^{(h)}(a:iota:b, c:iotap:d) = zeros(dimto, dimfrom) for k = 1,...,p
  # i.e., A_{k}^{(h)}'(c:iotap:d, a:iota:b) = zeros(dimfrom, dimto) for k = 1,...,p
  
  a <- to[1]
  b <- to[length(to)]
  c <- from[1]
  d <- from[length(from)]
  
  # Error checking
  if ((b - a) %% iota != 0) {
    stop('(b - a) / iota must be a nonnegative integer.')
  }
  
  if ((d - c) %% iotap != 0) {
    stop('(d - c) / iotap must be a nonnegative integer.')
  }
  
  dimto <- (b - a) / iota + 1       # dimension of "to" variables
  dimfrom <- (d - c) / iotap + 1    # dimension of "from" variables
  
  # Load basic quantities
  p <- result_VAR_est$nlag          # VAR lag length
  q <- dimfrom * dimto * p          # number of zero restrictions
  K <- result_VAR_est$ndim          # dimension of VAR process
  
  # Construct delta, a key quantity for constructing selection matrix R
  # See Eq. (3.5) in Ghysels, Hill & Motegi (2013)
  delta <- numeric(dimto * p)
  delta[1] <- (a - 1) * p * K + c
  
  if (dimto * p > 1) {
    for (l in 2:(dimto * p)) {
      # Basic increment is K
      delta[l] <- delta[l-1] + K
      
      # When l-1 is a multiple of p, an extra increment is needed
      if ((l - 1) %% p == 0) {
        delta[l] <- delta[l] + p * K * (iota - 1)
      }
    }
  }
  
  # Construct Lambda and selection matrix R
  R <- matrix(0, nrow = q, ncol = p * K^2)
  
  for (l in 1:(dimto * p)) {
    # Construct Lambda
    Lambda <- matrix(0, nrow = dimfrom, ncol = p * K^2)
    
    for (j in 1:dimfrom) {
      Lambda[j, delta[l] + (j - 1) * iotap] <- 1
    }
    
    # Construct R
    first <- (l - 1) * dimfrom + 1
    last <- l * dimfrom
    R[first:last, ] <- Lambda
  }
  
  # Compute r
  r <- matrix(0, nrow = q, ncol = 1)
  
  # Implement Wald test (without bootstrap)
  wald_result <- wald_test(result_VAR_est, R, r)
  W <- wald_result$W
  P_value <- wald_result$P_value
  
  # Bootstrap (optional)
  if (!is.character(bs)) {  # implement bootstrap if bs is numeric
    
    h <- result_VAR_est$horizon
    nobs <- result_VAR_est$T_star
    
    if (h > 1) {
      # Generate random numbers
      bsrnd <- array(rnorm(nobs * K * bs), dim = c(nobs, K, bs))
      
      # Import basic quantities
      lambda <- result_VAR_est$lambda
      B1 <- result_VAR_est$OLSE1
      Bh <- result_VAR_est$OLSE
      
      # Impose the null hypothesis of non-causality at horizon h
      for (i in 1:p) {
        first <- (i - 1) * K + 1
        last <- i * K
        temph <- t(Bh[first:last, ])
        temph[seq(a, b, by = iota), seq(c, d, by = iotap)] <- 0
        Bh[first:last, ] <- t(temph)
      }
      
      # Compute Wald statistics based on simulated data
      W_bs <- numeric(bs)
      
      for (n in 1:bs) {
        E <- bsrnd[, , n] * result_VAR_est$residmat
        X <- sim_phauto(E, Bh, B1, p, h)
        result <- VAR_est1(X, p, h, lambda)
        
        # If analytical covariance matrix is used, Sigma needs to be replaced
        # This is relevant only for benchmark simulation
        if (!is.null(result_VAR_est$analcov_flag) && 
            result_VAR_est$analcov_flag == 1) {
          result$Sigma <- result_VAR_est$Sigma
        }
        
        W_bs[n] <- wald_test(result, R, r)$W
      }
      
      # Bootstrapped p-value
      P_value <- (1 + sum(W_bs >= W)) / (bs + 1)
      
    } else if (h == 1) {
      # This is an old part where bootstrap was available for h=1 only
      lambda <- result_VAR_est$lambda
      stdnorm <- array(rnorm(nobs * K * bs), dim = c(nobs, K, bs))
      B1 <- result_VAR_est$OLSE1
      Amat <- array(0, dim = c(K, K, p))
      
      for (i in 1:p) {
        first <- (i - 1) * K + 1
        last <- i * K
        temp <- t(B1[first:last, ])
        temp[seq(a, b, by = iota), seq(c, d, by = iotap)] <- 0
        Amat[, , i] <- temp
      }
      
      W_bs <- numeric(bs)
      
      for (n in 1:bs) {
        E <- stdnorm[, , n] * result_VAR_est$residmat
        X <- sim_VAR(E, Amat)
        result <- VAR_est1(X, p, h, lambda)
        
        if (!is.null(result_VAR_est$analcov_flag) && 
            result_VAR_est$analcov_flag == 1) {
          result$Sigma <- result_VAR_est$Sigma
        }
        
        W_bs[n] <- wald_test(result, R, r)$W
      }
      
      P_value <- (1 + sum(W_bs >= W)) / (bs + 1)
    }
  }
  
  # Return results
  return(list(
    W = W,
    P_value = P_value,
    R = R,
    r = r,
    q = q,
    bootstrap = !is.character(bs)
  ))
}
################################################################################
# PURPOSE: Fit (p,h)-autoregression (i.e. VAR(p) model iterated h-times)
#          with Newey and West's (1987) HAC estimator. Newey and West's (1994)
#          automatic bandwidth selection is available.
#
# USAGE: result <- VAR_est1(Data, p, h, lambda)
#
# INPUTS:
#   Data   = data (T x K matrix)
#            T = number of observations
#            K = dimension of VAR
#   p      = number of lags (default = 1)
#   h      = prediction horizon (default = 1)
#   lambda = tuning parameter for Newey-West HAC
#            (default = 'NW' i.e. Newey and West's automatic lag selection)
#
# RETURNS: A list with the following components:
#   Data          = Data
#   OLSE          = pK-by-K matrix containing OLSE
#   Omegah        = K-by-K covariance matrix for error in (p,h)-autoregression
#   se            = element-wise standard errors for OLSE (pK-by-K)
#   Sigma         = Newey-West HAC estimator for OLSE cov. mat. (pK^2-by-pK^2)
#   horizon       = h
#   nlag          = p
#   nobs          = T
#   ndim          = K
#   T_star        = T - p - h + 1 (effective sample size)
#   residmat      = residual in matrix form (T_star-by-K)
#   pdflag        = 1 if Delta_hat_p_h is positive definite, 0 otherwise
#   n             = bandwidth
#   OLSE1         = pK-by-K matrix containing OLSE for h = 1
#                   (necessary for bootstrapped causality test and impulse response)
#   Omega1        = K-by-K covariance matrix for error in (p,1)-autoregression
#                   (necessary for bootstrapped causality test and impulse response)
#   lambda        = lambda
#   analcov_flag  = 1 if analytical covariance is substituted to Sigma, 0 otherwise
#                   (default: 0. This equals 1 only if analytical covariance
#                   is used in benchmark simulation.)
#   stab          = 1 if stability condition for VAR(p) holds, 0 otherwise
#
# NOTE:
#   Be careful about the order of elements in OLSE.
#   k-th block of OLSE contains the TRANSPOSE of A_k(h) for k = 1,...,p
#   (p,h)-autoregression:
#   X(t) = sum_{k=1}^{p} A_k(h) X(t-h-k+1) + epsilon(t).
#
#   This code assumes no constant terms. Demean each series in advance.
#
# REFERENCES:
#   E. Ghysels, J. B. Hill, & K. Motegi (2013)
#   "Testing for Granger Causality with Mixed Frequency Data"
#   Working Paper at UNC.
#
#   J. M. Dufour, D. Pelletier, & E. Renault (2006)
#   "Short Run and Long Run Causality in Time Series: Inference"
#   Journal of Econometrics, 132, 337-362.
#
#   W. K. Newey & K. West (1987)
#   "A Simple, Positive Semi-definite, Heteroskedasticity and
#   Autocorrelation Consistent Covariance Matrix"
#   Econometrica, 55, 703-708.
#
#   W. K. Newey & K. West (1994)
#   "Automatic Lag Selection in Covariance Matrix Estimation"
#   Review of Economic Studies, 61, 631-653.
#
#   J. D. Hamilton (1994) Time Series Analysis.
#   New Jersey: Princeton University Press.
#
# Written by: Kaiji Motegi, Waseda University (Sep. 9, 2014)
# Transcribed to R by: [Your Name] (Feb. 18, 2026)
################################################################################

VAR_est1 <- function(Data, p = 1, h = 1, lambda = "NW") {
  
  # Get dimensions
  T <- nrow(Data)
  K <- ncol(Data)
  
  # OLSE for h = 1 will be needed for Bootstrap whatever actual h is
  if (h > 1) {
    # Construct dependent variable
    W_1_1 <- Data[(p+1):T, , drop = FALSE]
    
    # Construct independent variables (i.e. lagged dependent variables)
    # [x1(-1), ..., xK(-1), x1(-2), ..., xK(-2), ..., x1(-p), ..., xK(-p)]
    # no constants. center each variable before using this code.
    W_bar_p_1 <- matrix(0, T - p, p * K)
    
    for (i in 1:p) {  # lag i
      first <- (i - 1) * K + 1
      last <- i * K
      W_bar_p_1[, first:last] <- Data[(p+1-i):(T-i), , drop = FALSE]
    }
    
    # Get OLS estimator (pK x K)
    B_hat_1 <- solve(t(W_bar_p_1) %*% W_bar_p_1, t(W_bar_p_1) %*% W_1_1)
    
    # Residual matrix ((T-p) x K)
    U_1_hat_1 <- W_1_1 - W_bar_p_1 %*% B_hat_1
    
    # Compute covariance matrix estimator of error
    Omega_1_hat <- cov(U_1_hat_1)
  }
  
  # Effective sample size
  T_star <- T - p - h + 1
  
  # Construct dependent variables in matrix form
  W_h_h <- Data[(p+h):T, , drop = FALSE]
  
  # Construct independent variables (i.e. lagged dependent variables)
  # [x1(-h), ..., xK(-h), x1(-h-1), ..., xK(-h-1), ..., x1(-h-p+1), ..., xK(-h-p+1)]
  # no constants. center each variable before using this code.
  W_bar_p_h <- matrix(0, T_star, p * K)
  
  for (i in 1:p) {
    first <- (i - 1) * K + 1
    last <- i * K
    W_bar_p_h[, first:last] <- Data[(p-i+1):(T_star+p-i), , drop = FALSE]
  }
  
  # Get OLS estimator
  B_hat_h <- solve(t(W_bar_p_h) %*% W_bar_p_h, t(W_bar_p_h) %*% W_h_h)
  
  # Residual matrix
  U_h_hat_h <- W_h_h - W_bar_p_h %*% B_hat_h
  
  # Covariance matrix of residual
  Omega_h_hat <- cov(U_h_hat_h)
  
  # Construct some matrices for covariance estimator
  # Covariance matrix of independent variables
  Gamma_hat_p_0 <- cov(W_bar_p_h)
  
  # Independent variables times residuals
  Y_hat_p <- matrix(0, p * K^2, T_star)
  
  for (t in 1:T_star) {
    Y_hat_p[, t] <- as.vector(kronecker(U_h_hat_h[t, ], W_bar_p_h[t, ]))
  }
  options("digits" = 6)
  # OPTIONAL: choose automatic tuning parameter based on Newey and West (1994)
  if (is.character(lambda) && lambda == "NW") {
    x <- Y_hat_p[, 1:(ncol(Y_hat_p)-1), drop = FALSE]
    y <- Y_hat_p[, 2:ncol(Y_hat_p), drop = FALSE]
    
    A <- qr.solve(x, y)
    H <- y - x%*%A
    
    N <- floor(4 * (T_star / 100)^(2/9))
    temp <- as.vector(colSums(H))
    
    sigma <- numeric(N + 1)
    for (j in 1:(N+1)) {
      sigma[j] <- sum(temp[j:(length(temp)-1)] * temp[1:(length(temp)-j)]) / (T_star - 1)
    }
    
    s1 <- 2 * sum((1:N) * sigma[2:(N+1)])
    s0 <- sigma[1] + 2 * sum(sigma[2:(N+1)])
    lambda <- 1.1447 * ((s1 / s0)^2)^(1/3)
  }
  
  # Convert lambda to numeric if it was character
  if (is.character(lambda)) {
    lambda <- as.numeric(lambda)
  }
  
  # Bandwidth
  n <- min(max(h, floor(lambda * T_star^(1/3))), T_star)
  
  # Compute long-run variance of Y based on Bartlett kernel
  Delta_hat_p_0_h <- matrix(0, p * K^2, p * K^2)
  
  for (t in 1:T_star) {
    Delta_hat_p_0_h <- Delta_hat_p_0_h + Y_hat_p[, t] %*% t(Y_hat_p[, t])
  }
  Delta_hat_p_0_h <- Delta_hat_p_0_h / T_star
  
  Delta_hat_p_h <- Delta_hat_p_0_h
  
  if (n > 1) {
    # s-th order autocovariance of Y for s = 1, ..., n-1
    # The case that s = n does not have to be considered since it has zero weights
    Delta_hat_p_s_h <- array(0, dim = c(p * K^2, p * K^2, n))
    
    for (s in 1:(n-1)) {
      for (t in (s+1):T_star) {
        Delta_hat_p_s_h[, , s] <- Delta_hat_p_s_h[, , s] + 
          Y_hat_p[, t] %*% t(Y_hat_p[, t-s])
      }
      Delta_hat_p_s_h[, , s] <- Delta_hat_p_s_h[, , s] / T_star
    }
    
    # Vector of weights (Bartlett)
    w <- 1 - (1:(n-1)) / n
    
    # Add weighted matrices
    for (s in 1:(n-1)) {
      Delta_hat_p_h <- Delta_hat_p_h + 
        w[s] * (Delta_hat_p_s_h[, , s] + t(Delta_hat_p_s_h[, , s]))
    }
  }
  
  # pdflag equals 1 if the long-run variance of Y is positive definite and 0 otherwise
  pdflag <- all(eigen(Delta_hat_p_h, only.values = TRUE)$values > 0)
  
  # Newey and West's (1987) HAC estimator for OLSE covariance matrix
  temp <- kronecker(diag(K), solve(Gamma_hat_p_0))
  Sigma_hat_p_B_hat_h <- temp %*% Delta_hat_p_h %*% t(temp)
  
  # Element-wise standard errors for OLSE
  semat <- matrix(sqrt(diag(Sigma_hat_p_B_hat_h) / T_star), p * K, K)
  
  # Check stability condition
  # Construct F: see Eq. (10.1.10) in p.259, Hamilton (1994)
  if (h == 1) {
    OLSE1 <- B_hat_h
    Omega1 <- Omega_h_hat
  } else {
    OLSE1 <- B_hat_1
    Omega1 <- Omega_1_hat
  }
  
  F <- matrix(0, p * K, p * K)
  for (i in 1:p) {
    first <- (i - 1) * K + 1
    last <- i * K
    F[1:K, first:last] <- t(OLSE1[first:last, ])
  }
  
  if (p > 1) {
    F[(K+1):(p*K), 1:((p-1)*K)] <- diag((p-1) * K)
  }
  
  # If the eigenvalues of F all lie inside the unit circle, VAR is stationary
  stab <- all(abs(eigen(F, only.values = TRUE)$values) < 1)
  
  # Return results as a list
  return(list(
    Data = Data,
    OLSE = B_hat_h,
    Omegah = Omega_h_hat,
    se = semat,
    Sigma = Sigma_hat_p_B_hat_h,
    horizon = h,
    nlag = p,
    nobs = T,
    ndim = K,
    T_star = T_star,
    residmat = U_h_hat_h,
    pdflag = pdflag,
    n = n,
    lambda = lambda,
    analcov_flag = 0,
    OLSE1 = OLSE1,
    Omega1 = Omega1,
    stab = stab
  ))
}
################################################################################
# PURPOSE: Implement VAR-based Granger causality test with Goncalves and
#          Killian's (2004) parametric bootstrap for all pairs of variables
#
# USAGE: pval_mat <- CTGK_all1(result_VAR_est, bs, dispflag, labels)
#
# INPUTS:
#   result_VAR_est = result of VAR_est function (list)
#   bs             = number of bootstrap replications
#                    'off' if you do not use bootstrap (default = 'off')
#   dispflag       = 1 if you display p-values for each pair (default = 0)
#   labels         = character vector containing the name of each variable
#                    e.g., labels = c("SP", "I", "FFR")
#                    (default = c("var1", "var2", ..., "varK"))
#                    K = dimension of VAR
#
# RETURNS:
#   pval_mat = matrix containing p-values for all pairs (K x K)
#              pval_mat[i,j] has a p-value for the null hypothesis
#              that variable j does not cause variable i.
#
# REFERENCES:
#   E. Ghysels, J.B. Hill, & K. Motegi (2013)
#   "Testing for Granger Causality with Mixed Frequency Data"
#   Working Paper at UNC.
#
# SEE ALSO: VAR_est1.R, causality_test_GK4.R
#
# Written by: Kaiji Motegi, Waseda University (Aug. 18, 2014)
# Transcribed to R by: [Your Name] (Feb. 18, 2026)
################################################################################

CTGK_all1 <- function(result_VAR_est, bs = "off", dispflag = 0, labels = NULL) {
  
  # Dimension of VAR
  K <- result_VAR_est$ndim
  
  # Default labels if not provided
  if (dispflag == 1 && is.null(labels)) {
    labels <- paste0("var", 1:K)
  }
  
  # If labels provided but dispflag not specified, ensure it exists
  if (!is.null(labels) && missing(dispflag)) {
    dispflag <- 0
  }
  
  # Consider all possible pairs of variables
  pval_mat <- matrix(0, nrow = K, ncol = K)
  
  for (i in 1:K) {
    for (j in 1:K) {  # test non-causality from variable j to variable i
      
      if (j != i) {  # do nothing if j = i
        
        # Check if either variable is GDPC1
        # This condition might be specific to the application
        # If you want to test all pairs regardless, remove this if statement
        if (!is.null(labels)) {
          label_j <- trimws(labels[j])
          label_i <- trimws(labels[i])
          
          if (label_j == "GDPC1" || label_i == "GDPC1") {
            result <- causality_test_GK4(result_VAR_est, 
                                         from = j, 
                                         to = i, 
                                         iota = 1, 
                                         iotap = 1, 
                                         bs = bs)
            pval_mat[i, j] <- result$P_value
            
            if (dispflag == 1) {  # display p-value if desired
              sentence <- paste0("H_0: ", label_j, " does not cause ", label_i)
              cat(sentence, "\n")
              cat(sprintf(" p-value = %.6f\n", pval_mat[i, j]))
              cat("\n")
            }
          }
        } else {
          # If no labels provided, test all pairs
          result <- causality_test_GK4(result_VAR_est, 
                                       from = j, 
                                       to = i, 
                                       iota = 1, 
                                       iotap = 1, 
                                       bs = bs)
          pval_mat[i, j] <- result$P_value
          
          if (dispflag == 1) {
            cat(sprintf("H_0: var%d does not cause var%d\n", j, i))
            cat(sprintf(" p-value = %.6f\n", pval_mat[i, j]))
            cat("\n")
          }
        }
      }
    }
  }
  
  # Add row and column names if labels provided
  if (!is.null(labels)) {
    rownames(pval_mat) <- labels
    colnames(pval_mat) <- labels
  }
  
  return(pval_mat)
}

################################################################################
# PURPOSE: Simulate a VAR(p) process
#
# USAGE: X <- sim_VAR(E, Amat)
#
# INPUTS:
#   E    = error term (T x K matrix)
#          T = number of observations
#          K = dimension of the VAR process
#   Amat = K x K x p coefficient array
#          Amat[,,i] = VAR(i) coefficient for i = 1, ..., p
#          p = lag length
#
# RETURNS:
#   X = simulated process (T x K)
#
# MODEL:
#   X(t,)' = sum_{i=1}^{p} Amat[,,i] * X(t-i,)' + E(t,)'
#   X((1-p):0, ) = zeros(p, K)
#
# Written by: Kaiji Motegi, UNC Chapel Hill (Aug. 4, 2012)
# Transcribed to R by: [Your Name] (Feb. 18, 2026)
################################################################################

sim_VAR <- function(E, Amat) {
  
  # Get dimensions
  # T is the number of observations
  # K is the dimension of VAR process
  T <- nrow(E)
  K <- ncol(E)
  
  # Lag length
  p <- dim(Amat)[3]
  
  # Include initial values (initialized to zero)
  X <- matrix(0, nrow = T + p, ncol = K)
  
  # Simulate the VAR(p) process
  for (t in (p+1):(T+p)) {
    X[t, ] <- E[t-p, ]
    
    for (i in 1:p) {
      X[t, ] <- X[t, ] + X[t-i, ] %*% t(Amat[, , i])
    }
  }
  
  # Cut initial values
  X <- X[(p+1):(T+p), , drop = FALSE]
  
  return(X)
}

################################################################################
# mf_causal_test_GK4
#
# PURPOSE: Implement Granger causality tests based on mixed frequency VAR models
#
# USAGE: result <- mf_causal_test_GK4(result_VAR_est, m, K_H, casenum,
#                                      fromind, toind, bs)
#
# RETURNS: list with W (Wald statistic) and P_val (associated p-value)
#
# Reference: Ghysels, Hill & Motegi (2013)
################################################################################

mf_causal_test_GK4 <- function(result_VAR_est, m, K_H, casenum,
                               fromind = 1, toind = 1, bs = "off") {
  
  # Dimension of MFVAR process
  K   <- result_VAR_est$ndim
  # Number of low frequency variables
  K_L <- K - m * K_H
  
  # Default increments
  iota  <- 1
  iotap <- 1
  
  if (casenum == 1) {
    # Causality from the fromind-th low-freq variable to the toind-th low-freq variable
    
    if (fromind > K_L) stop("wrong fromind")
    if (toind   > K_L) stop("wrong toind")
    
    a <- m * K_H + toind
    b <- a
    c <- m * K_H + fromind
    d <- c
    
  } else if (casenum == 2) {
    # Causality from the fromind-th high-freq variable to the toind-th low-freq variable
    
    if (fromind > K_H) stop("wrong fromind")
    if (toind   > K_L) stop("wrong toind")
    
    a    <- m * K_H + toind
    b    <- a
    c    <- fromind
    d    <- fromind + (m - 1) * K_H
    iotap <- K_H
    
  } else if (casenum == 3) {
    # Causality from the fromind-th low-freq variable to the toind-th high-freq variable
    
    if (fromind > K_L) stop("wrong fromind")
    if (toind   > K_H) stop("wrong toind")
    
    a    <- toind
    b    <- toind + (m - 1) * K_H
    c    <- m * K_H + fromind
    d    <- c
    iota <- K_H
    
  } else if (casenum == 4) {
    # Causality from the fromind-th high-freq variable to the toind-th high-freq variable
    
    if (fromind > K_H) stop("wrong fromind")
    if (toind   > K_H) stop("wrong toind")
    
    a    <- toind
    b    <- toind + (m - 1) * K_H
    c    <- fromind
    d    <- fromind + (m - 1) * K_H
    iota  <- K_H
    iotap <- K_H
    
  } else {
    stop("Unknown case number")
  }
  
  # Specify "from" and "to" index vectors
  from_idx <- c(c, d)
  to_idx   <- c(a, b)
  
  # Implement causality test
  result <- causality_test_GK4(result_VAR_est, from_idx, to_idx,
                               iota, iotap, bs)
  
  return(list(
    W     = result$W,
    P_val = result$P_val
  ))
}
################################################################################
# MFCTGK_all1
#
# PURPOSE: Implement MFVAR-based Granger causality test for all pairs of
#          variables (Ghysels, Hill & Motegi, 2013)
#
# RETURNS: pval_mat = K_star x K_star matrix of p-values
#          pval_mat[i,j] = p-value for H0: variable j does not cause variable i
################################################################################

MFCTGK_all1 <- function(result_VAR_est, m, K_H, bs = "off",
                        dispflag = 0, labels = NULL) {
  
  # Dimensions
  K      <- result_VAR_est$ndim
  K_L    <- K - m * K_H
  K_star <- K_H + K_L
  
  # Default labels if dispflag = 1 and none provided
  if (dispflag == 1 && is.null(labels)) {
    labels <- c(paste0("hfvar", seq_len(K_H)),
                paste0("lfvar", seq_len(K_L)))
  }
  
  # Ensure labels is a character vector (trimmed)
  if (!is.null(labels)) {
    labels <- trimws(as.character(labels))
  }
  
  # ---------------------------------------------------------------------------
  # Build casenum_mat (K_star x K_star):
  #   upper-left  (K_H x K_H): case 4 — high-to-high
  #   upper-right (K_H x K_L): case 3 — low-to-high
  #   lower-left  (K_L x K_H): case 2 — high-to-low
  #   lower-right (K_L x K_L): case 1 — low-to-low
  # ---------------------------------------------------------------------------
  casenum_mat <- rbind(
    cbind(matrix(4L, K_H, K_H), matrix(3L, K_H, K_L)),
    cbind(matrix(2L, K_L, K_H), matrix(1L, K_L, K_L))
  )
  
  # ---------------------------------------------------------------------------
  # Build fromind_mat (K_star x K_star):
  #   columns 1..K_H  -> fromind cycles 1..K_H
  #   columns K_H+1.. -> fromind cycles 1..K_L
  # ---------------------------------------------------------------------------
  fromind_mat <- cbind(
    matrix(rep(seq_len(K_H), each = K_star), nrow = K_star),
    matrix(rep(seq_len(K_L), each = K_star), nrow = K_star)
  )
  
  # ---------------------------------------------------------------------------
  # Build toind_mat (K_star x K_star):
  #   rows 1..K_H  -> toind cycles 1..K_H
  #   rows K_H+1.. -> toind cycles 1..K_L
  # ---------------------------------------------------------------------------
  toind_mat <- rbind(
    matrix(rep(seq_len(K_H), K_star), nrow = K_H),
    matrix(rep(seq_len(K_L), K_star), nrow = K_L)
  )
  
  # ---------------------------------------------------------------------------
  # Loop over all pairs (i = "to", j = "from")
  # ---------------------------------------------------------------------------
  pval_mat <- matrix(0, nrow = K_star, ncol = K_star)
  
  for (i in seq_len(K_star)) {
    for (j in seq_len(K_star)) {
      
      if (j != i) {
        
        # Only test pairs involving GDPC1
        label_j <- if (!is.null(labels)) labels[j] else ""
        label_i <- if (!is.null(labels)) labels[i] else ""
        
        if (label_j == "GDPC1" || label_i == "GDPC1") {
          
          result <- mf_causal_test_GK4(
            result_VAR_est,
            m          = m,
            K_H        = K_H,
            casenum    = casenum_mat[i, j],
            fromind    = fromind_mat[i, j],
            toind      = toind_mat[i, j],
            bs         = bs
          )
          
          pval_mat[i, j] <- result$P_val
          
          if (dispflag == 1) {
            cat(sprintf("H_0: %s does not cause %s\n", label_j, label_i))
            cat(sprintf("   p-value = %.4f\n", pval_mat[i, j]))
            cat("\n")
          }
        }
      }
    }
  }
  
  # Attach variable names for readability
  if (!is.null(labels)) {
    rownames(pval_mat) <- labels
    colnames(pval_mat) <- labels
  }
  
  return(pval_mat)
}

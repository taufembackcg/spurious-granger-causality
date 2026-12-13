##---------------------------------------------------------------------------
# Granger causality tests of the paper: NAgg and Agg (granger_test), W and W2
# (mf_test), the wild and block bootstraps WB2 and BB2 (mf_boot), lag selection
# by the Schwert rule and by AIC, and the covariance estimators. Requires sandwich.
##---------------------------------------------------------------------------

suppressPackageStartupMessages(library(sandwich))

## ---- regression helpers -------------------------------------------------------
lagm <- function(v, lags) sapply(lags, function(k) c(rep(NA, k), v)[seq_along(v)])

# Lags 1..p of every column of a matrix (NULL in, NULL out)
lagm_mat <- function(M, p) {
  if (is.null(M)) return(NULL)
  M <- as.matrix(M)
  do.call(cbind, lapply(seq_len(ncol(M)), function(j) lagm(M[, j], 1:p)))
}

# HAC covariance used by W2, WB2 and BB2 in the application (nw_covariance):
# Bartlett kernel, Newey-West (1994) plug-in bandwidth from an AR(1) fit to the
# scores, no small-sample adjustment. Vectorized, same algorithm.
hac_orig <- function(e, X, h = 1) {
  e <- as.numeric(e); X <- as.matrix(X)
  Tn <- length(e)
  S <- e * X
  A <- qr.solve(S[1:(Tn - 1), , drop = FALSE], S[2:Tn, , drop = FALSE])
  H <- S[2:Tn, , drop = FALSE] - S[1:(Tn - 1), , drop = FALSE] %*% A
  nH <- nrow(H)
  N <- floor(4 * (Tn / 100)^(2 / 9))
  sig <- sapply(0:N, function(l) sum(diag(crossprod(H[(l + 1):nH, , drop = FALSE],
                                                   H[1:(nH - l), , drop = FALSE]))) / Tn)
  s1 <- 2 * sum((1:N) * sig[2:(N + 1)])
  s0 <- sig[1] + 2 * sum(sig[2:(N + 1)])
  lambda <- 1.1447 * ((s1 / s0)^2)^(1 / 3)
  n <- min(max(h, floor(lambda * Tn^(1 / 3))), Tn)
  Delta <- crossprod(S) / Tn
  if (n > 1) for (s in 1:(n - 1)) {
    G <- crossprod(S[(s + 1):Tn, , drop = FALSE], S[1:(Tn - s), , drop = FALSE]) / Tn
    Delta <- Delta + (1 - s / n) * (G + t(G))
  }
  XtXi <- solve(crossprod(X))
  Tn * XtXi %*% Delta %*% XtXi
}

# OLS Wald test of H0: coefficients in 'test' are zero.
#   cov = "ols"      : homoskedastic OLS covariance
#   cov = "hac"      : sandwich::NeweyWest (automatic bandwidth, prewhite = TRUE, adjust = TRUE),
#                      as in the MC Table 5 code and the empirical Agg test
#   cov = "hac_orig" : hac_orig(), as in the empirical W2/WB2/BB2 code
wald_ols <- function(yv, Z, test, cov = c("ols", "hac", "hac_orig")) {
  cov <- match.arg(cov)
  ok <- stats::complete.cases(cbind(yv, Z))
  yv <- yv[ok]; Z <- Z[ok, , drop = FALSE]
  if (cov == "hac") {
    fit <- lm(yv ~ 0 + Z)
    V <- NeweyWest(fit)
    b <- coef(fit)
  } else {
    fit <- lm.fit(Z, yv)
    piv <- fit$qr$pivot
    b <- fit$coefficients
    if (cov == "ols") {
      XtXi <- chol2inv(qr.R(fit$qr))[order(piv), order(piv)]
      V <- XtXi * sum(fit$residuals^2) / (length(yv) - ncol(Z))
    } else {
      V <- hac_orig(fit$residuals, Z)
    }
  }
  bt <- b[test]
  W <- as.numeric(t(bt) %*% solve(V[test, test, drop = FALSE], bt))
  list(stat = W, p = 1 - pchisq(W, length(test)), coef = b, V = V, n = length(yv),
       rows = which(ok))
}

# Schwert (1989) lag rule, p = floor(4 (n/100)^(1/4)), n = number of quarters.
# p^3/n -> 0, as Berk (1974) requires for finite-order approximations.
# n = 100-244 gives 4, n = 245-506 gives 5.
schwert_lag <- function(n) floor(4 * (n / 100)^(1 / 4) + 1e-9)

aic_ols <- function(yv, Z) {
  fit <- lm.fit(Z, yv)
  n <- length(yv)
  log(sum(fit$residuals^2) / n) + 2 * ncol(Z) / n
}

## ---- tests --------------------------------------------------------------------
# Granger regression of dep on p lags of dep and p lags of pred (no intercept),
# H0: pred lags = 0. Used for NAgg (monthly) and Agg (quarterly).
# ctrl: optional vector or matrix of further predictors (p lags each, not tested).
# exog: optional matrix of contemporaneous regressors, e.g. dummies (not tested).
# keep: optional logical vector of rows allowed in the estimation sample.
granger_design <- function(dep, pred, p, ctrl = NULL, exog = NULL) {
  Z <- cbind(lagm(dep, 1:p), lagm(pred, 1:p), lagm_mat(ctrl, p), exog)
  list(dep = dep, Z = Z, test = (p + 1):(2 * p))
}

granger_test <- function(dep, pred, p, cov = "ols", ctrl = NULL, exog = NULL, keep = NULL) {
  d <- granger_design(dep, pred, p, ctrl, exog)
  if (!is.null(keep)) d$dep[!keep] <- NA
  wald_ols(d$dep, d$Z, d$test, cov = cov)
}

# AIC lag choice for the Granger regression, common sample with pmax lags
granger_aic <- function(dep, pred, pmax = 6, ctrl = NULL, exog = NULL, keep = NULL) {
  dmax <- granger_design(dep, pred, pmax, ctrl, exog)
  rows <- stats::complete.cases(cbind(dmax$dep, dmax$Z))
  if (!is.null(keep)) rows <- rows & keep
  aic <- sapply(1:pmax, function(p) {
    d <- granger_design(dep, pred, p, ctrl, exog)
    aic_ols(d$dep[rows], d$Z[rows, , drop = FALSE])
  })
  which.min(aic)
}

# Mixed-frequency regression for H0: y -/-> x with monthly x and quarterly Y.
#   lag2 = FALSE : W  , x_t     on x_{t-1},...,x_{t-ogx}     and Y_{tau-1},...,Y_{tau-ogy}
#   lag2 = TRUE  : W2 , x_{t-2} on x_{t-3},...,x_{t-2-ogx}   and Y_{tau-1},...,Y_{tau-ogy}
# Rows are quarters tau (t = 3 tau). ctrl: optional matrix of other monthly series,
# entered with the same ogx lags as x (as in the empirical code). exog: optional
# quarterly regressors (dummies). Returns the regressand, the design, the column
# indices of the Y lags and those of the restricted model.
mf_design <- function(x, Y, ogx, ogy, lag2 = TRUE, ctrl = NULL, exog = NULL) {
  nq <- length(Y)
  tt <- 3 * (1:nq)
  s  <- if (lag2) 2 else 0
  xm <- function(v, k) { idx <- tt - s - k; out <- rep(NA, nq); ok <- idx >= 1; out[ok] <- v[idx[ok]]; out }
  dep <- xm(x, 0)
  Zx <- sapply(1:ogx, function(k) xm(x, k))
  Zc <- if (is.null(ctrl)) NULL else {
    ctrl <- as.matrix(ctrl)
    do.call(cbind, lapply(seq_len(ncol(ctrl)), function(j) sapply(1:ogx, function(k) xm(ctrl[, j], k))))
  }
  Zy <- lagm(Y, 1:ogy)
  Z <- cbind(Zx, Zc, Zy, exog)
  nzx <- ogx + if (is.null(Zc)) 0 else ncol(Zc)
  list(dep = dep, Z = Z, test = nzx + (1:ogy))
}

mf_test <- function(x, Y, ogx, ogy, lag2 = TRUE, cov = "ols", ctrl = NULL, exog = NULL, keep = NULL) {
  d <- mf_design(x, Y, ogx, ogy, lag2, ctrl, exog)
  if (!is.null(keep)) d$dep[!keep] <- NA
  out <- wald_ols(d$dep, d$Z, d$test, cov = cov)
  out$gamma <- out$coef[d$test]
  out$gamma_se <- sqrt(diag(out$V)[d$test])
  out
}

# AIC choice of (ogx, ogy) in 1..pmax for the W2 regression on a common sample.
# joint = TRUE searches the full grid, joint = FALSE imposes ogx = ogy (as in the
# empirical code).
mf_aic <- function(x, Y, pmax = 6, lag2 = TRUE, ctrl = NULL, exog = NULL, keep = NULL,
                   joint = TRUE) {
  dmax <- mf_design(x, Y, pmax, pmax, lag2, ctrl, exog)
  rows <- stats::complete.cases(cbind(dmax$dep, dmax$Z))
  if (!is.null(keep)) rows <- rows & keep
  grid <- if (joint) expand.grid(ox = 1:pmax, oy = 1:pmax) else data.frame(ox = 1:pmax, oy = 1:pmax)
  aic <- apply(grid, 1, function(g) {
    d <- mf_design(x, Y, g[1], g[2], lag2, ctrl, exog)
    aic_ols(d$dep[rows], d$Z[rows, , drop = FALSE])
  })
  as.numeric(grid[which.min(aic), ])
}

# Moving-block bootstrap of a residual vector: B columns of length n
mbb <- function(e, B, b) {
  n <- length(e); nb <- ceiling(n / b)
  idx <- replicate(B, {
    starts <- sample.int(n - b + 1, nb, replace = TRUE)
    as.vector(outer(0:(b - 1), starts, `+`))[1:n]
  })
  matrix(e[idx], n, B)
}

# Bootstrap W2 test (fixed design). H0 is imposed: bootstrap samples are
# restricted fit (own x lags, estimated under H0) + resampled restricted residuals.
# method "wild": Rademacher weights; "block": moving blocks of length
# round(n^(1/3)), n = number of regression rows (as in the original waldysx()).
# The bootstrap statistic uses the same covariance as the original statistic
# (cov = "ols" in the Monte Carlo, "hac" available for the application).
mf_boot <- function(x, Y, ogx, ogy, B = 399, method = c("wild", "block"),
                    lag2 = TRUE, cov = "ols", bl_size = NULL,
                    ctrl = NULL, exog = NULL, keep = NULL) {
  method <- match.arg(method)
  d <- mf_design(x, Y, ogx, ogy, lag2, ctrl, exog)
  if (!is.null(keep)) d$dep[!keep] <- NA
  ok <- stats::complete.cases(cbind(d$dep, d$Z))
  yv <- d$dep[ok]; Z <- d$Z[ok, , drop = FALSE]
  n <- length(yv); test <- d$test
  W0 <- wald_ols(yv, Z, test, cov = cov)$stat

  Zr <- Z[, -test, drop = FALSE]
  br <- qr.solve(Zr, yv)
  fit_r <- as.numeric(Zr %*% br)
  er <- yv - fit_r

  if (method == "wild") {
    Estar <- er * matrix(sample(c(-1, 1), n * B, replace = TRUE), n, B)
  } else {
    if (is.null(bl_size)) bl_size <- round(n^(1 / 3))
    Estar <- mbb(er, B, bl_size)
  }
  Ystar <- fit_r + Estar

  if (cov == "ols") {
    qrZ <- qr(Z)
    Bhat <- qr.coef(qrZ, Ystar)
    Res  <- qr.resid(qrZ, Ystar)
    XtXi <- chol2inv(qr.R(qrZ))[order(qrZ$pivot), order(qrZ$pivot)]
    Vt   <- XtXi[test, test, drop = FALSE]
    Vti  <- solve(Vt)
    s2   <- colSums(Res^2) / (n - ncol(Z))
    bt   <- Bhat[test, , drop = FALSE]
    Wb   <- colSums(bt * (Vti %*% bt)) / s2
  } else {
    Wb <- apply(Ystar, 2, function(ys) wald_ols(ys, Z, test, cov = cov)$stat)
  }
  # (1 + #{Wb >= W0}) / (B + 1): exact level for B = 399, never zero
  list(p = (1 + sum(Wb >= W0)) / (B + 1), stat = W0, bl_size = if (method == "block") bl_size else NA, n = n)
}

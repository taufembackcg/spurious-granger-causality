##---------------------------------------------------------------------------
# Data-generating processes of the Monte Carlo study (Section 3 of the paper).
# MODELS:  bivariate Models 1 to 8, z_t = (y_t, x_t)', row 1 is the y equation.
# MODELS3: trivariate Models 9 to 11, z_t = (y_t, x_t, w_t)'.
# The position of each model in its list sets its random seeds (scripts/01, 02).
##---------------------------------------------------------------------------

BURN <- 201

## ---- data-generating processes ----------------------------------------------
# Each model is a list of lag matrices Phi_j for z_t = (y_t, x_t)' (row 1 = y equation).
# Optional third variable for the trivariate models: z_t = (y_t, x_t, w_t)'.
lag2 <- function(yy, yx, xy, xx) matrix(c(yy, xy, yx, xx), 2, 2)

MODELS <- list(
  "1" = list(label = "Model 1", h0_xy = TRUE,  h0_yx = TRUE,
             Phi = list(lag2(0.6, 0, 0, 0.5), lag2(0, 0, 0, -0.2))),
  "2" = list(label = "Model 2", h0_xy = FALSE, h0_yx = TRUE,
             Phi = list(lag2(0.25, 0.5, 0, 0.65))),
  "3" = list(label = "Model 3", h0_xy = TRUE,  h0_yx = FALSE,
             Phi = list(lag2(0.65, 0, 0.25, 0.5))),
  "4" = list(label = "Model 4", h0_xy = FALSE, h0_yx = FALSE,
             Phi = list(lag2(0.65, 0.15, 0.55, -0.25))),
  "5" = list(label = "Model 5", h0_xy = FALSE, h0_yx = TRUE,
             Phi = list(lag2(0.5, 0.4, 0, 0.65), lag2(-0.2, -0.1, 0, 0),
                        lag2(0, 0.15, 0, 0), lag2(0, -0.05, 0, 0))),
  "6" = list(label = "Model 6", h0_xy = TRUE,  h0_yx = FALSE,
             Phi = list(lag2(0.65, 0, 0.4, 0.5), lag2(0, 0, -0.1, -0.2),
                        lag2(0, 0, 0.15, 0), lag2(0, 0, -0.05, 0))),
  # Model 7: Model 3 with more persistent series and a stronger effect of y on x
  "7" = list(label = "Model 7", h0_xy = TRUE, h0_yx = FALSE,
             Phi = list(lag2(0.8, 0, 0.75, 0.8))),
  # Model 8: x is an AR(2) that drives y, y -/-> x (own-lag condition of Proposition 1)
  "8" = list(label = "Model 8", h0_xy = FALSE, h0_yx = TRUE,
             Phi = list(lag2(0.4, 0.6, 0, 0.2), lag2(0, 0, 0, 0.6)))
)

# Trivariate models, z_t = (y_t, x_t, w_t)'. In all three x -/-> y holds both in the
# trivariate and in the bivariate (y, x) system, so H0: x -/-> y is true for the
# bivariate and the trivariate test.
lag3 <- function(...) matrix(c(...), 3, 3, byrow = TRUE)
MODELS3 <- list(
  # Model 9: y drives x and w
  "9" = list(label = "Model 9 (y -> x, y -> w)",
             Phi = list(lag3(0.65, 0, 0,   0.25, 0.5, 0,   0.30, 0, 0.5))),
  # Model 10: w feeds back into y (y <-> w), y -> x
  "10" = list(label = "Model 10 (y <-> w, y -> x)",
             Phi = list(lag3(0.65, 0, 0.2,   0.25, 0.5, 0,   0.30, 0, 0.5))),
  # Model 11: w feeds into x, y -> w, y -> x
  "11" = list(label = "Model 11 (y -> w -> x, y -> x)",
             Phi = list(lag3(0.65, 0, 0,   0.25, 0.5, 0.3,   0.30, 0, 0.5)))
)

# Simulate a stationary VAR(p) with N(0, I) shocks; returns a k x M matrix
sim_var <- function(Phi, M, burn = BURN) {
  k <- nrow(Phi[[1]]); p <- length(Phi)
  N <- M + burn
  u <- matrix(rnorm(k * N), k, N)
  z <- matrix(0, k, N)
  for (t in (p + 1):N) {
    zt <- u[, t]
    for (j in 1:p) zt <- zt + Phi[[j]] %*% z[, t - j]
    z[, t] <- zt
  }
  z[, (burn + 1):N, drop = FALSE]
}

# Check that a model is stationary (largest companion eigenvalue modulus < 1)
companion_radius <- function(Phi) {
  k <- nrow(Phi[[1]]); p <- length(Phi)
  A <- matrix(0, k * p, k * p)
  A[1:k, ] <- do.call(cbind, Phi)
  if (p > 1) A[(k + 1):(k * p), 1:(k * (p - 1))] <- diag(k * (p - 1))
  max(Mod(eigen(A, only.values = TRUE)$values))
}

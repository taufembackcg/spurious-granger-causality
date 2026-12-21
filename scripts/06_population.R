##---------------------------------------------------------------------------
# Figure 1 of the paper: heat maps of the population coefficient Theta_{2,1} on
# X_{tau-1} in the Agg regression with p = 24 lags of Y_tau and X_tau, over
# (lambda_1, lambda_2), for Models 3, 6 and 7. Exact values from the autocovariances
# of the monthly VAR, no simulation.
#
#   Model 3: y_t = 0.65 y_{t-1} + v_1t,  x_t = lambda_1 y_{t-1} + lambda_2 x_{t-1} + v_2t
#   Model 7: y_t = 0.80 y_{t-1} + v_1t,  x_t = lambda_1 y_{t-1} + lambda_2 x_{t-1} + v_2t
#   Model 6: y_t = 0.65 y_{t-1} + v_1t,
#            x_t = lambda_1 (y_{t-1} - 0.25 y_{t-2} + 0.375 y_{t-3} - 0.125 y_{t-4})
#                  + lambda_2 x_{t-1} - 0.2 x_{t-2} + v_2t
# The script also checks the statement of Section 3 that, in the three models,
# Theta_{2,1} changes by less than 1e-4 from p = 6 to p = 24.
# Y_tau follows eq. (8) (filter 1-2-3-2-1) and X_tau is the quarterly mean of x_t.
# Theta_{2,1}(-lambda_1, lambda_2) = -Theta_{2,1}(lambda_1, lambda_2), so only
# lambda_1 >= 0 is computed.
#
# Usage (from the repository root):
#   Rscript scripts/06_population.R
# Output: output/population.csv, output/population_results.txt, output/figure1.pdf
#         (PDF version) and output/figure1.tex (TikZ version made with tikzDevice; the
#         heat maps are PNG rasters output/figure1_ras*.png referenced by the .tex)
# Each (model, lambda_1) row is saved in output/checkpoints/.
##---------------------------------------------------------------------------
source("R/load.R")
LOG <- start_log("population_results.txt")
if (!requireNamespace("tikzDevice", quietly = TRUE)) install.packages("tikzDevice", repos = "https://cloud.r-project.org")

P      <- 24                      # lag order of the Agg regression
STEP   <- 0.01                    # grid step for lambda_1 and lambda_2
LIM    <- 0.9                     # grid range [-LIM, LIM]
TRI    <- c(1, 2, 3, 2, 1)
FLAT   <- c(1, 1, 1) / 3
TEXTWIDTH_IN <- 372 / 72.27       # \textwidth of sn-jnl in inches

## ---- exact autocovariances G[, , h+1] = Cov(z_t, z_{t-h}), z_t = (y_t, x_t)' ---------
var_acov <- function(Phi, H) {
  k <- nrow(Phi[[1]]); L <- length(Phi); d <- k * L
  A <- matrix(0, d, d)
  A[1:k, ] <- do.call(cbind, Phi)
  if (L > 1) A[(k + 1):d, 1:(d - k)] <- diag(d - k)
  if (max(Mod(eigen(A, only.values = TRUE)$values)) >= 1) stop("VAR is not stationary")
  Q <- matrix(0, d, d); Q[1:k, 1:k] <- diag(k)
  Gamma0 <- matrix(solve(diag(d^2) - kronecker(A, A), c(Q)), d, d)
  G <- array(0, c(k, k, H + 1)); Ah <- diag(d)
  for (h in 0:H) { G[, , h + 1] <- (Ah %*% Gamma0)[1:k, 1:k]; Ah <- A %*% Ah }
  G
}

## ---- Theta_{2,1} in matrix form ---------------------------------------------------
# Stack w = (y_t, ..., y_{t-L}, x_t, ..., x_{t-L})'. Every regressor is a' w for a weight
# vector a, so all covariances come from one matrix V = Cov(w).
LMAX <- 3 * P + 4
lags <- 0:LMAX
Hd   <- outer(lags, lags, function(a, b) b - a)    # h = b - a
wvec <- function(var, first_lag, weights) {
  v <- numeric(2 * (LMAX + 1))
  v[(var - 1) * (LMAX + 1) + first_lag + seq_along(weights)] <- weights
  v
}
A_dep <- wvec(1, 0, TRI)
A_reg <- rbind(t(sapply(1:P, function(k) wvec(1, 3 * k, TRI))),
               t(sapply(1:P, function(k) wvec(2, 3 * k, FLAT))))
block <- function(G, i, j) {
  pos <- Hd >= 0
  M <- matrix(0, LMAX + 1, LMAX + 1)
  M[pos]  <- G[i, j, Hd[pos] + 1]
  M[!pos] <- G[j, i, -Hd[!pos] + 1]
  M
}
cov_w <- function(Phi) {
  G <- var_acov(Phi, LMAX)
  rbind(cbind(block(G, 1, 1), block(G, 1, 2)), cbind(block(G, 2, 1), block(G, 2, 2)))
}
theta21 <- function(Phi) {
  V <- cov_w(Phi); AV <- A_reg %*% V
  solve(AV %*% t(A_reg), AV %*% A_dep)[P + 1]
}
# Theta_{2,1} for several lag orders q <= P (check of the convergence in p)
theta21_q <- function(Phi, qs) {
  V <- cov_w(Phi)
  sapply(qs, function(q) {
    Ar <- rbind(t(sapply(1:q, function(k) wvec(1, 3 * k, TRI))), t(sapply(1:q, function(k) wvec(2, 3 * k, FLAT))))
    AV <- Ar %*% V
    solve(AV %*% t(Ar), AV %*% A_dep)[q + 1]
  })
}

## ---- models ----------------------------------------------------------------------
lag2 <- function(yy, yx, xy, xx) matrix(c(yy, xy, yx, xx), 2, 2)   # row 1 = y equation
MODELS <- list(
  "3" = list(point = c(0.25, 0.5), make = function(l1, l2) list(lag2(0.65, 0, l1, l2))),
  "6" = list(point = c(0.4, 0.5),  make = function(l1, l2) list(lag2(0.65, 0, l1, l2), lag2(0, 0, -0.25 * l1, -0.2),
                                                               lag2(0, 0, 0.375 * l1, 0), lag2(0, 0, -0.125 * l1, 0))),
  "7" = list(point = c(0.75, 0.8), make = function(l1, l2) list(lag2(0.8, 0, l1, l2))))

# Check of the matrix form against the values used in the paper (Theta_{2,1}, p = 24),
# and largest change of Theta_{2,1} from p = 6 to p = 24 in the three models
ref <- c("3" = -0.4723592, "6" = -0.6672111, "7" = -1.3043964)
for (m in names(MODELS)) {
  th <- theta21_q(MODELS[[m]]$make(MODELS[[m]]$point[1], MODELS[[m]]$point[2]), 6:P)
  cat(sprintf("Model %s: Theta_{2,1}(24) = %.7f (paper %.7f), largest change from p = 6 to 24 = %.2e\n",
              m, th[length(th)], ref[m], max(abs(th - th[length(th)]))))
  if (abs(th[length(th)] - ref[m]) > 1e-6) stop("matrix form does not match the paper for Model ", m)
}

g1 <- round(seq(0, LIM, by = STEP), 4)
g2 <- round(seq(-LIM, LIM, by = STEP), 4)
res <- data.frame()
for (m in names(MODELS)) {
  t0 <- Sys.time()
  half <- t(sapply(g1, function(l1) {
    ck <- ckpt_path(sprintf("heat_model%s_l1_%s.rds", m, format(l1, nsmall = 2)))
    if (file.exists(ck)) return(readRDS(ck))
    row <- if (l1 == 0) rep(0, length(g2)) else sapply(g2, function(l2) theta21(MODELS[[m]]$make(l1, l2)))
    saveRDS(row, ck); row
  }))
  cat(sprintf("Model %s done in %.1f min\n", m, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  L1 <- c(-rev(g1[-1]), g1)
  Z  <- rbind(-half[nrow(half):2, , drop = FALSE], half)
  res <- rbind(res, data.frame(model = m, lambda1 = rep(L1, length(g2)), lambda2 = rep(g2, each = length(L1)), theta21 = c(Z)))
}
write.csv(res, file.path("output", "population.csv"), row.names = FALSE)
cat("\nRange of Theta_{2,1} by model:\n"); print(aggregate(theta21 ~ model, res, range))

## ---- figure: three heat maps in one row and a common color bar ---------------------
# Diverging scale with a common range across models: blue = negative, gray = zero,
# red = positive. Black contour: Theta_{2,1} = 0. Gray contours every 0.5.
zmax <- max(abs(res$theta21)); NB <- 60
PAL  <- colorRampPalette(c("#0e3d7e", "#2370cd", "#84b9f3", "#efefef", "#f5a3a3", "#ec4647", "#8b1a1a"))(NB)
BR   <- seq(-zmax, zmax, length.out = NB + 1)
LEV  <- setdiff(seq(-floor(zmax * 2) / 2, floor(zmax * 2) / 2, by = 0.5), 0)
draw <- function(tikz) {
  lab <- function(tex, expr) if (tikz) tex else expr
  num <- function(x) { s <- formatC(x, format = "fg"); if (tikz) paste0("$", s, "$") else s }
  # margins in inches; widths chosen so that the three plot regions are equal
  ML <- c(0.40, 0.14, 0.14); MR <- 0.05; CB <- 0.55
  w <- (TEXTWIDTH_IN - sum(ML) - 3 * MR - CB) / 3
  layout(matrix(1:4, 1), widths = c(w + ML + MR, CB))
  op <- par(mgp = c(1.7, 0.5, 0), tcl = -0.25, cex = 0.7, las = 1)
  on.exit(par(op))
  for (i in seq_along(MODELS)) {
    m <- names(MODELS)[i]
    d <- res[res$model == m, ]
    L1 <- sort(unique(d$lambda1)); L2 <- sort(unique(d$lambda2))
    Z <- matrix(d$theta21, length(L1), length(L2))
    par(mai = c(0.40, ML[i], 0.20, MR))
    image(L1, L2, Z, col = PAL, breaks = BR, useRaster = TRUE, axes = FALSE, xlab = "", ylab = "")
    contour(L1, L2, Z, levels = LEV, add = TRUE, drawlabels = FALSE, lwd = 0.5, col = "grey35")
    # Zero contour: Theta_{2,1} = 0 on the line lambda_1 = 0 and on a curve that crosses it,
    # which makes a saddle where contour() joins the branches into two corners. Draw the
    # line directly, and trace the curve as the zero set of Theta_{2,1} / lambda_1, which
    # is smooth and nonzero on lambda_1 = 0 (there it takes the mean of its neighbours).
    segments(0, min(L2), 0, max(L2), lwd = 1.1, col = "black")
    Rz <- Z / L1; i0 <- which(L1 == 0)
    Rz[i0, ] <- (Rz[i0 - 1, ] + Rz[i0 + 1, ]) / 2
    contour(L1, L2, Rz, levels = 0, add = TRUE, drawlabels = FALSE, lwd = 1.1, col = "black")
    at <- c(-0.8, -0.4, 0, 0.4, 0.8)
    axis(1, at = at, labels = FALSE); axis(1, at = c(-0.8, 0, 0.8), labels = num(c(-0.8, 0, 0.8)), tick = FALSE)
    axis(2, at = at, labels = if (i == 1) num(at) else FALSE)
    box()
    title(xlab = lab("$\\lambda_1$", expression(lambda[1])), line = 1.7)
    if (i == 1) title(ylab = lab("$\\lambda_2$", expression(lambda[2])), line = 1.9)
    title(main = paste("Model", m), font.main = 1, cex.main = 1, line = 0.4)
    points(MODELS[[m]]$point[1], MODELS[[m]]$point[2], pch = 21, bg = "white", cex = 0.9)
  }
  par(mai = c(0.40, 0.04, 0.20, 0.36))
  mid <- BR[-1] - diff(BR) / 2
  image(1, mid, matrix(mid, 1), col = PAL, breaks = BR, useRaster = TRUE, axes = FALSE, xlab = "", ylab = "")
  tk <- pretty(c(-zmax, zmax)); tk <- tk[abs(tk) <= zmax]
  axis(4, at = tk, labels = num(tk)); box()
  mtext(lab("$\\Theta_{2,1}$", expression(Theta[2 * "," * 1])), side = 1, line = 1.2, cex = 0.7)
}
H_IN <- 0.36 * TEXTWIDTH_IN
pdf(file.path("output", "figure1.pdf"), width = TEXTWIDTH_IN, height = H_IN)
draw(FALSE); dev.off()
options(tikzDefaultEngine = "pdftex")
tikzDevice::tikz(file.path("output", "figure1.tex"), width = TEXTWIDTH_IN, height = H_IN, standAlone = FALSE)
draw(TRUE); dev.off()

cat("\nFiles:", LOG, "output/population.csv output/figure1.pdf output/figure1.tex output/figure1_ras*.png\n")
sink()

##---------------------------------------------------------------------------
# Population coefficient of the Agg regression by lag order (Figure 1 of the paper).
# For Models 1, 3, 6 and 7, the regression of Y_tau (eq. 8) on p lags of Y_tau and
# p lags of X_tau (quarterly mean of x_t, as in the Monte Carlo) is computed in the
# population from the exact autocovariances of the monthly VAR, for p = 1, ..., 24
# and 48. H0: x -/-> y is true in the four models.
#   coef_X1 = population coefficient on X_{tau-1} (Theta_{2,1} in the paper)
#   delta   = relative reduction in the residual variance from the lags of X_tau
#   pow_n*  = approximate rejection rate 1 - F_{chi2_p(n delta)}(chi2_{p,0.95})
# The Monte Carlo rates (p <= 6) are read from output/mc_bivariate.csv when it exists.
# No simulation: deterministic, a few seconds.
#
# Usage (from the repository root):
#   Rscript scripts/06_population.R
# Output: output/population.csv, output/population_results.txt, output/figure1.tex
#         (TikZ/pgfplots code of Figure 1; needs \usepackage{pgfplots})
##---------------------------------------------------------------------------
source("R/load.R")
LOG <- start_log("population_results.txt")
H_MAX <- 160
P_SET <- c(1:24, 48)
N_AGG <- c(120, 400)
ALPHA <- 0.05
TRI   <- c(1, 2, 3, 2, 1)
FLAT  <- c(1, 1, 1) / 3
YV <- 1; XV <- 2        # z_t = (y_t, x_t)' in R/models.R

## ---- exact autocovariances G[, , h+1] = Cov(z_t, z_{t-h}) of a VAR(p) ------------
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
# A regressor is a set of terms sum_k w_k z_{var_k, t - lag_k}
term <- function(var, lag, w = 1) data.frame(var = var, lag = lag, w = w)
agg  <- function(var, end_lag, weights) term(var, end_lag + seq_along(weights) - 1, weights)
cov_pt <- function(i, l, j, s, G) {
  h <- s - l
  if (abs(h) > dim(G)[3] - 1) stop("increase H_MAX")
  if (h >= 0) G[i, j, h + 1] else G[j, i, -h + 1]
}
cov_lc <- function(a, b, G) {
  out <- 0
  for (r in seq_len(nrow(a))) for (q in seq_len(nrow(b)))
    out <- out + a$w[r] * b$w[q] * cov_pt(a$var[r], a$lag[r], b$var[q], b$lag[q], G)
  out
}
project <- function(dep, regs, G) {
  m <- length(regs); S <- matrix(0, m, m); c0 <- numeric(m)
  for (r in 1:m) {
    c0[r] <- cov_lc(regs[[r]], dep, G)
    for (q in r:m) S[r, q] <- S[q, r] <- cov_lc(regs[[r]], regs[[q]], G)
  }
  b <- solve(S, c0)
  list(coef = b, s2 = cov_lc(dep, dep, G) - sum(c0 * b))
}
approx_power <- function(delta, df, n) 1 - pchisq(qchisq(1 - ALPHA, df), df, ncp = n * delta)

res <- data.frame()
for (m in c("1", "3", "6", "7")) {
  ck <- ckpt_path("population_p24_model", m, ".rds")
  if (file.exists(ck)) { tab <- readRDS(ck); cat("checkpoint: Model", m, "\n") } else {
    G <- var_acov(MODELS[[m]]$Phi, H_MAX)
    dep <- agg(YV, 0, TRI)
    tab <- do.call(rbind, lapply(P_SET, function(p) {
      Ylags <- lapply(1:p, function(k) agg(YV, 3 * k, TRI))
      Xlags <- lapply(1:p, function(k) agg(XV, 3 * k, FLAT))
      full <- project(dep, c(Ylags, Xlags), G)
      rest <- project(dep, Ylags, G)
      delta <- (rest$s2 - full$s2) / full$s2
      row <- data.frame(model = m, p = p, coef_X1 = full$coef[p + 1], delta = delta)
      for (n in N_AGG) row[[paste0("pow_n", n)]] <- approx_power(delta, p, n)
      row
    }))
    saveRDS(tab, ck); cat("done: Model", m, "\n")
  }
  res <- rbind(res, tab)
}

# Monte Carlo rates of Table 5 (lag orders 1 to 6), if scripts/01 has been run
res$mc_n120 <- NA; res$mc_n400 <- NA
mc_file <- file.path("output", "mc_bivariate.csv")
if (file.exists(mc_file)) {
  mc <- read.csv(mc_file, colClasses = c(model = "character"))
  for (i in seq_len(nrow(res))) if (res$p[i] <= 6) for (n in N_AGG) {
    v <- mc$rate[mc$model == res$model[i] & mc$n_agg == n & mc$test == paste0("XY_Agg_p", res$p[i])]
    if (length(v) == 1) res[i, paste0("mc_n", n)] <- v
  }
} else cat("output/mc_bivariate.csv not found: the MC columns stay empty.\n")
write.csv(res, file.path("output", "population.csv"), row.names = FALSE)

op <- options(width = 140)
cat("\nFigure 1: population coefficient of the Agg regression by lag order (exact, no simulation)\n")
cat(R.version.string, "| Model 1 is the benchmark without causality.\n\n")
pr <- res
pr[, 3:ncol(pr)] <- lapply(pr[, 3:ncol(pr)], function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 4)))
print(pr, row.names = FALSE)
options(op)

## ---- Figure 1: Theta_{2,1} by lag order, p = 1..24 (TikZ/pgfplots) -----------------
fig_series <- list("3" = c("257DE0", "*"), "6" = c("F47230", "square*"), "7" = c("00B894", "triangle*"))
fig <- c("% Figure 1, generated by scripts/06_population.R. Needs \\usepackage{pgfplots}.",
         "\\begin{tikzpicture}",
         paste0("\\definecolor{m", names(fig_series), "}{HTML}{", sapply(fig_series, `[`, 1), "}"),
         "\\begin{axis}[width=0.82\\textwidth, height=0.5\\textwidth, clip=false,",
         sprintf("  xmin=0.5, xmax=24.5, xtick={1,4,8,12,16,20,24}, ymin=%.1f, ymax=0.05,",
                 floor(10 * min(res$coef_X1[res$p <= 24])) / 10 - 0.1),
         "  xlabel={Lag order $p$}, ylabel={$\\Theta_{2,1}$},",
         "  axis lines=left, tick style={black!60}, every axis label/.style={font=\\small},",
         "  ymajorgrids, grid style={black!12}, tick label style={font=\\footnotesize}]",
         "\\addplot[black!45, thin, forget plot] coordinates {(0.5,0) (24.5,0)};")
for (m in names(fig_series)) {
  s <- res[res$model == m & res$p <= 24, ]
  fig <- c(fig, sprintf("\\addplot[color=m%s, line width=1pt, mark=%s, mark size=1.4pt] coordinates {%s};",
                        m, fig_series[[m]][2], paste(sprintf("(%d,%.4f)", s$p, s$coef_X1), collapse = " ")),
           sprintf("\\node[anchor=west, font=\\small] at (axis cs:24.6,%.4f) {Model %s};", s$coef_X1[s$p == 24], m))
}
fig <- c(fig, "\\end{axis}", "\\end{tikzpicture}")
writeLines(fig, file.path("output", "figure1.tex"))
PMAX <- max(res$p)
cat("\nValues at p =", PMAX, "(limit):\n"); print(res[res$p == PMAX, c("model", "coef_X1", "delta")], row.names = FALSE)
chg <- sapply(c("3", "6", "7"), function(m) abs(res$coef_X1[res$model == m & res$p == 6] - res$coef_X1[res$model == m & res$p == PMAX]))
cat("Largest change of coef_X1 from p = 6 to p =", PMAX, ":", max(chg), "\n")
cat("\nFiles:", LOG, file.path("output", "population.csv"), file.path("output", "figure1.tex"), "\n")
sink()

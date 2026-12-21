##---------------------------------------------------------------------------
# Figure 1 of the paper: population coefficient
# Theta_{2,1} on X_{tau-1} in the Agg regression with p lags of Y_tau and X_tau,
# p = 1, ..., 24, computed from the exact autocovariances of the monthly VAR(p).
# No simulation: deterministic.
#
# One figure per model (Models 3, 6 and 7), each with two panels:
#   left:  the effect of y on x is scaled by c in {0, 0.5, 1, 2} (all y -> x
#          coefficients are multiplied by c; c = 1 is the model itself, c = 0 removes
#          the causality),
#   right: the persistence of y, theta_1, varies over {0, 0.35, model value, 0.9}.
# The curve of the model itself is black in both panels.
# Y_tau follows eq. (8) (filter 1-2-3-2-1) and X_tau is the quarterly mean of x_t,
# as in the Monte Carlo.
#
# Usage (from the repository root):
#   Rscript scripts/06_population.R
# Output: output/population.csv, output/population_results.txt, and for k = 3, 6, 7:
#         output/figure1_model<k>.pdf (PDF version) and output/figure1_model<k>.tex
#         (TikZ version made with tikzDevice, \input in the paper; width = \textwidth)
# Each curve is saved in output/checkpoints/ and skipped on a rerun.
##---------------------------------------------------------------------------
source("R/load.R")
LOG <- start_log("population_results.txt")
if (!requireNamespace("tikzDevice", quietly = TRUE)) install.packages("tikzDevice", repos = "https://cloud.r-project.org")

P_SET <- 1:24
H_MAX <- 160
TRI   <- c(1, 2, 3, 2, 1)
FLAT  <- c(1, 1, 1) / 3
YV <- 1; XV <- 2                       # z_t = (y_t, x_t)'
TEXTWIDTH_IN <- 372 / 72.27            # \textwidth of sn-jnl in inches

## ---- exact autocovariances and population projections ---------------------------------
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
theta21 <- function(Phi) {
  G <- var_acov(Phi, H_MAX)
  dep <- agg(YV, 0, TRI)
  sapply(P_SET, function(p) {
    regs <- c(lapply(1:p, function(k) agg(YV, 3 * k, TRI)), lapply(1:p, function(k) agg(XV, 3 * k, FLAT)))
    m <- length(regs); S <- matrix(0, m, m); c0 <- numeric(m)
    for (r in 1:m) {
      c0[r] <- cov_lc(regs[[r]], dep, G)
      for (q in r:m) S[r, q] <- S[q, r] <- cov_lc(regs[[r]], regs[[q]], G)
    }
    solve(S, c0)[p + 1]
  })
}

## ---- curves ---------------------------------------------------------------------------
# lag2(yy, yx, xy, xx): row 1 is the y equation, row 2 the x equation
lag2 <- function(yy, yx, xy, xx) matrix(c(yy, xy, yx, xx), 2, 2)
MODELS <- list(
  "3" = list(th1 = 0.65, make = function(c, th1) list(lag2(th1, 0, 0.25 * c, 0.5))),
  "6" = list(th1 = 0.65, make = function(c, th1) list(lag2(th1, 0, 0.4 * c, 0.5), lag2(0, 0, -0.1 * c, -0.2),
                                                       lag2(0, 0, 0.15 * c, 0), lag2(0, 0, -0.05 * c, 0))),
  "7" = list(th1 = 0.8,  make = function(c, th1) list(lag2(th1, 0, 0.75 * c, 0.8))))
C_VALS <- c(0, 0.5, 1, 2)
th_vals <- function(m) sort(unique(c(0, 0.35, MODELS[[m]]$th1, 0.9)))
SPEC <- do.call(rbind, lapply(names(MODELS), function(m) rbind(
  data.frame(model = m, panel = "c", value = C_VALS, base = C_VALS == 1),
  data.frame(model = m, panel = "theta1", value = th_vals(m), base = th_vals(m) == MODELS[[m]]$th1))))

res <- data.frame()
for (i in seq_len(nrow(SPEC))) {
  sp <- SPEC[i, ]; m <- sp$model
  ck <- ckpt_path(sprintf("population_model%s_%s_%s.rds", m, sp$panel, format(sp$value)))
  if (file.exists(ck)) { th <- readRDS(ck); cat("checkpoint: Model", m, sp$panel, "=", sp$value, "\n") } else {
    Phi <- if (sp$panel == "c") MODELS[[m]]$make(sp$value, MODELS[[m]]$th1) else MODELS[[m]]$make(1, sp$value)
    th <- theta21(Phi); saveRDS(th, ck); cat("done: Model", m, sp$panel, "=", sp$value, "\n")
  }
  res <- rbind(res, data.frame(model = m, panel = sp$panel, value = sp$value, base = sp$base, p = P_SET, theta21 = th))
}
write.csv(res, file.path("output", "population.csv"), row.names = FALSE)

cat("\nTheta_{2,1} at p = 1, 6 and", max(P_SET), "and largest change from p = 6 on\n")
summ <- do.call(rbind, lapply(split(res, list(res$model, res$panel, res$value), drop = TRUE), function(d)
  data.frame(model = d$model[1], panel = d$panel[1], value = d$value[1], base = d$base[1],
             p1 = d$theta21[d$p == 1], p6 = d$theta21[d$p == 6], pmax = d$theta21[d$p == max(P_SET)],
             change_from_6 = max(abs(d$theta21[d$p >= 6] - d$theta21[d$p == max(P_SET)])))))
summ <- summ[order(summ$model, summ$panel, summ$value), ]
print(summ, row.names = FALSE, digits = 4)

## ---- figures: one 1 x 2 figure per model (same function for PDF and TikZ) -----------
# The model itself is black; the other curves take the first three slots of a
# colorblind-validated categorical palette in a fixed order, with distinct markers for
# grayscale print.
COLS <- c("#257DE0", "#F47230", "#00B894")
PCH  <- c(15, 17, 18)
num <- function(x, tikz) { s <- formatC(x, format = "fg"); if (tikz) paste0("$", s, "$") else s }
draw_model <- function(m, tikz) {
  lab <- function(tex, expr) if (tikz) tex else expr
  op <- par(mfrow = c(1, 2), mar = c(3.1, 3.6, 1.7, 0.6), mgp = c(2.1, 0.6, 0), tcl = -0.3,
            cex = 0.75, las = 1, bty = "l")
  on.exit(par(op))
  for (pn in c("c", "theta1")) {
    d <- res[res$model == m & res$panel == pn, ]
    vals <- sort(unique(d$value))
    rng <- range(c(0, d$theta21)); yl <- c(rng[1] - 0.45 * diff(rng), rng[2] + 0.05 * diff(rng))
    plot(NA, xlim = c(1, max(P_SET)), ylim = yl, xaxt = "n", yaxt = "n",
         xlab = lab("Lag order $p$", expression("Lag order " * italic(p))),
         ylab = lab("$\\Theta_{2,1}$", expression(Theta[2 * "," * 1])), main = "")
    xt <- c(1, 4, 8, 12, 16, 20, 24); xt <- xt[xt <= max(P_SET)]
    axis(1, at = xt, labels = num(xt, tikz))
    yt <- pretty(rng, n = 4); yt <- yt[yt >= yl[1] & yt <= yl[2]]
    axis(2, at = yt, labels = num(yt, tikz))
    title(main = if (pn == "c") lab(paste0("Model ", m, ": effect of $y_t$ on $x_t$ scaled by $c$"), bquote("Model " * .(m) * ": effect of " * y[t] * " on " * x[t] * " scaled by " * italic(c)))
                 else lab(paste0("Model ", m, ": persistence of $y_t$, $\\theta_1$"), bquote("Model " * .(m) * ": persistence of " * y[t] * ", " * theta[1])),
          adj = 0, font.main = 1, cex.main = 1, line = 0.5)
    abline(h = 0, col = "grey60", lwd = 0.8)
    k <- 0; cols <- character(0); pchs <- numeric(0)
    for (v in vals) {
      s <- d[d$value == v, ]
      if (s$base[1]) { cl <- "black"; ph <- 16 } else { k <- k + 1; cl <- COLS[k]; ph <- PCH[k] }
      lines(s$p, s$theta21, col = cl, lwd = 1.6)
      points(s$p, s$theta21, col = cl, pch = ph, cex = 0.8)
      cols <- c(cols, cl); pchs <- c(pchs, ph)
    }
    leg <- if (tikz) paste0(if (pn == "c") "$c=" else "$\\theta_1=", formatC(vals, format = "fg"), "$")
           else as.expression(lapply(vals, function(v) str2lang(paste0(if (pn == "c") "italic(c)" else "theta[1]", " == ", v))))
    legend("bottom", legend = leg, col = cols, pch = pchs, lwd = 1.6, pt.cex = 0.8, ncol = 2,
           bty = "n", cex = 0.9, seg.len = 1.8, x.intersp = 0.6, text.width = NULL)
  }
}
H_IN <- 0.42 * TEXTWIDTH_IN
options(tikzDefaultEngine = "pdftex")
for (m in names(MODELS)) {
  pdf(file.path("output", sprintf("figure1_model%s.pdf", m)), width = TEXTWIDTH_IN, height = H_IN)
  draw_model(m, FALSE); dev.off()
  tikzDevice::tikz(file.path("output", sprintf("figure1_model%s.tex", m)), width = TEXTWIDTH_IN, height = H_IN, standAlone = FALSE)
  draw_model(m, TRUE); dev.off()
}

cat("
Files:", LOG, "output/population.csv", paste0("output/figure1_model", names(MODELS), rep(c(".pdf", ".tex"), each = 3)), "
")
sink()

##---------------------------------------------------------------------------
# Monte Carlo study of Section 3 for the bivariate Models 1 to 8:
#   Tables 3 and 4 (NAgg, Agg, W, W2, WB2, BB2), Table 5 (Agg by lag order),
#   Table 7 (W2 by lag choice and covariance), Table 8 (Agg with HAC covariance)
#   and Table S1 of the Online Resource (stock sampling).
#
# Tests per replication (alpha = 0.05):
#   H0: x -/-> y (aggregated dependent variable): NAgg and Agg with lag order 3,
#     Agg with stock sampling, Agg with lag orders 1 to 6, least-squares and HAC.
#   H0: y -/-> x (monthly x, quarterly Y): NAgg and Agg (order 3); W, W2, WB2, BB2
#     with p = floor(4 (n_agg/100)^(1/4)) (Schwert, 1989); W2 with one lag, with
#     the n^0.15 rule, with AIC and with HAC; W2, WB2, BB2 with stock sampling.
# The bootstraps impose H0, use 399 draws and report (1 + #{Wb >= W}) / 400.
#
# Usage (from the repository root):
#   Rscript scripts/01_monte_carlo.R [REP] [CORES]
#   REP = 1000 replications in the paper. Each model and sample size is saved in
#   output/checkpoints, and a new run skips what is already there.
# Output: output/mc_bivariate.csv, output/mc_bivariate_results.txt
##---------------------------------------------------------------------------
source("R/load.R")
library(parallel)
args  <- commandArgs(trailingOnly = TRUE)
REP   <- if (length(args) >= 1) as.integer(args[1]) else 1000
CORES <- if (length(args) >= 2) as.integer(args[2]) else max(1, detectCores() - 1)
N_AGG  <- c(120, 160, 200, 400)      # 30, 40, 50 and 100 years of quarterly data
B_BOOT <- 399
ORDERS <- 1:6
P_FIX  <- 3
PMAX   <- 6
ALPHA  <- 0.05
PRE_Q  <- 2                          # pre-sample quarters for the aggregation filter
SEED0  <- 20261101
stopifnot(REP <= 9999)
LOG <- start_log("mc_bivariate_results.txt")

for (m in names(MODELS)) {
  r <- companion_radius(MODELS[[m]]$Phi)
  if (r >= 1) stop("Model ", m, " is not stationary (radius ", round(r, 3), ")")
}

one_rep <- function(i, m, n_agg, seed) {
  set.seed(seed)
  M <- 3 * (n_agg + PRE_Q)
  z <- sim_var(MODELS[[m]]$Phi, M)
  y <- z[1, ]; x <- z[2, ]
  keepq <- (PRE_Q + 1):(n_agg + PRE_Q)
  keepm <- (3 * PRE_Q + 1):M
  Yf <- agg_flow_y(y)[keepq];  Xf <- agg_flow_x(x)[keepq]
  Ys <- agg_stock_y(y)[keepq]; Xs <- agg_stock_x(x)[keepq]
  ym <- y[keepm]; xm <- x[keepm]
  rej <- function(p) as.integer(p < ALPHA)
  out <- c()
  ## H0: x -/-> y
  out["XY_NAgg"]      <- rej(granger_test(ym, xm, P_FIX)$p)
  out["XY_Agg"]       <- rej(granger_test(Yf, Xf, P_FIX)$p)
  out["XY_Agg_stock"] <- rej(granger_test(Ys, Xs, P_FIX)$p)
  for (p in ORDERS) {
    out[paste0("XY_Agg_p", p)]    <- rej(granger_test(Yf, Xf, p)$p)
    out[paste0("XY_AggHAC_p", p)] <- rej(granger_test(Yf, Xf, p, cov = "hac")$p)
  }
  ## H0: y -/-> x
  ogx <- ogy <- schwert_lag(n_agg)
  out["YX_NAgg"]       <- rej(granger_test(xm, ym, P_FIX)$p)
  out["YX_Agg"]        <- rej(granger_test(Xf, Yf, P_FIX)$p)
  out["YX_W"]          <- rej(mf_test(xm, Yf, ogx, ogy, lag2 = FALSE)$p)
  out["YX_W2"]         <- rej(mf_test(xm, Yf, ogx, ogy)$p)
  out["YX_WB2"]        <- rej(mf_boot(xm, Yf, ogx, ogy, B_BOOT, "wild")$p)
  out["YX_BB2"]        <- rej(mf_boot(xm, Yf, ogx, ogy, B_BOOT, "block")$p)
  out["YX_W2_rule015"] <- rej(mf_test(xm, Yf, round((3 * n_agg + 1)^0.15), round(n_agg^0.15))$p)
  out["YX_W2_1lag"]    <- rej(mf_test(xm, Yf, 1, 1)$p)
  la <- mf_aic(xm, Yf, PMAX)
  out["YX_W2_AIC"]     <- rej(mf_test(xm, Yf, la[1], la[2])$p)
  out["YX_W2_HAC"]     <- rej(mf_test(xm, Yf, ogx, ogy, cov = "hac")$p)
  out["YX_W2_stock"]   <- rej(mf_test(xm, Ys, ogx, ogy)$p)
  out["YX_WB2_stock"]  <- rej(mf_boot(xm, Ys, ogx, ogy, B_BOOT, "wild")$p)
  out["YX_BB2_stock"]  <- rej(mf_boot(xm, Ys, ogx, ogy, B_BOOT, "block")$p)
  out
}

cl <- makeCluster(CORES)
clusterCall(cl, setwd, getwd())
clusterExport(cl, c("one_rep", "PRE_Q", "P_FIX", "PMAX", "ORDERS", "ALPHA", "B_BOOT"))
invisible(clusterEvalQ(cl, source("R/load.R")))

start_time <- Sys.time()
res <- data.frame()
for (m in names(MODELS)) {
  midx <- match(m, names(MODELS))
  for (k in seq_along(N_AGG)) {
    n_agg <- N_AGG[k]
    ck <- ckpt_path(sprintf("mc_model%s_n%d_R%d.rds", m, n_agg, REP))
    if (file.exists(ck)) {
      cell <- readRDS(ck); cat(sprintf("%-8s n_agg = %3d  checkpoint\n", MODELS[[m]]$label, n_agg))
    } else {
      seeds <- SEED0 + 1e6 * midx + 1e4 * k + (1:REP)
      t0 <- Sys.time()
      R <- do.call(rbind, parLapply(cl, 1:REP, function(i, m, n_agg, seeds) one_rep(i, m, n_agg, seeds[i]),
                                    m = m, n_agg = n_agg, seeds = seeds))
      rate <- colMeans(R)
      cell <- data.frame(model = m, n_agg = n_agg, test = names(rate), rate = rate,
                         reps = REP, row.names = NULL)
      saveRDS(cell, ck)
      cat(sprintf("%-8s n_agg = %3d  done in %5.1f min\n", MODELS[[m]]$label, n_agg,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
    res <- rbind(res, cell)
  }
}
stopCluster(cl)
write.csv(res, file.path("output", "mc_bivariate.csv"), row.names = FALSE)

## ---- tables in the layout of the paper ------------------------------------------
wide <- function(models, tests) {
  do.call(rbind, lapply(models, function(m) {
    sub <- res[res$model == m, ]
    tab <- sapply(tests, function(tt) sapply(N_AGG, function(n) sub$rate[sub$test == tt & sub$n_agg == n]))
    data.frame(model = MODELS[[m]]$label, n_agg = N_AGG,
               round(matrix(tab, length(N_AGG), dimnames = list(NULL, tests)), 3), check.names = FALSE)
  }))
}
T34 <- c("XY_NAgg", "XY_Agg", "YX_NAgg", "YX_Agg", "YX_W", "YX_W2", "YX_WB2", "YX_BB2")
op <- options(width = 200)
cat("\nRejection rates at alpha = 0.05,", REP, "replications, seed base", SEED0, "|", R.version.string, "\n")
cat("\n=== Table 3: Models 1 to 4 ===\n");                 print(wide(c("1", "2", "3", "4"), T34), row.names = FALSE)
cat("\n=== Table 4: Models 5 to 8 ===\n");                 print(wide(c("5", "6", "7", "8"), T34), row.names = FALSE)
cat("\n=== Table 5: Agg, H0 x -/-> y, by lag order ===\n"); print(wide(c("1", "3", "6", "7"), paste0("XY_Agg_p", ORDERS)), row.names = FALSE)
cat("\n=== Table 7: W2 under H0 y -/-> x by lag choice and covariance ===\n")
print(wide(c("1", "2", "5", "8"), c("YX_W2_1lag", "YX_W2_rule015", "YX_W2", "YX_W2_AIC", "YX_W2_HAC", "YX_WB2", "YX_BB2")), row.names = FALSE)
cat("\n=== Table 8: Agg, H0 x -/-> y, HAC covariance, by lag order ===\n")
print(wide(c("1", "3", "7"), paste0("XY_AggHAC_p", ORDERS)), row.names = FALSE)
cat("\n=== Table S1: stock sampling ===\n")
print(wide(names(MODELS), c("XY_Agg_stock", "YX_W2_stock", "YX_WB2_stock", "YX_BB2_stock")), row.names = FALSE)
options(op)
cat("\nDone in", round(difftime(Sys.time(), start_time, units = "mins"), 1), "min.\n")
cat("Files:", LOG, file.path("output", "mc_bivariate.csv"), "\n")
sink()

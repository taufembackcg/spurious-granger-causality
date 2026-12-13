##---------------------------------------------------------------------------
# Trivariate extension of Section 3 (Table 8): Models 9 to 11 add a third series
# w_t to Model 3. In all three models x -/-> y holds in the trivariate and in the
# bivariate (y, x) system. Tests under H0: x -/-> y (alpha = 0.05): NAgg with
# lag order 3 and Agg with lag orders 3 and 6, bivariate and with lags of the
# third series as a control. Y follows eq. (10); X and W are quarterly means.
#
# Usage (from the repository root):
#   Rscript scripts/02_monte_carlo_trivariate.R [REP] [CORES]     (REP = 1000 in the paper)
# Output: output/mc_trivariate.csv, output/mc_trivariate_results.txt
##---------------------------------------------------------------------------
source("R/load.R")
library(parallel)
args  <- commandArgs(trailingOnly = TRUE)
REP   <- if (length(args) >= 1) as.integer(args[1]) else 1000
CORES <- if (length(args) >= 2) as.integer(args[2]) else max(1, detectCores() - 1)
N_AGG <- c(120, 160, 200, 400)
P_FIX <- 3
ALPHA <- 0.05
PRE_Q <- 2
SEED0 <- 20261102
stopifnot(REP <= 9999)
LOG <- start_log("mc_trivariate_results.txt")

for (m in names(MODELS3)) {
  r <- companion_radius(MODELS3[[m]]$Phi)
  if (r >= 1) stop("Model ", m, " is not stationary (radius ", round(r, 3), ")")
}

one_rep3 <- function(i, m, n_agg, seed) {
  set.seed(seed)
  M <- 3 * (n_agg + PRE_Q)
  z <- sim_var(MODELS3[[m]]$Phi, M)
  keepq <- (PRE_Q + 1):(n_agg + PRE_Q)
  keepm <- (3 * PRE_Q + 1):M
  Y <- agg_flow_y(z[1, ])[keepq]
  X <- agg_flow_x(z[2, ])[keepq]
  W <- agg_flow_x(z[3, ])[keepq]
  ym <- z[1, keepm]; xm <- z[2, keepm]; wm <- z[3, keepm]
  rej <- function(p) as.integer(p < ALPHA)
  c(NAgg_biv    = rej(granger_test(ym, xm, P_FIX)$p),
    NAgg_triv   = rej(granger_test(ym, xm, P_FIX, ctrl = wm)$p),
    Agg_biv     = rej(granger_test(Y, X, P_FIX)$p),
    Agg_triv    = rej(granger_test(Y, X, P_FIX, ctrl = W)$p),
    Agg_biv_p6  = rej(granger_test(Y, X, 6)$p),
    Agg_triv_p6 = rej(granger_test(Y, X, 6, ctrl = W)$p))
}

cl <- makeCluster(CORES)
clusterCall(cl, setwd, getwd())
clusterExport(cl, c("one_rep3", "PRE_Q", "P_FIX", "ALPHA"))
invisible(clusterEvalQ(cl, source("R/load.R")))

start_time <- Sys.time()
res <- data.frame()
for (m in names(MODELS3)) {
  midx <- match(m, names(MODELS3))
  for (k in seq_along(N_AGG)) {
    ck <- ckpt_path(sprintf("mc3_model%s_n%d_R%d.rds", m, N_AGG[k], REP))
    if (file.exists(ck)) {
      cell <- readRDS(ck); cat(sprintf("Model %-3s n_agg = %3d  checkpoint\n", m, N_AGG[k]))
    } else {
      seeds <- SEED0 + 1e6 * midx + 1e4 * k + (1:REP)
      R <- parLapply(cl, 1:REP, function(i, m, n_agg, seeds) one_rep3(i, m, n_agg, seeds[i]),
                     m = m, n_agg = N_AGG[k], seeds = seeds)
      rate <- colMeans(do.call(rbind, R))
      cell <- data.frame(model = m, n_agg = N_AGG[k], test = names(rate), rate = rate,
                         reps = REP, row.names = NULL)
      saveRDS(cell, ck)
      cat(sprintf("Model %-3s n_agg = %3d  done\n", m, N_AGG[k]))
    }
    res <- rbind(res, cell)
  }
}
stopCluster(cl)
write.csv(res, file.path("output", "mc_trivariate.csv"), row.names = FALSE)

tests <- unique(res$test)
op <- options(width = 200)
cat("\n=== Table 8: Agg under H0 x -/-> y, bivariate vs trivariate,", REP, "replications ===\n")
for (m in names(MODELS3)) {
  cat("\n", MODELS3[[m]]$label, "\n")
  sub <- res[res$model == m, ]
  tab <- sapply(tests, function(tt) sub$rate[sub$test == tt])
  print(data.frame(n_agg = N_AGG, round(matrix(tab, length(N_AGG), dimnames = list(NULL, tests)), 3)),
        row.names = FALSE)
}
options(op)
cat("\nDone in", round(difftime(Sys.time(), start_time, units = "mins"), 1), "min.\n")
cat("Files:", LOG, file.path("output", "mc_trivariate.csv"), "\n")
sink()

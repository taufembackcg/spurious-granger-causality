##---------------------------------------------------------------------------
# Empirical application of Section 4: Agg, W2, WB2 and BB2 tests between U.S.
# quarterly GDP and six monthly indicators (Table 10 and Tables S2 to S5).
#
#   Panel A: GDP, OIL and CPI (information set of Ghysels, Hill and Motegi, 2016).
#            Each test controls for lags of the other indicator.
#   Panel B: GDP and the six indicators. Each test controls for lags of the other five.
# Every regression has an intercept. Lags: p = floor(4 (n/100)^(1/4)) (Schwert, 1989),
# or chosen by AIC with at most six lags. Agg and W2 use the prewhitened Newey-West
# covariance (sandwich::NeweyWest), as in the Monte Carlo. The bootstraps WB2 and BB2
# impose H0, keep the control lags in the restricted fit, use 399 draws and compute
# the Wald statistic with the least-squares covariance, as in the Monte Carlo.
# Samples: 1995Q1 to the last complete quarter (2025Q3 with the November 2026
# vintage), 1995Q1-2019Q4, and the full sample without 2020Q2 and 2020Q3.
#
# Usage (from the repository root): Rscript scripts/03_empirical.R [B_BOOT]
# Output: output/empirical_tests.csv, output/empirical_results.txt
##---------------------------------------------------------------------------
source("R/load.R")
args   <- commandArgs(trailingOnly = TRUE)
B_BOOT <- if (length(args) >= 1) as.integer(args[1]) else 399
MD_FILE <- file.path("data", "2026-11-md.csv")
QD_FILE <- file.path("data", "2026-11-qd.csv")
PMAX <- 6
SEED <- 123
LOG  <- start_log("empirical_results.txt")

d  <- load_application_data(MD_FILE, QD_FILE)
xm <- d$xm; Y <- d$Y; nq <- length(Y)
Xq <- apply(xm, 2, agg_flow_y)            # 1-2-3-2-1 aggregate of each indicator
qlab <- paste0(format(d$qdates, "%Y"), "Q", as.numeric(format(d$qdates, "%m")) %/% 3)
yr   <- as.numeric(format(d$qdates, "%Y"))
BL_SIZE <- round(nq^(1 / 3))
cat("Data:", MD_FILE, "and", QD_FILE, "| sample", qlab[1], "to", qlab[nq], "(", nq, "quarters )\n")
cat("Transformation codes:", paste(names(SERIES), d$tcode_md, sep = "=", collapse = ", "),
    ", GDP =", d$tcode_gdp, "| block length", BL_SIZE, "\n\n")

SAMPLES <- list(full    = rep(TRUE, nq),
                pre2020 = yr <= 2019,
                no2020Q2Q3 = !(qlab %in% c("2020Q2", "2020Q3")))
PANELS  <- list(A = c("OIL", "CPI"), B = names(SERIES))
ones <- matrix(1, nq, 1)

run_panel <- function(pool, keep, lr) {
  ps <- schwert_lag(sum(keep))
  do.call(rbind, lapply(pool, function(v) {
    oth <- setdiff(pool, v)
    ctrlq <- Xq[, oth, drop = FALSE]; ctrlm <- xm[, oth, drop = FALSE]
    # Agg, H0: x -/-> GDP and H0: GDP -/-> x
    p1 <- if (lr == "aic") granger_aic(Y, Xq[, v], PMAX, ctrl = ctrlq, exog = ones, keep = keep) else ps
    a1 <- granger_test(Y, Xq[, v], p1, cov = "hac", ctrl = ctrlq, exog = ones, keep = keep)
    p2 <- if (lr == "aic") granger_aic(Xq[, v], Y, PMAX, ctrl = ctrlq, exog = ones, keep = keep) else ps
    a2 <- granger_test(Xq[, v], Y, p2, cov = "hac", ctrl = ctrlq, exog = ones, keep = keep)
    # W2, WB2, BB2, H0: GDP -/-> x
    lw <- if (lr == "aic") mf_aic(xm[, v], Y, PMAX, ctrl = ctrlm, exog = ones, keep = keep, joint = FALSE) else c(ps, ps)
    w2 <- mf_test(xm[, v], Y, lw[1], lw[2], cov = "hac", ctrl = ctrlm, exog = ones, keep = keep)
    set.seed(SEED)
    wb <- mf_boot(xm[, v], Y, lw[1], lw[2], B_BOOT, "wild", cov = "ols",
                  ctrl = ctrlm, exog = ones, keep = keep)
    set.seed(SEED)
    bb <- mf_boot(xm[, v], Y, lw[1], lw[2], B_BOOT, "block", cov = "ols", bl_size = BL_SIZE,
                  ctrl = ctrlm, exog = ones, keep = keep)
    data.frame(var = v, lag_Agg_XtoGDP = p1, Agg_XtoGDP = a1$p, lag_Agg_GDPtoX = p2,
               Agg_GDPtoX = a2$p, lag_W2 = lw[1], W2 = w2$p, WB2 = wb$p, BB2 = bb$p, n_W2 = w2$n)
  }))
}

start_time <- Sys.time()
res <- data.frame()
for (lr in c("schwert", "aic")) for (pn in names(PANELS)) for (sm in names(SAMPLES)) {
  ck <- ckpt_path(sprintf("emp_%s_panel%s_%s_B%d.rds", lr, pn, sm, B_BOOT))
  if (file.exists(ck)) {
    r <- readRDS(ck); cat("checkpoint:", lr, pn, sm, "\n")
  } else {
    r <- data.frame(lags = lr, panel = pn, sample = sm, run_panel(PANELS[[pn]], SAMPLES[[sm]], lr))
    saveRDS(r, ck); cat("done:", lr, pn, sm, "\n")
  }
  res <- rbind(res, r)
}
write.csv(res, file.path("output", "empirical_tests.csv"), row.names = FALSE)

op <- options(width = 160)
for (lr in c("schwert", "aic")) for (pn in names(PANELS)) for (sm in names(SAMPLES)) {
  cat("\nPanel", pn, "| lags:", lr, "| sample:", sm, "\n")
  t <- res[res$lags == lr & res$panel == pn & res$sample == sm, -(1:3)]
  for (cc in c("Agg_XtoGDP", "Agg_GDPtoX", "W2", "WB2", "BB2")) t[[cc]] <- fmt_p(t[[cc]])
  print(t, row.names = FALSE)
}
options(op)
cat("\nDone in", round(difftime(Sys.time(), start_time, units = "mins"), 1), "min.\n")
cat("Files:", LOG, file.path("output", "empirical_tests.csv"), "\n")
sink()

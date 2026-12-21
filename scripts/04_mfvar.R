##---------------------------------------------------------------------------
# MF-VAR Granger causality test of Ghysels, Hill and Motegi (2016) for Table 10:
# MF-VAR(1), horizon 1, Newey-West covariance, parametric bootstrap with 399 draws.
# Panel A stacks GDP, OIL and CPI; Panel B stacks GDP and the six indicators.
# Each series is demeaned within the sample. Samples: 1995Q1 to the last complete
# quarter and 1995Q1-2019Q4.
#
# Usage (from the repository root): Rscript scripts/04_mfvar.R [B_BOOT]
# Output: output/mfvar_tests.csv, output/mfvar_results.txt
##---------------------------------------------------------------------------
source("R/load.R")
args   <- commandArgs(trailingOnly = TRUE)
B_BOOT <- if (length(args) >= 1) as.integer(args[1]) else 399
MD_FILE <- file.path("data", "2026-11-md.csv")
QD_FILE <- file.path("data", "2026-11-qd.csv")
M <- 3; P_MF <- 1; H <- 1; SEED <- 123
LOG <- start_log("mfvar_results.txt")

d <- load_application_data(MD_FILE, QD_FILE)
cat("Data:", MD_FILE, "and", QD_FILE, "| 1995Q1 to", format(d$end, "%Y-%m"), "(", length(d$Y), "quarters )\n")
cat("MF-VAR(", P_MF, "), h = ", H, ", ", B_BOOT, " bootstrap draws, seed ", SEED, "\n\n", sep = "")

PANELS  <- list(A = c("OIL", "CPI"), B = names(SERIES))
SAMPLES <- list(full = length(d$Y), pre2020 = 100)     # number of quarters from 1995Q1

start_time <- Sys.time()
res <- data.frame()
for (pn in names(PANELS)) for (sm in names(SAMPLES)) {
  v <- PANELS[[pn]]; nq <- SAMPLES[[sm]]
  ck <- ckpt_path(sprintf("mfvar_panel%s_%s_B%d.rds", pn, sm, B_BOOT))
  if (file.exists(ck)) {
    cell <- readRDS(ck); cat("checkpoint:", pn, sm, "\n")
  } else {
    D <- build_mf(d$xm[seq_len(3 * nq), v, drop = FALSE], d$Y[seq_len(nq)], M)
    set.seed(SEED)
    est <- VAR_est1(D, P_MF, H, "NW")
    pv  <- MFCTGK_all1(est, M, length(v), B_BOOT, 0, c(v, "GDPC1"))
    cell <- data.frame(panel = pn, sample = sm, var = v,
                       MFVAR_XtoGDP = pv["GDPC1", v],     # H0: x does not cause GDP
                       MFVAR_GDPtoX = pv[v, "GDPC1"])     # H0: GDP does not cause x
    saveRDS(cell, ck); cat("done:", pn, sm, "\n")
  }
  res <- rbind(res, cell)
}
write.csv(res, file.path("output", "mfvar_tests.csv"), row.names = FALSE)
out <- res
out[, 4:5] <- lapply(out[, 4:5], function(z) formatC(z, format = "f", digits = 3))
cat("\n"); print(out, row.names = FALSE)
cat("\nDone in", round(difftime(Sys.time(), start_time, units = "mins"), 1), "min.\n")
cat("Files:", LOG, file.path("output", "mfvar_tests.csv"), "\n")
sink()

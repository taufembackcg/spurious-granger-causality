##---------------------------------------------------------------------------
# Runs the whole replication in order. A script whose final output already exists
# is skipped, and each script resumes from its checkpoints in output/checkpoints.
#
# Usage (from the repository root):
#   Rscript run_all.R            full replication (1,000 replications, 399 bootstrap draws)
#   Rscript run_all.R quick      fast check of the code (20 replications, 19 draws);
#                                its results do not match the paper
##---------------------------------------------------------------------------
quick <- "quick" %in% commandArgs(trailingOnly = TRUE)
REP <- if (quick) "20" else "1000"
B   <- if (quick) "19" else "399"
rscript <- file.path(R.home("bin"), "Rscript")
steps <- list(
  list(script = "scripts/00_download_data.R",          args = character(), out = NULL),
  list(script = "scripts/01_monte_carlo.R",            args = REP, out = "output/mc_bivariate.csv"),
  list(script = "scripts/02_monte_carlo_trivariate.R", args = REP, out = "output/mc_trivariate.csv"),
  list(script = "scripts/03_empirical.R",              args = B,   out = "output/empirical_tests.csv"),
  list(script = "scripts/04_mfvar.R",                  args = B,   out = "output/mfvar_tests.csv"),
  list(script = "scripts/05_tables.R",                 args = character(), out = "output/table9.tex"),
  list(script = "scripts/06_population.R",             args = character(), out = "output/figure1_model7.tex"))
# Outputs of a quick run are never kept as final results
marker <- file.path("output", "QUICK_RUN")
if (!quick && file.exists(marker)) {
  unlink(Filter(Negate(is.null), lapply(steps, `[[`, "out"))); unlink(marker)
}
if (quick) {
  dir.create("output", showWarnings = FALSE)
  unlink(Filter(Negate(is.null), lapply(steps, `[[`, "out")))
  writeLines("Outputs of Rscript run_all.R quick, not the results of the paper.", marker)
}
for (s in steps) {
  if (!is.null(s$out) && file.exists(s$out)) { cat("Skipping", s$script, "(", s$out, "exists )\n"); next }
  cat("\n>>> Running", s$script, "\n")
  status <- system2(rscript, c(s$script, s$args))
  if (status != 0) stop(s$script, " failed with status ", status)
}
cat("\nResults in output/: mc_bivariate_results.txt, mc_trivariate_results.txt,",
    "empirical_results.txt, mfvar_results.txt, tables_results.txt, population_results.txt and the CSV and .tex files.\n")

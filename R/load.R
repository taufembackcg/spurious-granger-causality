##---------------------------------------------------------------------------
# Loads every function of the replication package. Run the scripts from the
# repository root, e.g. Rscript scripts/03_empirical.R
##---------------------------------------------------------------------------
for (f in c("models.R", "aggregation.R", "tests.R", "data.R", "mfvar.R"))
  source(file.path("R", f))

# Write everything printed to the console also to a log file in output/
start_log <- function(name) {
  dir.create("output", showWarnings = FALSE)
  f <- file.path("output", name)
  sink(f, split = TRUE)
  f
}

# Checkpoint folder for intermediate results (a stopped run resumes from here)
ckpt_path <- function(...) {
  d <- file.path("output", "checkpoints")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, paste0(...))
}

# p-value formatting of the paper: two decimals, <0.01 below 0.005
fmt_p <- function(p) ifelse(p < 0.005, "<0.01", formatC(p, format = "f", digits = 2))

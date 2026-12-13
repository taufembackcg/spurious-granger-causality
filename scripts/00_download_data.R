##---------------------------------------------------------------------------
# Downloads the November 2026 vintage of FRED-MD and FRED-QD (McCracken and Ng)
# from the St. Louis Fed and checks the files against the MD5 sums of the
# files used in the paper.
# Source: https://www.stlouisfed.org/research/economists/mccracken/fred-databases
# Usage (from the repository root): Rscript scripts/00_download_data.R
##---------------------------------------------------------------------------
URL <- "https://www.stlouisfed.org/-/media/project/frbstl/stlouisfed/research/fred-md"
FILES <- list(
  list(url = paste0(URL, "/monthly/2026-11-md.csv"),   file = "data/2026-11-md.csv",
       md5 = "3174ebcd3899173df83a865e1eaa6275"),
  list(url = paste0(URL, "/quarterly/2026-11-qd.csv"), file = "data/2026-11-qd.csv",
       md5 = "0f83060e37d8996adb78b505ac5baad6"))

dir.create("data", showWarnings = FALSE)
for (f in FILES) {
  if (!file.exists(f$file)) {
    cat("Downloading", f$url, "\n")
    download.file(f$url, f$file, mode = "wb", quiet = TRUE)
  }
  ok <- unname(tools::md5sum(f$file)) == f$md5
  cat(sprintf("%-22s MD5 %s\n", f$file, if (ok) "matches the paper" else "DIFFERS from the paper"))
  if (!ok) warning(f$file, " differs from the file used in the paper; results may differ.")
}

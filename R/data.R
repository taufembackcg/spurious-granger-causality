##---------------------------------------------------------------------------
# Data for the empirical application (Section 4 of the paper): FRED-MD and
# FRED-QD (McCracken and Ng), transformed with their transformation codes.
##---------------------------------------------------------------------------

# Indicators of the application and their FRED-MD mnemonics
SERIES <- c(OIL = "OILPRICEx", CPI = "CPIAUCSL", EMP = "PAYEMS",
            INC = "W875RX1", IP = "INDPRO", IS = "CMRMTSPLx")

# McCracken-Ng transformation codes
tcode_transform <- function(v, tc) {
  d <- function(u) c(NA, diff(u))
  switch(as.character(tc),
         "1" = v, "2" = d(v), "3" = d(d(v)), "4" = log(v), "5" = d(log(v)),
         "6" = d(d(log(v))), "7" = d(c(NA, v[-1] / v[-length(v)] - 1)),
         stop("unknown tcode ", tc))
}

# Monthly indicators: list(date, x = transformed series (columns = names(SERIES)), tcode)
read_fred_md <- function(file, series = SERIES) {
  raw <- read.csv(file, check.names = FALSE)
  tc  <- raw[1, ]
  md  <- raw[-1, ]
  md  <- md[md$sasdate != "", ]
  x   <- sapply(series, function(s) tcode_transform(as.numeric(md[[s]]), tc[[s]]))
  list(date = as.Date(md$sasdate, "%m/%d/%Y"), x = x,
       tcode = sapply(series, function(s) tc[[s]]))
}

# Quarterly GDP growth (GDPC1). Dates are the first day of the last month of each quarter.
read_fred_qd <- function(file) {
  raw <- read.csv(file, check.names = FALSE)
  tc  <- raw[raw$sasdate == "transform", "GDPC1"]
  qd  <- raw[!(raw$sasdate %in% c("factors", "transform", "")), ]
  list(date = as.Date(qd$sasdate, "%m/%d/%Y"),
       y = tcode_transform(as.numeric(qd$GDPC1), tc), tcode = tc)
}

# Last month of the last quarter for which GDP and the three months of every
# indicator are available, with no missing value between 'start' and that month.
last_complete_quarter <- function(md_d, xm_all, qd_d, gdp, start) {
  ok_m <- md_d >= start & stats::complete.cases(xm_all)
  ok_m[md_d < start] <- TRUE
  first_bad <- which(md_d >= start & !ok_m)
  last_m <- if (length(first_bad)) md_d[min(first_bad) - 1] else max(md_d)
  cand <- qd_d[qd_d <= last_m & !is.na(gdp) & qd_d >= start]
  cand <- cand[as.numeric(format(cand, "%m")) %% 3 == 0]
  if (!length(cand)) stop("no complete quarter after ", start)
  end <- max(cand)
  stopifnot(!anyNA(gdp[qd_d >= start & qd_d <= end]))
  end
}

# Estimation data from 1995Q1 to the last complete quarter
load_application_data <- function(md_file, qd_file, start = as.Date("1995-01-01")) {
  md <- read_fred_md(md_file)
  qd <- read_fred_qd(qd_file)
  end <- last_complete_quarter(md$date, md$x, qd$date, qd$y, start)
  wm <- md$date >= start & md$date <= end
  first_q <- seq(start, by = "month", length.out = 3)[3]   # last month of the first quarter
  wq <- qd$date >= first_q & qd$date <= end
  out <- list(xm = md$x[wm, , drop = FALSE], mdates = md$date[wm],
              Y = qd$y[wq], qdates = qd$date[wq], end = end,
              tcode_md = md$tcode, tcode_gdp = qd$tcode)
  stopifnot(nrow(out$xm) == 3 * length(out$Y), !anyNA(out$xm), !anyNA(out$Y),
            all(format(out$mdates[seq(3, nrow(out$xm), 3)], "%Y-%m") ==
                format(out$qdates, "%Y-%m")))
  out
}

# Stacked mixed-frequency matrix of the MF-VAR: [all series in month 1, month 2,
# month 3, GDP], each series demeaned (the MF-VAR test has no constant).
build_mf <- function(xmon, y, m = 3) {
  xmon <- sweep(xmon, 2, colMeans(xmon))
  y <- y - mean(y)
  KH <- ncol(xmon); nq <- length(y)
  D <- matrix(NA_real_, nq, m * KH + 1)
  for (t in seq_len(nq)) {
    rows <- (t - 1) * m + seq_len(m)
    for (k in seq_len(m)) D[t, (k - 1) * KH + seq_len(KH)] <- xmon[rows[k], ]
    D[t, m * KH + 1] <- y[t]
  }
  D
}

##---------------------------------------------------------------------------
# Builds Table 9 of the paper and Tables S2 to S5 of the Online Resource from
# output/empirical_tests.csv and output/mfvar_tests.csv. P-values have two
# decimals, <0.01 marks values below 0.005, and bold marks values below 0.05.
#
# Usage (from the repository root): Rscript scripts/05_tables.R
# Output: output/table9.tex, output/table9.csv, output/tableS2.tex to output/tableS5.tex,
#         output/tables_results.txt
##---------------------------------------------------------------------------
source("R/load.R")
LOG <- start_log("tables_results.txt")
E <- read.csv(file.path("output", "empirical_tests.csv"))
M <- read.csv(file.path("output", "mfvar_tests.csv"))
tex_p <- function(p) { s <- fmt_p(p); s <- sub("<", "$<$", s, fixed = TRUE); ifelse(p < 0.05, paste0("\\textbf{", s, "}"), s) }
NOT <- "$\\not\\xrightarrow{}$"

## ---- Table 9: Schwert lags, full sample and 1995-2019 -------------------------------
t9 <- list(); tex <- c()
for (pn in c("A", "B")) {
  vs <- unique(E$var[E$panel == pn])
  tex <- c(tex, if (pn == "A") "\\multicolumn{13}{l}{Panel A: GDP, OIL and CPI} \\\\[2pt]"
                else c("\\midrule", "\\multicolumn{13}{l}{Panel B: GDP and the six indicators} \\\\[2pt]"))
  for (v in vs) {
    get <- function(sm) list(e = E[E$lags == "schwert" & E$panel == pn & E$sample == sm & E$var == v, ],
                             m = M[M$panel == pn & M$sample == sm & M$var == v, ])
    f <- get("full"); p <- get("pre2020")
    x2y <- c(f$e$Agg_XtoGDP, f$m$MFVAR_XtoGDP, NA, NA, NA, p$e$Agg_XtoGDP, p$m$MFVAR_XtoGDP, NA, NA, NA)
    y2x <- c(f$e$Agg_GDPtoX, f$m$MFVAR_GDPtoX, f$e$W2, f$e$WB2, f$e$BB2,
             p$e$Agg_GDPtoX, p$m$MFVAR_GDPtoX, p$e$W2, p$e$WB2, p$e$BB2)
    t9[[length(t9) + 1]] <- data.frame(panel = pn, direction = c(paste(v, "-/-> GDP"), paste("GDP -/->", v)),
                                       rbind(x2y, y2x), row.names = NULL)
    cell <- function(z) ifelse(is.na(z), "-", tex_p(z))
    tex <- c(tex, paste(c(v, NOT, "GDP", cell(x2y)), collapse = " & "),
             paste(c("GDP", NOT, v, cell(y2x)), collapse = " & "))
    tex[length(tex) - 1] <- paste(tex[length(tex) - 1], "\\\\")
    tex[length(tex)] <- paste(tex[length(tex)], if (v != tail(vs, 1)) "\\\\[3pt]" else "\\\\")
  }
}
t9 <- do.call(rbind, t9)
names(t9)[3:12] <- paste(rep(c("Agg", "MFVAR", "W2", "WB2", "BB2"), 2), rep(c("full", "1995_2019"), each = 5), sep = "_")
write.csv(t9, file.path("output", "table9.csv"), row.names = FALSE)
writeLines(tex, file.path("output", "table9.tex"))
cat("Table 9 (Schwert lags)\n"); print(cbind(t9[, 1:2], lapply(t9[, 3:12], function(z) ifelse(is.na(z), "-", fmt_p(z)))), row.names = FALSE)

## ---- Tables S2 to S5: both lag rules, three samples ------------------------------------
LAB <- c(full = "Full sample", pre2020 = "1995--2019", no2020Q2Q3 = "Full sample without 2020Q2 and 2020Q3")
for (tab in list(c("S2", "schwert", "A"), c("S3", "schwert", "B"), c("S4", "aic", "A"), c("S5", "aic", "B"))) {
  sub <- E[E$lags == tab[2] & E$panel == tab[3], ]
  tex <- c()
  for (sm in names(LAB)) {
    s <- sub[sub$sample == sm, ]
    tex <- c(tex, if (sm != "full") "\\midrule", sprintf("\\multicolumn{8}{c}{%s} \\\\", LAB[sm]))
    pa <- if (tab[2] == "schwert") s$lag_Agg_XtoGDP else paste(s$lag_Agg_XtoGDP, s$lag_Agg_GDPtoX, sep = ", ")
    tex <- c(tex, paste0(paste(s$var, pa, tex_p(s$Agg_XtoGDP), tex_p(s$Agg_GDPtoX), s$lag_W2,
                               tex_p(s$W2), tex_p(s$WB2), tex_p(s$BB2), sep = " & "), " \\\\"))
  }
  writeLines(tex, file.path("output", paste0("table", tab[1], ".tex")))
  cat("\nTable", tab[1], "| lags:", tab[2], "| panel:", tab[3], "\n")
  print(cbind(sub[, c("sample", "var", "lag_Agg_XtoGDP", "lag_Agg_GDPtoX", "lag_W2")],
              lapply(sub[, c("Agg_XtoGDP", "Agg_GDPtoX", "W2", "WB2", "BB2")], fmt_p)), row.names = FALSE)
}
cat("\nFiles:", LOG, "output/table9.tex output/table9.csv output/tableS2.tex output/tableS3.tex",
    "output/tableS4.tex output/tableS5.tex\n")
sink()

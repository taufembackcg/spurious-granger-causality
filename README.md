# Replication code: Spurious Granger Causality from Temporal Aggregation

This repository replicates the Monte Carlo study and the empirical application of

> Taufemback, C. G. and Chaves, R. B. *Spurious Granger Causality from Temporal
> Aggregation: Bias Structure and Evidence from U.S. Macroeconomic Data*.

All code is in R. Reusable functions are in `R/`, and the scripts that produce the
results of the paper are in `scripts/`.

## Requirements

- R 4.3 or later
- Packages `sandwich` and `pracma` (`install.packages(c("sandwich", "pracma"))`).
  The package `parallel` ships with R.

## How to run

Run everything from the repository root:

```
Rscript run_all.R
```

`run_all.R` downloads the data, runs the six scripts in order and skips a script whose
final output already exists. Every script saves each step in `output/checkpoints/`, so a
stopped run resumes where it stopped. The Monte Carlo with 1,000 replications and 399
bootstrap draws takes several hours. To check that the code runs before the full
replication, use

```
Rscript run_all.R quick
```

which uses 20 replications and 19 bootstrap draws. Its results do not match the paper,
and the next full run replaces them.

Each script can also be run alone, for example `Rscript scripts/03_empirical.R`.

## What each script produces

| Script | Paper | Output in `output/` |
|---|---|---|
| `scripts/00_download_data.R` | Data | `data/2026-11-md.csv`, `data/2026-11-qd.csv` |
| `scripts/01_monte_carlo.R` | Tables 3, 4, 5, 7, and 8 and Table S1 | `mc_bivariate.csv`, `mc_bivariate_results.txt` |
| `scripts/02_monte_carlo_trivariate.R` | Table 9 | `mc_trivariate.csv`, `mc_trivariate_results.txt` |
| `scripts/03_empirical.R` | Table 10 (Agg, W2, WB2, BB2) and Tables S2 to S5 | `empirical_tests.csv`, `empirical_results.txt` |
| `scripts/04_mfvar.R` | Table 10 (MF-VAR) | `mfvar_tests.csv`, `mfvar_results.txt` |
| `scripts/05_tables.R` | Table 10 and Tables S2 to S5 in LaTeX | `table10.tex`, `table10.csv`, `tableS2.tex` to `tableS5.tex`, `tables_results.txt` |
| `scripts/06_population.R` | Table 6 (exact population values, no simulation; the MC columns are read from `mc_bivariate.csv`) | `population.csv`, `population_results.txt`, `table6.tex` |

Each `*_results.txt` file holds everything the script prints.

## Data

The application uses the November 2026 vintage of FRED-MD and FRED-QD
(McCracken and Ng), available at
<https://www.stlouisfed.org/research/economists/mccracken/fred-databases>.
`scripts/00_download_data.R` downloads the two files and checks their MD5 sums against
the files used in the paper. The series are OILPRICEx, CPIAUCSL, PAYEMS, W875RX1, INDPRO
and CMRMTSPLx (monthly) and GDPC1 (quarterly), transformed with the FRED-MD
transformation codes. The sample starts in 1995Q1 and ends in the last quarter for which
GDP and the three months of every indicator are available. With this vintage it ends in
2025Q3, because the October 2025 value of CPI was not published.

## Reproducibility

Every Monte Carlo replication sets its own seed, so the results do not depend on the
number of cores. The empirical bootstraps use the seed 123 before each test.

## Code

- `R/models.R`: Models 1 to 8 (bivariate) and 9 to 11 (trivariate) of Section 3.
- `R/aggregation.R`: flow and stock aggregation of monthly series into quarters.
- `R/tests.R`: NAgg, Agg, W, W2, WB2 and BB2 tests, lag selection and covariance estimators.
- `R/data.R`: reading and transforming FRED-MD and FRED-QD, and the sample end.
- `R/mfvar.R`: MF-VAR causality test of Ghysels, Hill and Motegi (2016),
  *Testing for Granger causality with mixed frequency data*, Journal of Econometrics
  192(1), 207-230.

## License

MIT, see `LICENSE`.

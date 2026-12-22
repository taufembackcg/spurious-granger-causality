##---------------------------------------------------------------------------
# Temporal aggregation, m = 3. Month t = 3*tau is the last month of quarter tau.
#   Y_tau (flow)  = y_t + 2y_{t-1} + 3y_{t-2} + 2y_{t-3} + y_{t-4}  (eq. 10 of the paper)
#   X_tau (flow)  = x_t + 2x_{t-1} + 3x_{t-2} + 2x_{t-3} + x_{t-4}  (same filter, as in the
#                   application; the difference of the quarterly sums of monthly levels)
#   Y_tau (stock) = y_t + y_{t-1} + y_{t-2}
#   X_tau (stock) = x_t
##---------------------------------------------------------------------------

TRI <- c(1, 2, 3, 2, 1)

# s: monthly I(0) series whose length is a multiple of 3. Returns quarterly series
# of length length(s)/3; the first value is NA when the filter needs pre-sample months.
agg_flow_y  <- function(s) {
  f <- stats::filter(s, TRI, sides = 1)
  as.numeric(f[seq(3, length(s), 3)])
}
agg_flow_x  <- function(s) agg_flow_y(s)
agg_stock_y <- function(s) {
  f <- stats::filter(s, c(1, 1, 1), sides = 1)
  as.numeric(f[seq(3, length(s), 3)])
}
agg_stock_x <- function(s) s[seq(3, length(s), 3)]

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// [[Rcpp::export]]
vec rw (
    int T
) {
  return cumsum(randn(T));
} // END rw


// [[Rcpp::export]]
mat bar (
  int S,                  // number of posterior draws
  vec data,               // data vector (T+p)x1
  int p = 1               // number of autoregressive lags
) {
    // Bayesian autoregression: only autoregressive parameters are estimated

    int T           = data.n_rows - p;                       // read T
    mat V_inv       = diagmat(cumsum(ones<vec>(p)));         // create prior covariance matrix

    mat y           = data.rows(p, T + p - 1);               // create data matrices
    mat x(T, p);
    for (int i = 0; i < p; i++) {
    x.col(i)      = data.rows(p - 1 - i, T + p - 2 - i);   // create lagged data matrices
    }
  
    // Exercise:
    //*********************************/
    // 1. Compute posterior covariance and mean for autoregressive parameters
    // 2. Sample random draws from the posterior distribution of the autoregressive parameters 
    // 3. Save the draws in an pxS matrix alpha_post and return it
    mat alpha_post(S, p);                                   // matrix to store posterior draws

  return alpha_post;
} // end bar


/*** R
bar_r = function(
  S,                      # number of posterior draws
  data,                   # data vector (T+p)x1
  p = 1                   # number of autoregressive lags
) {
  # Bayesian autoregression: only autoregressive parameters are estimated

  T           = length(data) - p                            # read T
  V_inv       = diag(1:p)                                   # create prior covariance matrix

  y           = data[(p + 1):(T + p)]                       # create data matrices
  x           = matrix(NA, T, p)
  for (i in 1:p) {
    x[, i]    = data[(p - i + 1):(T + p - i)]               # create lagged data matrices
  }

  # Exercise:
  #*********************************
  # 1. Compute posterior covariance and mean for autoregressive parameters
  # 2. Sample random draws from the posterior distribution of the autoregressive parameters
  # 3. Save the draws in an pxS matrix alpha_post and return it
  alpha_post  = matrix(NA, S, p)                            # matrix to store posterior draws

  return(alpha_post)
} # end bar_r

set.seed(123)
rw_data = rw(100)
bench::mark(
    bar(S = 10, rw_data, p = 4),
    bar_r(S = 10, rw_data, p = 4),
    iterations = 1000,
    relative = TRUE,
    check = FALSE
)

*/
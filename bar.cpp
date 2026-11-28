#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

#include <RcppTN.h>
// [[Rcpp::depends(RcppTN)]]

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

  int T           = data.n_rows - p;                                // read T
  mat V_inv       = diagmat(cumsum(ones<vec>(p)));              // create prior covariance matrix
  
  mat y           = data.rows(p, T + p - 1);                        // create data matrices
  mat x(T, p);
  for (int i = 0; i < p; i++) {
    x.col(i)      = data.rows(p - 1 - i, T + p - 2 - i);       // create lagged data matrices
  }
  
    // Exercise:
  //*********************************/
  // 1. Compute posterior covariance and mean for autoregressive parameters
  // 2. Sample random draws from the posterior distribution of the autoregressive parameters 
  // 3. Save the draws in an pxS matrix alpha_post and return it
  // mat alpha_post(S, p);                                   // matrix to store posterior draws

  // Delete the lines below in a version for students
  mat A           = V_inv + x.t() * x;                              // precision matrix of the posterior
  mat W           = inv(trimatu(chol(A)));                          // fast triangular inverse R^{-1}

  mat V_post      = W * W.t();                                 // posterior covariance matrix
  vec m_post      = V_post * x.t() * y;                        // posterior mean vector
  mat alpha_post  = mvnrnd( m_post, V_post, S );           // draw S samples from the posterior distribution

  return alpha_post;
} // end bar


// [[Rcpp::export]]
mat forecast (
  mat alpha_post,         // posterior draws of autoregressive parameters pxS
  vec data,               // data vector (T+p)x1
  int horizon = 1         // forecast horizon
) {
  // Forecasting with a Bayesian autoregression
  
  int S           = alpha_post.n_cols;                              // read dimensions
  int p           = alpha_post.n_rows;
  int T           = data.n_rows - p;

  mat forecasts(horizon, S);                              // matrix to store forecasts
  
  for (int s = 0; s < S; s++) {
    
    vec y_t       = reverse(data.subvec(T, T + p - 1));         // last p obs, most recent first

    for (int h = 0; h < horizon; h++) {
    
      double y_next   = randn( distr_param( dot(alpha_post.col(s), y_t), 1.0 ) );
      forecasts(h, s) = y_next;
      y_t             = join_cols( vec{y_next}, y_t.head(p - 1) );
    
    }
  }
  
  return forecasts;
} // end forecast


// [[Rcpp::export]]
mat forecast_truncated (
  mat alpha_post,         // posterior draws of autoregressive parameters pxS
  vec data,               // data vector (T+p)x1
  int horizon = 1,        // forecast horizon
  double lower_bound = NA_REAL,   // NA means no lower bound
  double upper_bound = NA_REAL    // NA means no upper bound
) {
  // Forecasting with a Bayesian autoregression

  if (std::isnan(lower_bound)) lower_bound = -datum::inf;
  if (std::isnan(upper_bound)) upper_bound =  datum::inf;

  int S           = alpha_post.n_cols;                              // read dimensions
  int p           = alpha_post.n_rows;
  int T           = data.n_rows - p;

  mat forecasts(horizon, S);                              // matrix to store forecasts
  
  for (int s = 0; s < S; s++) {
    
    vec y_t       = reverse(data.subvec(T, T + p - 1));         // last p obs, most recent first

    for (int h = 0; h < horizon; h++) {
    
      double y_next   = RcppTN::rtn1( dot(alpha_post.col(s), y_t), 1.0, lower_bound, upper_bound );
      forecasts(h, s) = y_next;
      y_t             = join_cols( vec{y_next}, y_t.head(p - 1) );
    
    }
  }
  
  return forecasts;
} // end forecast_truncated


// [[Rcpp::export]]
List bar_forecast_truncated (
  int S,                  // number of posterior draws
  vec data,               // data vector (T+p)x1
  int p = 1,              // number of autoregressive lags
  int horizon = 1,        // forecast horizon
  double lower_bound = NA_REAL,   // NA means no lower bound
  double upper_bound = NA_REAL
) {

  mat alphas(p, S);
  mat forecasts(horizon, S);
  vec data_estm = data;

  for (int s=0; s<S; s++) {
    if (s > 0) {
      data_estm       = join_cols(data, forecasts.col(s - 1));
    }
    
    // vec alpha     = bar(1, data_estm, p);
    // forecasts.col(s)  = forecast_truncated(alpha, data, horizon, lower_bound, upper_bound);
    alphas.col(s)     = bar(1, data_estm, p);
    forecasts.col(s)  = forecast_truncated(alphas.col(s), data, horizon, lower_bound, upper_bound);
  }

  return List::create(
    _["alpha"]    = alphas,
    _["forecast"] = forecasts
  );
} // END bar_forecast_truncated



/*** R
set.seed(123)
S       = 1000
p       = 4
T       = p + 200
horizon = 20
rw_data = rw(T)
post    = bar(S, rw_data, p)

fore      = forecast(post, rw_data, horizon)
foretrunc = forecast_truncated(post, rw_data, horizon, lower_bound = tail(rw_data,1))
fore_ef   = bar_forecast_truncated(S, rw_data, p, horizon, tail(rw_data,1), Inf)

fore_m      = apply(fore, 1, mean)
foretrunc_m = apply(foretrunc, 1, mean)
fore_ef_m   = apply(fore_ef$forecast, 1, mean)

plot.ts(c(
  rw_data,
  fore_m
  ),
  ylim = range(c(rw_data, fore_m, foretrunc_m))
)
lines(c(
  rep(NA, length(rw_data)),
  foretrunc_m
), col = "blue")
abline(v = length(rw_data), lty = 2)

library(ggplot2)
T_obs   = length(rw_data)
fore_df = data.frame(
  t     = rep(T_obs + 1:horizon, 3),
  value = c(fore_m, foretrunc_m, fore_ef_m),
  model = rep(c("forecast", "forecast_truncated", "bar_forecast_truncated"), each = horizon)
)
ggplot() +
  geom_line(data = data.frame(t = 1:T_obs, value = rw_data), aes(t, value)) +
  geom_line(data = fore_df, aes(t, value, colour = model)) +
  geom_vline(xintercept = T_obs, linetype = 2) +
  scale_colour_manual(values = c(
    forecast               = "black",
    forecast_truncated     = "blue",
    bar_forecast_truncated = "red"
  )) +
  labs(x = "time", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

apply(post, 1, mean)
*/
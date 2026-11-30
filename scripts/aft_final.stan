// Simple model: only geo and area. aft_final.stan
functions {
  real gengamma_lpdf(real y, real mu, real sigma, real Q) {
    real w  = (log(y) - mu) / sigma;
    real Q2 = Q * Q;
    real qq = 1 / Q2;
    real qw = Q * w;
    return log(abs(Q)) - log(sigma) - log(y)
           + qq * log(Q2) - lgamma(qq)
           + qq * qw - qq * exp(qw);
  }
}

data {
  int<lower=0> N;
  int<lower=0> K_geo;        // number of GEO categories

  vector[N] y;               // remaining life (simulated complete data)
  vector[N] Area;            // standardised site size
  array[N] int geo;          // GEO category index
}

parameters {
  real alpha;              // global intercept — overall mean log longevity
  real beta_area;
  vector[K_geo] beta_geo;  // deviations from global mean per geology
  real<lower=0> sigma;
  real Q;
}

model {
  alpha     ~ normal(5.35, 0.5);   // tight prior on overall mean
  beta_geo  ~ normal(0, 1.0);      // deviations from mean — centred on 0
  beta_area ~ normal(0.3, 0.3);
  sigma     ~ normal(1.29, 0.15);
  Q         ~ normal(0.53, 0.15);

  vector[N] mu;
  for (n in 1:N)
    mu[n] = alpha + beta_geo[geo[n]] + beta_area * Area[n];

  for (n in 1:N)
    target += gengamma_lpdf(y[n] | mu[n], sigma, Q);
}

generated quantities {
  real AF_area         = exp(beta_area);
  // Absolute baseline per GEO = exp(alpha + beta_geo)
  vector[K_geo] AF_geo = exp(alpha + beta_geo);

  vector[N] y_rep;
  for (n in 1:N) {
    real mu_n  = alpha + beta_geo[geo[n]] + beta_area * Area[n];
    real Q2    = Q * Q;
    real qq    = 1 / Q2;
    real g     = gamma_rng(qq, 1);
    real log_g_clamped = fmax(fmin(log(g), 10.0), -10.0);
    real w     = (log(Q2) + log_g_clamped) / Q;
    real log_y = mu_n + sigma * w;
    y_rep[n]   = exp(fmin(fmax(log_y, 0.0), 9.5));
  }
}

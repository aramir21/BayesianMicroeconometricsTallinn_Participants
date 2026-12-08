data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] X;
  array[N] int<lower=0, upper=1> y;
  real<lower=0> prior_sd;
}
parameters {
  vector[K] beta;
}
model {
  beta ~ normal(0, prior_sd);
  // Equivalent to y ~ bernoulli_logit(X * beta).
  // With the first column of X set to ones, beta[1] is the estimated
  // intercept and the separate intercept is set to 0.
  y ~ bernoulli_logit_glm(X, 0, beta);
}

// The full locust model: a mean direction for each locust.
//
//   direction_i ~ von_mises(mu, kappa_mu_i)       concentration between locusts
//   y_ij        ~ von_mises(direction_i, kappa_i) headings of locust i
//
// Both concentrations depend on density and order (X), each through a softplus
// or a log link. The links and the priors are data. brms has no formula for
// predictors on the concentration of a group-level effect, so this model is
// written in Stan. It is the R version of direction_agreement_model(integrate=True)
// in notebooks/locust_marching/models.py.
//
// The directions integrate out exactly, which leaves one likelihood term per
// locust that needs only its number of headings n and the sums C and S of
// their cosines and sines. The generated quantities draw the directions back.
functions {
  real log_i0(real x) {
    return log_modified_bessel_first_kind(0, x);
  }
  // concentration at a linear predictor: softplus (0) or exp (1)
  vector inverse_link(vector eta, int log_link) {
    return log_link ? exp(eta) : log1p_exp(eta);
  }
}
data {
  int<lower=1> I;      // locusts
  int<lower=0> K;      // predictors, 0 for the intercept-only model
  matrix[I, K] X;      // centred on their means over the headings
  vector<lower=1>[I] n;
  vector[I] C;
  vector[I] S;
  int<lower=0, upper=1> kappa_log;  // 1 for a log link on kappa, 0 for softplus
  int<lower=0, upper=1> kmu_log;    // the same for kappa_mu
  // normal priors as mean and SD, on the scale of the linear predictor
  array[2] real kappa_intercept_prior;
  array[2] real kappa_slope_prior;
  array[2] real kmu_intercept_prior;
  array[2] real kmu_slope_prior;
  real<lower=0> sigma_prior;        // SD of the half-normal prior on sigma
}
parameters {
  real<lower=-pi(), upper=pi()> mu;
  real kappa_intercept;
  vector[K] kappa_slope;
  real<lower=0> sigma;
  vector[I] z;
  real kmu_intercept;
  vector[K] kmu_slope;
}
transformed parameters {
  // how concentrated each locust's headings are around its own mean direction
  vector[I] kappa = inverse_link(kappa_intercept + X * kappa_slope + sigma * z, kappa_log);
  // how closely the locusts' mean directions agree
  vector[I] kappa_mu = inverse_link(kmu_intercept + X * kmu_slope, kmu_log);
  // The mean direction of locust i, given its headings, is von Mises with
  // mean atan2(b[i], a[i]) and concentration hypot(a[i], b[i]).
  vector[I] a = kappa .* C + kappa_mu * cos(mu);
  vector[I] b = kappa .* S + kappa_mu * sin(mu);
}
model {
  target += von_mises_lpdf(mu | 0, 3);
  target += normal_lpdf(kappa_intercept | kappa_intercept_prior[1], kappa_intercept_prior[2]);
  target += normal_lpdf(kappa_slope | kappa_slope_prior[1], kappa_slope_prior[2]);
  target += normal_lpdf(sigma | 0, sigma_prior) + log(2);  // half-normal
  target += std_normal_lpdf(z);
  target += normal_lpdf(kmu_intercept | kmu_intercept_prior[1], kmu_intercept_prior[2]);
  target += normal_lpdf(kmu_slope | kmu_slope_prior[1], kmu_slope_prior[2]);
  for (i in 1:I) {
    target += log_i0(sqrt(square(a[i]) + square(b[i]) + 1e-12)) - log_i0(kappa_mu[i])
              - n[i] * (log_i0(kappa[i]) + log(2 * pi()));
  }
}
generated quantities {
  vector[I] direction;
  for (i in 1:I) {
    direction[i] = von_mises_rng(atan2(b[i], a[i]), hypot(a[i], b[i]));
  }
}

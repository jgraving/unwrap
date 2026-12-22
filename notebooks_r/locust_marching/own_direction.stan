// The full locust model: a mean direction for each locust.
//
//   direction_i ~ von_mises(mu, kappa_mu_i)       agreement between locusts
//   y_ij        ~ von_mises(direction_i, kappa_i) headings of locust i
//
// Both concentrations depend on density and order (X) through a softplus
// link. brms has no formula for predictors on the concentration of a
// group-level effect, so this model is written in Stan. It is the R version of
// own_direction_model(integrate=True) in notebooks/locust_marching/models.py.
//
// The directions integrate out exactly, which leaves one likelihood term per
// locust that needs only its number of headings n and the sums C and S of
// their cosines and sines. The generated quantities draw the directions back.
functions {
  real log_i0(real x) {
    return log_modified_bessel_first_kind(0, x);
  }
}
data {
  int<lower=1> I;      // locusts
  int<lower=0> K;      // predictors, 0 for the intercept-only model
  matrix[I, K] X;      // centred on their means over the headings
  vector<lower=1>[I] n;
  vector[I] C;
  vector[I] S;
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
  vector[I] kappa = log1p_exp(kappa_intercept + X * kappa_slope + sigma * z);
  // how closely the locusts' mean directions agree
  vector[I] kappa_mu = log1p_exp(kmu_intercept + X * kmu_slope);
  // The mean direction of locust i, given its headings, is von Mises with
  // mean atan2(b[i], a[i]) and concentration hypot(a[i], b[i]).
  vector[I] a = kappa .* C + kappa_mu * cos(mu);
  vector[I] b = kappa .* S + kappa_mu * sin(mu);
}
model {
  target += von_mises_lpdf(mu | 0, 3);
  target += normal_lpdf(kappa_intercept | log(expm1(2)), 0.5);
  target += normal_lpdf(kappa_slope | 0, 2);
  target += normal_lpdf(sigma | 0, 2) + log(2);  // half-normal
  target += std_normal_lpdf(z);
  target += normal_lpdf(kmu_intercept | log(expm1(2)), 1);
  target += normal_lpdf(kmu_slope | 0, 2);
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

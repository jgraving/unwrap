// Zebra headings before and after the approach, without the neighbors.
//
//   direction_ip ~ von_mises(mu_fp, kappa_mu_fp)    agreement between zebras
//   heading_ipt  ~ von_mises(direction_ip, kappa_ip) headings of zebra i
//   log(kappa_ip) = alpha_fp + u_i + v_i * post
//
// for zebra i of flight f in period p. brms has no formula for a separate
// concentration of the group-level directions in every flight and period, so
// the model is written in Stan. It is the R version of integrated_model() in
// notebooks/zebra_group_escape/before_after.py, with the same priors.
//
// The directions integrate out exactly, which leaves one likelihood term per
// zebra and period that needs only its number of steps n and the sums C and S
// of the cosines and sines of their headings. The generated quantities draw
// the directions back.
functions {
  // log I0(x): direct below 500, else the asymptotic series (see
  // zebra_log_i0 in posthoc.R), because Stan's version overflows.
  real log_i0(real x) {
    if (x < 500) return log(modified_bessel_first_kind(0, x));
    return x - 0.5 * log(2 * pi() * x)
      + log1p(1 / (8 * x) + 9 / (128 * square(x)) + 225 / (3072 * x^3));
  }
}
data {
  int<lower=1> N;                       // zebra and period pairs
  int<lower=1> J;                       // flight and period pairs (cells)
  int<lower=1> I;                       // zebras
  array[N] int<lower=1, upper=J> cell;
  array[N] int<lower=1, upper=I> zebra;
  vector<lower=0, upper=1>[N] post;     // 1 after the approach
  vector<lower=1>[N] n;
  vector[N] C;
  vector[N] S;
}
parameters {
  // Each mean direction is the direction of a vector in the plane, so it has
  // no seam. Only the direction enters the model. The length is kept near 1,
  // because with unit_vector it varies freely and the sampler diverged.
  array[J] vector[2] m_raw;
  vector<lower=0>[J] kappa_mu;
  vector[J] log_kappa;
  real<lower=0> sd_zebra;
  real<lower=0> sd_zebra_approach;
  vector[I] z_u;
  vector[I] z_v;
}
transformed parameters {
  vector[J] m_length;
  array[J] vector[2] m;                 // (cos mu, sin mu)
  for (j in 1:J) {
    m_length[j] = sqrt(dot_self(m_raw[j]));
    m[j] = m_raw[j] / m_length[j];
  }
  vector[I] u = sd_zebra * z_u;
  vector[I] v = sd_zebra_approach * z_v;
  // how closely each zebra's headings keep to its own mean direction
  vector[N] kappa = exp(log_kappa[cell] + u[zebra] + v[zebra] .* post);
  // The mean direction of zebra i, given its headings, is von Mises with
  // mean atan2(b, a) and concentration hypot(a, b).
  vector[N] a;
  vector[N] b;
  for (i in 1:N) {
    a[i] = kappa[i] * C[i] + kappa_mu[cell[i]] * m[cell[i]][1];
    b[i] = kappa[i] * S[i] + kappa_mu[cell[i]] * m[cell[i]][2];
  }
}
model {
  target += normal_lpdf(m_length | 1, 0.1);  // same for every direction: mu stays uniform
  target += lognormal_lpdf(kappa_mu | log(2), 2);
  target += normal_lpdf(log_kappa | log(2), 1);
  target += normal_lpdf(sd_zebra | 0, 2) + log(2);           // half-normal
  target += normal_lpdf(sd_zebra_approach | 0, 1) + log(2);  // half-normal
  target += std_normal_lpdf(z_u);
  target += std_normal_lpdf(z_v);
  for (i in 1:N) {
    target += log_i0(sqrt(square(a[i]) + square(b[i]) + 1e-12)) - log_i0(kappa_mu[cell[i]])
              - n[i] * (log_i0(kappa[i]) + log(2 * pi()));
  }
}
generated quantities {
  vector[J] mu;
  vector[N] direction;
  for (j in 1:J) mu[j] = atan2(m[j][2], m[j][1]);
  for (i in 1:N) direction[i] = von_mises_rng(atan2(b[i], a[i]), hypot(a[i], b[i]));
}

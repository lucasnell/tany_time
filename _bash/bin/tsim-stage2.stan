// Trajectory model, stage 2 (one SNP; `_R/timeseries-design.md`):
// logit p_j = a + s C_j + b tg_j at the pools' generations; observed read
// frequencies f ~ MVN(p, Sigma), with
//   Sigma_ij = sqrt(v_i v_j) [delta_ij (1/d_i + 1/n_i - 1/(n_i d_i) + e_i)
//                             + theta min(Dbase_i, Dbase_j)],
// v_j = p_j (1 - p_j). e_j and theta are fixed at stage-1 medians.
// Pools without data are dropped before this (J = pools with data).
// Non-centered (a = a_mean + a_sd a_raw, etc.): CmdStan's default inits,
// uniform(-2, 2), would otherwise put b and s far outside their priors
// (b = 2 per generation pushes p to 0 or 1 and makes Sigma singular),
// leaving some chains stuck.
data {
  int<lower=2> J;
  vector<lower=0, upper=1>[J] f;   // reference-read frequency
  vector<lower=1>[J] d;            // depth
  vector<lower=1>[J] n_hap;        // haplotypes in the pool
  vector<lower=0>[J] e;            // excess noise
  vector[J] C;                     // cumulative covariate at g_j
  vector[J] tg;                    // g_j - gbar
  vector<lower=0>[J] Dbase;        // drift basis (A or B)
  real<lower=0> theta;             // drift parameter
  real a_mean;
  real<lower=0> a_sd;
  real<lower=0> b_sd;
  real<lower=0> s_sd;
}
transformed data {
  vector[J] samp = 1 ./ d + 1 ./ n_hap - 1 ./ (n_hap .* d) + e;
  matrix[J, J] Dmin;
  for (i in 1:J) {
    for (j in 1:J) Dmin[i, j] = theta * fmin(Dbase[i], Dbase[j]);
  }
}
parameters {
  real a_raw;
  real b_raw;
  real s_raw;
}
transformed parameters {
  real a = a_mean + a_sd * a_raw;
  real b = b_sd * b_raw;
  real s = s_sd * s_raw;
}
model {
  vector[J] p = inv_logit(a + s * C + b * tg);
  vector[J] sv = sqrt(p .* (1 - p));
  matrix[J, J] Sigma = quad_form_diag(add_diag(Dmin, samp), sv);
  a_raw ~ std_normal();
  b_raw ~ std_normal();
  s_raw ~ std_normal();
  f ~ multi_normal(p, Sigma);
}

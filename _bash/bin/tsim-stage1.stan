// Trajectory model, stage 1 (`_R/timeseries-design.md`, section 2): per-pool
// excess noise e_j and the drift parameter theta, with per-SNP a_k and b_k
// and s = 0, on K SNPs. Same likelihood as `tsim-stage2.stan`. Ragged
// data: SNP k's observed pools are jj[start[k]:(start[k] + len[k] - 1)].
data {
  int<lower=1> K;
  int<lower=2> J;
  int<lower=1> N;
  array[K] int<lower=2> len;
  array[K] int<lower=1> start;
  array[N] int<lower=1, upper=J> jj;
  vector<lower=0, upper=1>[N] f;
  vector<lower=1>[N] d;
  vector<lower=1>[J] n_hap;
  vector[J] tg;
  vector<lower=0>[J] Dbase;
  vector[K] a_mean;
  real<lower=0> a_sd;
  real<lower=0> b_sd;
  real log_theta_mean;
  real<lower=0> log_theta_sd;
  real log_e_mean;
  real<lower=0> log_e_sd;
}
parameters {
  vector[J] log_e;
  real log_theta;
  vector[K] a_raw;   // a = a_mean + a_sd a_raw (non-centered)
  vector[K] b_raw;   // b = b_sd b_raw
}
transformed parameters {
  vector<lower=0>[J] e = exp(log_e);
  real<lower=0> theta = exp(log_theta);
}
model {
  log_e ~ normal(log_e_mean, log_e_sd);
  log_theta ~ normal(log_theta_mean, log_theta_sd);
  a_raw ~ std_normal();
  b_raw ~ std_normal();
  for (k in 1:K) {
    int L = len[k];
    array[L] int idx = jj[start[k]:(start[k] + L - 1)];
    vector[L] dk = d[start[k]:(start[k] + L - 1)];
    vector[L] samp = 1 ./ dk + 1 ./ n_hap[idx] - 1 ./ (n_hap[idx] .* dk)
                     + e[idx];
    vector[L] p = inv_logit(a_mean[k] + a_sd * a_raw[k]
                            + b_sd * b_raw[k] * tg[idx]);
    vector[L] sv = sqrt(p .* (1 - p));
    matrix[L, L] Sigma;
    for (i in 1:L) {
      for (j in i:L) {
        Sigma[i, j] = theta * fmin(Dbase[idx[i]], Dbase[idx[j]]);
        Sigma[j, i] = Sigma[i, j];
      }
    }
    Sigma = quad_form_diag(add_diag(Sigma, samp), sv);
    f[start[k]:(start[k] + L - 1)] ~ multi_normal(p, Sigma);
  }
}

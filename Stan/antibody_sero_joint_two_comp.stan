// Stage 1 and Stage 2 fitted jointly (SI for EV-D68 w/ serostate-specific scale parameter sigma_phi)
functions {
  matrix sero_trajectory(vector lambda) {
    int A = num_elements(lambda);
    matrix[A + 1, 2] traj;
    real S = 1;
    traj[1] = [1.0, 0.0];
    for (a in 1:A) {
      S = S * exp(-lambda[a]);
      traj[a + 1] = [S, 1 - S];
    }
    return traj;
  }
}
data {
  int<lower=1> n;
  int<lower=1> age_max;
  array[n] int<lower=0, upper=age_max> ages;
  int<lower=1> M;
  int<lower=1> n_rep;
  vector<lower=1>[M] d;
  array[n, M] int<lower=0> z;
  int<lower=0, upper=1> sigma_by_state;
}
transformed data {
  vector[M] log_d = log(d);
  int n_sigma = sigma_by_state ? 2 : 1;
}
parameters {
  real<lower=0> k1;
  vector[n] log_phi;
  ordered[2] mu;
  vector<lower=0>[n_sigma] sigma_phi;
  real<lower=0> lambda_1;
  real<lower=0> kappa;
}
transformed parameters {
  vector[2] mu_x = mu;
  vector[2] sigma_x;
  vector[age_max] lambda_long;

  if (sigma_by_state) sigma_x = sigma_phi;
  else                sigma_x = rep_vector(sigma_phi[1], 2);

  for (a in 1:age_max) lambda_long[a] = lambda_1 * exp(-kappa * (a - 1));
}
model {
  matrix[age_max + 1, 2] log_traj;
  {
    matrix[age_max + 1, 2] tr = sero_trajectory(lambda_long);
    for (a in 1:(age_max + 1))
      for (j in 1:2)
        log_traj[a, j] = log(fmax(tr[a, j], 1e-300));
  }

  for (i in 1:n) {
    vector[M] pr = Phi(k1 * (log_phi[i] - log_d));
    pr = fmin(fmax(pr, 1e-12), 1 - 1e-12);
    z[i] ~ binomial(n_rep, pr);

    vector[2] lp;
    for (j in 1:2)
      lp[j] = log_traj[ages[i] + 1, j]
              + normal_lpdf(log_phi[i] | mu_x[j], sigma_x[j]);
    target += log_sum_exp(lp);
  }

  k1        ~ cauchy(0, 1);
  mu        ~ normal(0, 5);
  sigma_phi ~ normal(0, 1);
  lambda_1  ~ normal(0, 1);
  kappa     ~ normal(0, 1);
}
generated quantities {
  vector[n] log_lik;
  for (i in 1:n) {
    log_lik[i] = 0;
    for (m in 1:M)
      log_lik[i] += binomial_lpmf(z[i, m] | n_rep,
                                  Phi(k1 * (log_phi[i] - log_d[m])));
  }
}

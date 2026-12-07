// Stage 1 and Stage 2 fitted jointly (SII for CVA6/EV71)

functions {
  matrix sero_trajectory(vector lambda, real psi) {
    int A = num_elements(lambda);
    matrix[A + 1, 3] traj;
    real S = 1;
    real I = 0;
    traj[1] = [1.0, 0.0, 0.0];
    for (a in 1:A) {
      real lam = lambda[a];
      real old_S = S;
      real old_I = I;
      
      S = old_S*exp(-lam);
      I = exp(-psi)*old_I + (lam/(psi-lam))*old_S*(exp(-lam) - exp(-psi));
      
      traj[a+1] = [S, I, 1-(S+I)];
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
}

transformed data { vector[M] log_d = log(d); }

parameters {
  real<lower=0> k1;
  vector[n] log_phi;
  ordered[3] mu;
  real<lower=0> sigma_phi;
  real<lower=1e-5> psi;
  real<lower=0> lambda_1;
  real<lower=0> kappa;
}

transformed parameters {
  vector[3] mu_x = [mu[1], mu[3], mu[2]]';
  vector[age_max] lambda_long;
  
  for (a in 1:age_max) {
    lambda_long[a] = lambda_1 * exp(-kappa * (a - 1));
  }
}

model {
  matrix[age_max+1, 3] log_traj = log(sero_trajectory(lambda_long, psi));
  
  // {
  //   matrix[age_max + 1, 3] tr = sero_trajectory(lambda_long, psi);
  //   for (a in 1:(age_max + 1))
  //     for (j in 1:3)
  //       log_traj[a, j] = log(fmax(tr[a, j], 1e-300));
  // }
  
  // Stage 1 (assay likelihood)
  for (i in 1:n) {
    
    // vector[M] pr = Phi(k1 * (log_phi[i] - log_d));
    // pr = fmin(fmax(pr, 1e-12), 1 - 1e-12);
    // 
    // z[i] ~ binomial(n_rep, pr);
    
    z[i] ~ binomial(n_rep, Phi(k1 * (log_phi[i] - log_d)));
    
    vector[3] lp;
    
    // Stage 2 (serocatalytic mixture)
    for (j in 1:3) {
      lp[j] = log_traj[ages[i] + 1, j]
              + normal_lpdf(log_phi[i] | mu_x[j], sigma_phi);
    }
    
    target += log_sum_exp(lp);
    
  }

  k1        ~ cauchy(0, 1);
  mu        ~ normal(0, 5);
  sigma_phi ~ normal(0, 1);
  psi       ~ normal(0, 0.5);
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

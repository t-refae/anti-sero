#### simulation and parameter recovery experiment ####

SIM_D     <- 2^(3:10)   # dilution sequence {8, 16, ..., 1024}
SIM_N_REP <- 2

# wells are independent binomial draws given phi and k1
sim_titration <- function(phi, k1, d = SIM_D, n_rep = SIM_N_REP) {
  p <- outer(log(phi), log(d), function(a, b) pnorm(k1 * (a - b)))
  z <- matrix(rbinom(length(p), n_rep, p), nrow = length(phi), ncol = length(d))
  list(z = z,
       prop_non_monotone = mean(apply(z, 1, function(zi) any(diff(zi) > 0))),
       prop_all_survive  = mean(rowSums(z) == n_rep * length(d)),
       prop_none_survive = mean(rowSums(z) == 0))
}

sim_traj <- function(lambda, psi) {
  A <- length(lambda)
  tr <- matrix(0, A + 1, 3)
  tr[1, ] <- c(1, 0, 0)
  S <- 1; I <- 0
  for (a in seq_len(A)) {
    lam <- lambda[a]
    old_S <- S; old_I <- I
    S <- old_S * exp(-lam)
    if (abs(psi - lam) > 1e-12) {
      I <- exp(-psi) * old_I + (lam / (psi - lam)) * old_S * (exp(-lam) - exp(-psi))
    } else {
      I <- exp(-psi) * (old_I + psi * old_S)
    }
    tr[a + 1, ] <- c(S, I, 1 - (S + I))
  }
  tr
}

sim_mech_data <- function(z, d = SIM_D, n_rep = SIM_N_REP) {
  list(n_individuals = nrow(z), n_dilutions = length(d),
       n_replicates = n_rep, d = d, z = z, grainsize = 1L)
}


sim_generate <- function(real_ages, true_params, s1_N = 600, s2_N = 1000, seed = 1) {
  set.seed(seed)

  ## stage 1: known phi
  true_phi <- exp(runif(s1_N, log(8), log(1024)))
  sim1 <- sim_titration(true_phi, k1 = true_params$k1)

  ## stage 2: full pipeline
  real_ages <- as.integer(round(real_ages))
  s2_ages   <- sample(real_ages, s2_N, replace = TRUE)
  age_max   <- max(real_ages)
  lam <- true_params$lambda_1 * exp(-true_params$kappa * (seq_len(age_max) - 1))
  tr  <- sim_traj(lam, true_params$psi)
  st  <- vapply(s2_ages, function(a) sample.int(3, 1, prob = tr[a + 1, ]), integer(1))
  s2_phi <- exp(rnorm(s2_N, true_params$mu[st], true_params$sigma))
  sim2 <- sim_titration(s2_phi, k1 = true_params$k1)

  series <- data.frame(
    simulation = c("stage 1", "stage 2"), k1 = true_params$k1,
    prop_non_monotone   = c(sim1$prop_non_monotone, sim2$prop_non_monotone),
    prop_right_censored = c(sim1$prop_all_survive,  sim2$prop_all_survive),
    prop_left_censored  = c(sim1$prop_none_survive, sim2$prop_none_survive))

  list(true_params = true_params,
       s1 = list(true_phi = true_phi, data = sim_mech_data(sim1$z)),
       s2 = list(ages = s2_ages, age_max = age_max, lam = lam, traj = tr,
                 data = sim_mech_data(sim2$z)),
       series = series)
}

sim_fit_stage1 <- function(model, data, seed = 1, iter_warmup = 500, iter_sampling = 500,
                           chains = 4, parallel_chains = 4, threads_per_chain = 3) {
  drw <- supp_fit_draws(model, data, variables = c("log_phi", "k1"), seed = seed,
                        iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                        chains = chains, parallel_chains = parallel_chains,
                        threads_per_chain = threads_per_chain, refresh = 100)
  df  <- as.data.frame(drw)
  lp_cols <- paste0("log_phi[", seq_len(data$n_individuals), "]")
  stopifnot(all(lp_cols %in% names(df)))
  LP <- as.matrix(df[, lp_cols]); dimnames(LP) <- NULL
  list(LP = LP, k1 = supp_par_summary(drw, "^k1$"),
       diagnostics = attr(drw, "diagnostics"))
}

# second-stage data from simulated Stage 1 draws, thinned and weighted as in the pipeline
sim_make_sero_data <- function(s1_fit, sim, n_keep = 250, phi_prior_scale = 500) {
  keep    <- round(seq(1, nrow(s1_fit$LP), length.out = n_keep))
  lp_keep <- s1_fit$LP[keep, , drop = FALSE]            # draws x individuals
  list(n = length(sim$s2$ages), age_max = sim$s2$age_max, ages = sim$s2$ages,
       n_phi_draws = nrow(lp_keep), log_phi_draws = lp_keep,
       # first-stage prior divided out
       log_w = log1p((exp(lp_keep) / phi_prior_scale)^2),
       sigma_by_state = 0L, grainsize = 1L)
}

sim_fit_stage2 <- function(model, data, seed = 2, iter_warmup = 200, iter_sampling = 800,
                           chains = 4, parallel_chains = 4, threads_per_chain = 3) {
  supp_fit_draws(model, data,
                 variables = c("mu_x", "sigma_phi", "psi", "lambda_1", "kappa",
                               "lambda_long"),
                 seed = seed, iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                 chains = chains, parallel_chains = parallel_chains,
                 threads_per_chain = threads_per_chain, refresh = 100)
}

## stage 1 table and figure
sim_stage1_recovery <- function(s1_fit, sim) {
  true_phi <- sim$s1$true_phi
  q <- t(apply(s1_fit$LP, 2, quantile, c(0.025, 0.5, 0.975)))
  rec1 <- tibble::tibble(true = log(true_phi), lo = q[, 1], med = q[, 2], hi = q[, 3]) |>
    dplyr::mutate(err = med - true,
                  covered = true >= lo & true <= hi,
                  stratum = cut(exp(true), c(0, 8, 32, 128, 512, 1024, Inf), right = FALSE))

  s1 <- rec1 |> dplyr::group_by(stratum) |>
    dplyr::summarise(n = dplyr::n(), bias = mean(err), rmse = sqrt(mean(err^2)),
                     coverage = mean(covered), mean_width = mean(hi - lo), .groups = "drop")

  p_phi <- ggplot(rec1, aes(exp(true), exp(med))) +
    geom_abline(linetype = "solid", colour = "firebrick", linewidth = 1.3) +
    geom_linerange(aes(ymin = exp(lo), ymax = exp(hi)), alpha = 0.12) +
    geom_point(size = 0.5, alpha = 0.4) +
    scale_x_log10() + scale_y_log10() +
    labs(x = expression(true~phi), y = expression(estimated~phi)) +
    theme_minimal(base_size = 14)

  list(table = s1, k1 = s1_fit$k1, plot = p_phi)
}

## full-pipeline tables and figures
sim_stage2_recovery <- function(f2_draws, sim) {
  tp      <- sim$true_params
  age_max <- sim$s2$age_max
  lam     <- sim$s2$lam
  tr      <- sim$s2$traj

  TRUTH <- tibble::tibble(
    variable = c("mu_x[1]", "mu_x[2]", "mu_x[3]", "sigma_phi[1]",
                 "psi", "lambda_1", "kappa"),
    truth = c(tp$mu, tp$sigma, tp$psi, tp$lambda_1, tp$kappa),
    panel = c(rep("Antibody distribution", 4), rep("Transmission and waning", 3)))

  rec2 <- supp_par_summary(f2_draws) |>
    dplyr::inner_join(dplyr::select(TRUTH, variable, truth), by = "variable") |>
    dplyr::mutate(covered = truth >= q2.5 & truth <= q97.5,
                  rel_bias = (median - truth) / abs(truth))
  stopifnot(nrow(rec2) == nrow(TRUTH))

  LAB <- c(`mu_x[1]` = "mu[S]", `mu_x[2]` = "mu[I['++']]", `mu_x[3]` = "mu[I['+']]",
           `sigma_phi[1]` = "sigma[phi]", psi = "psi",
           lambda_1 = "lambda[1]", kappa = "kappa")

  post <- f2_draws |> tibble::as_tibble() |>
    dplyr::select(dplyr::all_of(TRUTH$variable)) |>
    tidyr::pivot_longer(dplyr::everything(), names_to = "variable", values_to = "value") |>
    dplyr::left_join(TRUTH, by = "variable") |>
    dplyr::mutate(lab = factor(LAB[variable], LAB))

  pit <- post |>
    dplyr::group_by(lab, panel, truth) |>
    dplyr::summarise(pit = mean(value < truth[1]),
                     median = median(value), sd = sd(value),
                     lo = quantile(value, .025), hi = quantile(value, .975),
                     .groups = "drop") |>
    dplyr::mutate(covered = truth >= lo & truth <= hi,
                  z_from_median = (truth - median) / sd)

  p_dens <- ggplot(post, aes(value)) +
    geom_density(fill = "#4477AA", colour = NA, alpha = 0.45) +
    geom_vline(data = dplyr::distinct(post, lab, truth),
               aes(xintercept = truth), colour = "firebrick",
               linetype = "dashed", linewidth = 0.7) +
    facet_wrap(~lab, scales = "free", ncol = 4,
               labeller = labeller(lab = label_parsed)) +
    labs(x = NULL, y = "Posterior density",
         title = "Stage 2: recovery of known parameters",
         subtitle = "Dashed red: simulation truth") +
    theme_minimal(base_size = 14)

  p_std <- post |>
    dplyr::group_by(lab, panel) |>
    dplyr::mutate(z = (value - truth) / sd(value)) |>
    dplyr::ungroup() |>
    ggplot(aes(z, lab, fill = panel)) +
    ggridges::geom_density_ridges(alpha = 0.55, colour = NA, scale = 0.95) +
    geom_vline(xintercept = 0, colour = "firebrick", linetype = "dashed") +
    scale_y_discrete(labels = scales::label_parse()) +
    scale_fill_manual(values = c(`Antibody distribution` = "#AA4499",
                                 `Transmission and waning` = "#117733"),
                      name = NULL) +
    labs(x = "Posterior, centred on the truth and scaled by its own SD",
         y = NULL, title = "Standardised recovery") +
    theme_minimal(base_size = 14) + theme(legend.position = "bottom")

  ## FOI recovery
  lam_draws <- as.matrix(as.data.frame(f2_draws)[, paste0("lambda_long[", seq_len(age_max), "]")])

  foi_rec <- tibble::tibble(
    Age = seq_len(age_max),
    truth = lam,
    median = matrixStats::colMedians(lam_draws),
    lo = matrixStats::colQuantiles(lam_draws, probs = 0.025),
    hi = matrixStats::colQuantiles(lam_draws, probs = 0.975)) |>
    dplyr::mutate(covered = truth >= lo & truth <= hi,
                  rel_err = (median - truth) / truth)

  p_foi <- ggplot(foi_rec, aes(Age)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, fill = "steelblue") +
    geom_line(aes(y = median), colour = "steelblue", linewidth = 1) +
    geom_line(aes(y = truth), colour = "firebrick", linetype = "dashed", linewidth = 1) +
    scale_x_log10() +
    labs(x = "Age (Years)", y = "Force of infection", title = "Force of infection") +
    theme_minimal(base_size = 14)

  ## serostate trajectory recovery
  psi_d <- as.numeric(f2_draws$psi)
  S_d <- cbind(1, t(apply(lam_draws, 1, function(x) exp(-cumsum(x)))))
  I_d <- matrix(0, nrow(S_d), ncol(S_d))
  for (a in 2:ncol(S_d)) {
    l <- lam_draws[, a - 1]
    I_d[, a] <- exp(-psi_d) * I_d[, a - 1] +
      (l / (psi_d - l)) * S_d[, a - 1] * (exp(-l) - exp(-psi_d))
  }
  R_d <- 1 - (S_d + I_d)

  state_rec <- dplyr::bind_rows(lapply(seq_len(3), function(j) {
    M <- list(S_d, I_d, R_d)[[j]]
    tibble::tibble(Age = 0:age_max, State = c("S", "I++", "I+")[j], truth = tr[, j],
                   median = matrixStats::colMedians(M),
                   lo = matrixStats::colQuantiles(M, probs = 0.025),
                   hi = matrixStats::colQuantiles(M, probs = 0.975))
  })) |>
    dplyr::mutate(State = factor(State, c("S", "I++", "I+")),
                  covered = truth >= lo & truth <= hi)

  p_state <- ggplot(state_rec, aes(Age)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = State), alpha = 0.22, colour = NA) +
    geom_line(aes(y = median, colour = State), linewidth = 1) +
    geom_line(aes(y = truth, group = State), colour = "firebrick",
              linetype = "dashed", linewidth = 1) +
    labs(x = "Age (Years)", y = "Proportion", title = "Serodynamics") +
    theme_minimal(base_size = 14)

  list(tables = list(pipeline_recovery = rec2, posterior_truth_position = pit,
                     foi_recovery = foi_rec, serostate_recovery = state_rec),
       diagnostics = supp_diag_row(f2_draws),
       plots = list(densities = p_dens, standardised = p_std,
                    recovery = p_state / p_foi))
}

sim_save <- function(sim, rec1, rec2, dir = "outputs/simulation") {
  ensure_dir(dir)
  f <- c(
    save_plot_pdf(rec1$plot, file.path(dir, "stage1_recovery.pdf"), 7, 6),
    save_plot_pdf(rec2$plots$densities,
                  file.path(dir, "simulation_param_densities.pdf"), 11, 5),
    save_plot_pdf(rec2$plots$standardised,
                  file.path(dir, "simulation_param_densities_standardised.pdf"), 8, 5),
    save_plot_pdf(rec2$plots$recovery, file.path(dir, "simulation_recovery.pdf"), 11, 9)
  )
  c(f, supp_write_csvs(c(list(stage1_recovery = rec1$table, stage1_k1 = rec1$k1,
                              simulated_series_summary = sim$series,
                              stage2_diagnostics = rec2$diagnostics),
                         rec2$tables), dir))
}

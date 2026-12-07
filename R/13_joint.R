#### two-stage vs. joint inference ####

JOINT_VARS <- c("mu_x", "sigma_phi", "psi", "lambda_1", "kappa", "k1")

joint_data <- function(prep, n_states, sigma_by_state) {
  sd1  <- prep$stan_data
  ages <- as.integer(round(prep$serum_meta$age))
  jd <- list(n = sd1$n_individuals, age_max = max(ages), ages = ages,
             M = sd1$n_dilutions, n_rep = sd1$n_replicates,
             d = sd1$d, z = sd1$z)
  if (n_states == 2) jd$sigma_by_state <- as.integer(sigma_by_state)
  jd
}

joint_fit <- function(model, data,
                      seed = 1, iter_warmup = 1000, iter_sampling = 1000,
                      chains = 4, parallel_chains = 4, threads_per_chain = 3,
                      adapt_delta = 0.95, max_treedepth = 12, refresh = 100) {
  supp_fit_draws(model, data, variables = JOINT_VARS, seed = seed,
                 iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                 chains = chains, parallel_chains = parallel_chains,
                 threads_per_chain = threads_per_chain,
                 adapt_delta = adapt_delta, max_treedepth = max_treedepth,
                 refresh = refresh)
}

joint_compare <- function(joint_draws, two_stage_draws, 
                          # unweighted_draws,
                          ab_draws, virus) {

  canon <- function(s) {
    dplyr::mutate(s, variable = ifelse(variable == "sigma_phi", "sigma_phi[1]", variable))
  }
  k1_s1 <- supp_par_summary(ab_draws, "^k1$")

  joint  <- canon(supp_par_summary(joint_draws))
  two    <- dplyr::bind_rows(canon(supp_par_summary(two_stage_draws)), k1_s1)
  # unw    <- dplyr::bind_rows(canon(supp_par_summary(unweighted_draws)), k1_s1)

  long <- dplyr::bind_rows(
    # dplyr::mutate(unw,   fit = "two-stage, no prior correction"),
    dplyr::mutate(two,   fit = "two-stage"),
    dplyr::mutate(joint, fit = "joint")
  ) |>
    dplyr::filter(variable %in% joint$variable) |>
    dplyr::mutate(virus = virus)

  shift <- function(ref, name) {
    dplyr::inner_join(
      dplyr::select(ref,   variable, median_ref = median, sd_ref = sd),
      dplyr::select(joint, variable, median_joint = median, sd_joint = sd),
      by = "variable") |>
      dplyr::mutate(shift_in_sd = (median_joint - median_ref) / sd_ref,
                    width_ratio = sd_joint / sd_ref,
                    reference = name, virus = virus)
  }

  dg <- supp_diag_row(joint_draws, virus = virus) |>
    dplyr::mutate(ok = max_rhat < 1.01 & min_ess_bulk > 400 & min_ebfmi >= 0.3)

  chain_means <- joint_draws |>
    tibble::as_tibble() |>
    dplyr::select(.chain, dplyr::any_of(c("lambda_1", "kappa", "psi"))) |>
    dplyr::group_by(.chain) |>
    dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop") |>
    dplyr::mutate(virus = virus)

  list(long = long,
       shifts = dplyr::bind_rows(shift(two, "two-stage")
                                 # , shift(unw, "two-stage, no prior correction")
                                 ),
       diagnostics = dg, chain_means = chain_means)
}

joint_collect <- function(res) {
  bind <- function(nm) dplyr::bind_rows(lapply(res, `[[`, nm))
  list(joint_vs_two_stage_all         = bind("long"),
       joint_vs_two_stage_shifts      = bind("shifts"),
       joint_diagnostics              = bind("diagnostics"),
       joint_chain_means              = bind("chain_means"))
}

joint_plot <- function(long) {
  # fits <- c("two-stage, no prior correction", "two-stage", "joint")
  fits <- c("two-stage", "joint")
  
  long |>
    dplyr::mutate(fit   = factor(fit, rev(fits)),
                  virus = factor(virus, c("EV71", "CVA6", "EV68"))) |>
    ggplot(aes(median, fit, colour = fit)) +
    geom_pointrange(aes(xmin = q2.5, xmax = q97.5)) +
    facet_grid(virus ~ variable, scales = "free_x") +
    scale_colour_manual(values = c(
      # `two-stage, no prior correction` = "grey60",
                                   `two-stage` = "#4477AA", joint = "#CC6677"),
                        guide = "none") +
    labs(x = "posterior median and 95% credible interval", y = NULL) +
    theme_minimal(base_size = 12)
}

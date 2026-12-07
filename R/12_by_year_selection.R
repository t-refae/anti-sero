#### EV-D68 model selection by year ####

BYS_KEEP <- list(
  si   = c("mu_x", "sigma_phi", "lambda_1", "kappa", "log_likelihood", "lp__"),
  sii  = c("mu_x", "sigma_phi", "psi", "lambda_1", "kappa", "log_likelihood", "lp__"),
  sis  = c("mu_x", "sigma_phi", "omega", "lambda_1", "kappa", "log_lik", "lp__"),
  siis = c("mu_x", "sigma_phi", "psi", "omega", "lambda_1", "kappa", "log_lik", "lp__")
)

bys_fit <- function(model, base_sero_data, serum_meta, year, family,
                    sigma_by_state, free_omega, omega_prior_sd,
                    seed, iter_warmup, iter_sampling, sr_iter_warmup, sr_adapt_delta,
                    chains, parallel_chains, threads_per_chain) {

  d <- subset_sero_data_by_year(base_sero_data, serum_meta, year)

  if (family %in% c("si", "sii")) {
    d$sigma_by_state <- as.integer(sigma_by_state)
    d <- d[c("n", "age_max", "ages", "n_phi_draws", "log_phi_draws", "log_w",
             "sigma_by_state", "grainsize")]
    d <- d[!vapply(d, is.null, logical(1))]
  } else {
    d <- add_sero_switches(d, estimate_omega = 1L, omega_fixed = 0,
                           omega_prior_sd = omega_prior_sd,
                           sigma_by_state = as.integer(sigma_by_state))
  }

  drw <- supp_fit_draws(
    model, d, variables = BYS_KEEP[[family]], seed = seed,
    iter_warmup   = if (free_omega) sr_iter_warmup else iter_warmup,
    iter_sampling = iter_sampling,
    adapt_delta   = if (free_omega) sr_adapt_delta else 0.8,
    chains = chains, parallel_chains = parallel_chains,
    threads_per_chain = threads_per_chain)
  attr(drw, "n") <- d$n
  drw
}

bys_summarise <- function(fits) {
  key   <- names(fits)
  year  <- as.integer(sub("_.*$", "", key))
  model <- sub("^[0-9]+_", "", key)

  conv <- purrr::map_dfr(seq_along(fits), function(i) {
    supp_diag_row(fits[[i]], year = year[i], model = model[i],
                  n = attr(fits[[i]], "n"))
  }) |>
    dplyr::mutate(converged = max_rhat < 1.01 & min_ess_bulk > 400 & min_ebfmi > 0.3)

  # LOO within each year, converged fits only
  loo_by_year <- purrr::map_dfr(sort(unique(year)), function(y) {
    ok <- conv$model[conv$year == y & conv$converged]
    if (length(ok) < 2) {
      message("year ", y, ": fewer than two converged fits, skipping")
      return(NULL)
    }
    yr_fits <- stats::setNames(fits[paste0(y, "_", ok)], ok)
    compare_sero_models_loo(yr_fits, virus = paste0("EV68_", y)) |>
      dplyr::mutate(year = y)
  })

  pars <- purrr::map_dfr(seq_along(fits), function(i) {
    supp_par_summary(fits[[i]]) |>
      dplyr::select(variable, median, q2.5, q97.5) |>
      dplyr::mutate(year = year[i], model = model[i])
  })

  list(convergence_by_year = conv, loo_by_year = loo_by_year,
       parameters_by_year = pars)
}

bys_plot <- function(loo_by_year) {
  loo_by_year |>
    dplyr::mutate(model = stats::reorder(model, elpd_diff)) |>
    ggplot(aes(elpd_diff, model)) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    geom_pointrange(aes(xmin = elpd_diff - 2 * se_diff,
                        xmax = elpd_diff + 2 * se_diff)) +
    facet_wrap(~year, nrow = 1) +
    labs(x = "ELPD difference from best model (+/- 2 SE)", y = NULL) +
    theme_minimal(base_size = 10)
}

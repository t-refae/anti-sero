#### helpers shared by supplementary analyses (supplement_pipeline.R) ####

supp_model <- function(stan_file, dir = "Stan/bin") {
  ensure_dir(dir)
  cmdstanr::cmdstan_model(stan_file, dir = dir,
                          cpp_options = list(stan_threads = TRUE))
}


supp_fit_draws <- function(model, data, variables, seed,
                           iter_warmup, iter_sampling,
                           chains = 4, parallel_chains = 4, threads_per_chain = 1,
                           adapt_delta = 0.8, max_treedepth = 10, refresh = 200) {
  t0  <- Sys.time()
  fit <- model$sample(
    data = data, seed = seed,
    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    chains = chains, parallel_chains = parallel_chains,
    threads_per_chain = threads_per_chain,
    adapt_delta = adapt_delta, max_treedepth = max_treedepth,
    refresh = refresh
  )
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  vars <- intersect(variables, fit$metadata()$stan_variables)
  drw  <- posterior::as_draws_df(fit$draws(vars))
  attr(drw, "diagnostics") <- fit$diagnostic_summary(quiet = TRUE)
  attr(drw, "minutes")     <- minutes
  drw
}

# median, sd, central 95% interval, R-hat, and bulk ESS for scalar parameters
supp_par_summary <- function(draws,
                             pattern = "^(mu_x|sigma_phi|psi|omega|lambda_1|kappa|k1)(\\[|$)") {
  d    <- posterior::as_draws_df(draws)
  keep <- grep(pattern, names(d), value = TRUE)
  stopifnot(length(keep) > 0)
  posterior::summarise_draws(
    posterior::subset_draws(d, variable = keep),
    median   = stats::median,
    sd       = stats::sd,
    q2.5     = ~stats::quantile(.x, 0.025, names = FALSE),
    q97.5    = ~stats::quantile(.x, 0.975, names = FALSE),
    rhat     = posterior::rhat,
    ess_bulk = posterior::ess_bulk
  )
}

# sampler diagnostics
supp_diag_row <- function(draws, ...,
                          pattern = "^(mu_x|sigma_phi|psi|omega|lambda_1|kappa|k1)(\\[|$)") {
  dg <- attr(draws, "diagnostics")
  s  <- supp_par_summary(draws, pattern)
  tibble::tibble(
    ...,
    max_rhat          = max(s$rhat, na.rm = TRUE),
    min_ess_bulk      = min(s$ess_bulk, na.rm = TRUE),
    n_divergent       = sum(dg$num_divergent),
    max_treedepth_hit = sum(dg$num_max_treedepth),
    min_ebfmi         = min(dg$ebfmi),
    minutes           = attr(draws, "minutes")
  )
}

supp_write_csvs <- function(tables, dir) {
  ensure_dir(dir)
  vapply(names(tables), function(nm) {
    f <- file.path(dir, paste0(nm, ".csv"))
    utils::write.csv(tables[[nm]], f, row.names = FALSE)
    f
  }, character(1), USE.NAMES = FALSE)
}

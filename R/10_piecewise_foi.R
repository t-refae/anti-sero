#### piecewise-constant force of infection vs exponential ####

# brackets: [1,2) [2,5) [5,10) [10,20) [20,40]
PW_CUTS  <- c(1, 2, 5, 10, 20)
PW_EDGES <- c(PW_CUTS, 40)
PW_KEEP  <- c("lambda_long", "lambda_b", "mu_x", "sigma_phi", "psi", "log_lik")

# model: SIIS (three-state) or SIS (two-state), with omega = 0
pw_fit <- function(model, sero_stan_data, sigma_by_state,
                   seed = 2, iter_warmup = 800, iter_sampling = 800,
                   chains = 4, parallel_chains = 4, threads_per_chain = 3,
                   adapt_delta = 0.95, refresh = 200) {
  d <- add_sero_switches(sero_stan_data,
                         estimate_omega = 0L, omega_fixed = 0,
                         sigma_by_state = sigma_by_state,
                         foi_piecewise = 1L, bracket_cuts = PW_CUTS)
  supp_fit_draws(model, d, variables = PW_KEEP, seed = seed,
                 iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                 chains = chains, parallel_chains = parallel_chains,
                 threads_per_chain = threads_per_chain,
                 adapt_delta = adapt_delta, refresh = refresh)
}

pw_foi_of <- function(d, label, virus) {
  M <- as.matrix(d[, grep("^lambda_long\\[", names(d))])
  tibble::tibble(Age = seq_len(ncol(M)), median = matrixStats::colMedians(M),
                 lo = matrixStats::colQuantiles(M, probs = .025),
                 hi = matrixStats::colQuantiles(M, probs = .975),
                 form = label, virus = virus)
}

pw_S_of <- function(d, label, virus) {
  M <- as.matrix(d[, grep("^lambda_long\\[", names(d))])
  S <- cbind(1, t(apply(M, 1, function(x) exp(-cumsum(x)))))
  tibble::tibble(Age = 0:(ncol(M)), median = matrixStats::colMedians(S),
                 lo = matrixStats::colQuantiles(S, probs = .025),
                 hi = matrixStats::colQuantiles(S, probs = .975),
                 form = label, virus = virus)
}

pw_brk_of <- function(d, edges, virus, probs = c(0.025, 0.975)) {
  cols <- grep("^lambda_b\\[[0-9]+\\]$", names(as.data.frame(d)), value = TRUE)
  idx  <- as.integer(sub("^lambda_b\\[([0-9]+)\\]$", "\\1", cols))
  M    <- as.matrix(as.data.frame(d)[, cols[order(idx)], drop = FALSE])

  stopifnot(ncol(M) == length(edges) - 1L)

  tibble::tibble(
    variable = colnames(M),
    median   = matrixStats::colMedians(M),
    lo       = matrixStats::colQuantiles(M, probs = probs[1]),
    hi       = matrixStats::colQuantiles(M, probs = probs[2]),
    xmin     = edges[-length(edges)],
    xmax     = edges[-1],
    virus    = virus
  )
}

pw_get_log_lik <- function(d) {
  d_df <- as.data.frame(d)
  nm <- grep("^(log_lik|log_likelihood)\\[[0-9]+\\]$", names(d_df), value = TRUE)
  if (length(nm) == 0) {
    stop("No pointwise log-likelihood variables found. ",
         "Expected log_lik[i] or log_likelihood[i].")
  }
  idx <- as.integer(sub("^(?:log_lik|log_likelihood)\\[([0-9]+)\\]$", "\\1", nm,
                        perl = TRUE))
  as.matrix(d_df[, nm[order(idx)], drop = FALSE])
}

# LOO for chosen subset of individuals
pw_run_loo <- function(d, keep = NULL) {
  ll <- pw_get_log_lik(d)
  if (!is.null(keep)) ll <- ll[, keep, drop = FALSE]
  r_eff <- loo::relative_eff(exp(ll), chain_id = d$.chain)
  loo::loo(ll, r_eff = r_eff)
}

# pairwise comparison as piecewise - exponential
pw_summarise_loo_pair <- function(loo_exp, loo_pw, virus, subset) {
  d_elpd <- loo_pw$pointwise[, "elpd_loo"] - loo_exp$pointwise[, "elpd_loo"]
  se     <- sqrt(length(d_elpd) * stats::var(d_elpd))

  tibble::tibble(
    virus = virus, subset = subset,
    elpd_exponential = loo_exp$estimates["elpd_loo", "Estimate"],
    se_exponential   = loo_exp$estimates["elpd_loo", "SE"],
    elpd_piecewise   = loo_pw$estimates["elpd_loo", "Estimate"],
    se_piecewise     = loo_pw$estimates["elpd_loo", "SE"],
    elpd_diff_piecewise_minus_exponential = sum(d_elpd),
    se_diff = se,
    preferred = dplyr::case_when(
      sum(d_elpd) >  2 * se ~ "piecewise",
      sum(d_elpd) < -2 * se ~ "exponential",
      TRUE ~ "no clear difference")
  )
}

pw_compare <- function(specs) {

  conv <- purrr::imap_dfr(specs, function(s, v)
    supp_diag_row(s$pw, virus = v,
                  pattern = "^(lambda_b|mu_x|sigma_phi|psi)(\\[|$)"))

  parts <- purrr::imap(specs, function(s, v) {
    dc <- posterior::as_draws_df(s$exp)
    dp <- s$pw
    list(foi = dplyr::bind_rows(pw_foi_of(dc, "exponential", s$label),
                                pw_foi_of(dp, "piecewise",   s$label)),
         S   = dplyr::bind_rows(pw_S_of(dc, "exponential", s$label),
                                pw_S_of(dp, "piecewise",   s$label)),
         brk = pw_brk_of(dp, PW_EDGES, s$label))
  })

  lev <- c("EV-A71", "CVA6", "EV-D68")
  foi_all <- dplyr::bind_rows(lapply(parts, `[[`, "foi")) |> dplyr::mutate(virus = factor(virus, lev))
  S_all   <- dplyr::bind_rows(lapply(parts, `[[`, "S"))   |> dplyr::mutate(virus = factor(virus, lev))
  brk_all <- dplyr::bind_rows(lapply(parts, `[[`, "brk")) |> dplyr::mutate(virus = factor(virus, lev))

  ## agreement metrics
  gap <- S_all |> dplyr::select(virus, Age, form, median) |>
    tidyr::pivot_wider(names_from = form, values_from = median) |>
    dplyr::group_by(virus) |>
    dplyr::summarise(max_abs_diff_S = max(abs(piecewise - exponential)),
                     at_age = Age[which.max(abs(piecewise - exponential))],
                     mean_abs_diff_S = mean(abs(piecewise - exponential)), .groups = "drop")

  ov <- foi_all |> dplyr::select(virus, Age, form, lo, hi) |>
    tidyr::pivot_wider(names_from = form, values_from = c(lo, hi)) |>
    dplyr::mutate(ok = pmin(hi_exponential, hi_piecewise) >
                    pmax(lo_exponential, lo_piecewise)) |>
    dplyr::group_by(virus) |>
    dplyr::summarise(pct_ages_overlapping = round(100 * mean(ok), 1),
                     pct_ages_1_20 = round(100 * mean(ok[Age <= 20]), 1), .groups = "drop")

  ## loo-cv: exponential vs. piecewise, all ages and under 40
  loo_results <- purrr::imap_dfr(specs, function(s, v) {
    d_exp <- posterior::as_draws_df(s$exp)
    d_pw  <- s$pw
    stopifnot(ncol(pw_get_log_lik(d_exp)) == length(s$ages),
              ncol(pw_get_log_lik(d_pw))  == length(s$ages))
    keep_u40 <- s$ages < 40
    dplyr::bind_rows(
      pw_summarise_loo_pair(pw_run_loo(d_exp), pw_run_loo(d_pw),
                            virus = s$label, subset = "all ages"),
      pw_summarise_loo_pair(pw_run_loo(d_exp, keep_u40), pw_run_loo(d_pw, keep_u40),
                            virus = s$label, subset = "age < 40"))
  })

  ## figure
  cols <- c(exponential = "#4477AA", piecewise = "#CC6677")
  p_foi <- ggplot() +
    geom_ribbon(data = dplyr::filter(foi_all, form == "exponential" & Age <= 40),
                aes(Age, ymin = lo, ymax = hi), alpha = .22, fill = cols[["exponential"]]) +
    geom_line(data = dplyr::filter(foi_all, form == "exponential" & Age <= 40),
              aes(Age, median, colour = "exponential"), linewidth = .9) +
    geom_rect(data = brk_all,
              aes(xmin = xmin, xmax = xmax, ymin = lo, ymax = hi),
              alpha = .22, fill = cols[["piecewise"]]) +
    geom_segment(data = brk_all,
                 aes(x = xmin, xend = xmax, y = median, yend = median,
                     colour = "piecewise"), linewidth = .9) +
    facet_wrap(~virus, nrow = 1) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 20, 40, 90)) +
    scale_colour_manual(values = cols, name = NULL) +
    labs(x = "Age (years)", y = "Force of infection") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom")

  list(plot = p_foi,
       tables = list(S_curve_gap = gap, foi_interval_overlap = ov,
                     bracket_estimates = brk_all, piecewise_convergence = conv,
                     loo_exponential_vs_piecewise = loo_results))
}

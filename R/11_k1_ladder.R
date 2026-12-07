#### second-stage sensitivity to shared k1 ####

# k1 and row-matched log_phi matrix [draw x individual] from Stage 1 fit
k1l_stage1 <- function(ab_draws) {
  d1 <- posterior::as_draws_df(ab_draws)

  lp_cols <- grep("^log_phi\\[", names(d1), value = TRUE)
  if (!length(lp_cols)) {
    lp_cols <- grep("^phi\\[", names(d1), value = TRUE)
    idx <- as.integer(sub("^phi\\[(\\d+)\\]$", "\\1", lp_cols))
    LP  <- log(as.matrix(as.data.frame(d1)[, lp_cols[order(idx)], drop = FALSE]))
  } else {
    idx <- as.integer(sub("^log_phi\\[(\\d+)\\]$", "\\1", lp_cols))
    LP  <- as.matrix(as.data.frame(d1)[, lp_cols[order(idx)], drop = FALSE])
  }
  dimnames(LP) <- NULL
  k1 <- as.numeric(d1$k1)
  stopifnot(nrow(LP) == length(k1))
  list(k1 = k1, LP = LP)
}

k1l_select <- function(k1, target, n_keep) {
  sort(order(abs(k1 - target))[seq_len(n_keep)])
}

# refit second stage on the n_keep draws nearest the q-th quantile of k1
k1l_fit_rung <- function(model, s1, sero_stan_data, q, n_keep, virus, label,
                         phi_prior_scale = 500,
                         seed = 2, iter_warmup = 200, iter_sampling = 800,
                         chains = 4, parallel_chains = 4, threads_per_chain = 4) {
  stopifnot(ncol(s1$LP) == sero_stan_data$n)

  target <- stats::quantile(s1$k1, q, names = FALSE)
  sel    <- k1l_select(s1$k1, target, n_keep)
  lp_sel <- s1$LP[sel, , drop = FALSE]        # draws x individuals

  d <- utils::modifyList(sero_stan_data, list(
    log_phi_draws = lp_sel,
    log_w         = log1p((exp(lp_sel) / phi_prior_scale)^2),
    n_phi_draws   = as.integer(n_keep)))

  drw <- supp_fit_draws(model, d,
                        variables = c("mu_x", "sigma_phi", "psi", "lambda_1", "kappa"),
                        seed = seed, iter_warmup = iter_warmup,
                        iter_sampling = iter_sampling, chains = chains,
                        parallel_chains = parallel_chains,
                        threads_per_chain = threads_per_chain, refresh = 0)

  supp_par_summary(drw) |>
    dplyr::mutate(virus = virus, label = label,
                  quantile = paste0(q * 100, "%"),
                  k1_target = target, k1_mean = mean(s1$k1[sel]),
                  k1_min = min(s1$k1[sel]), k1_max = max(s1$k1[sel]))
}

k1l_collect <- function(...) {
  lad <- dplyr::bind_rows(...)
  ref <- lad |> dplyr::filter(quantile == "50%") |>
    dplyr::select(virus, variable, m0 = median, s0 = sd)
  lad <- lad |> dplyr::left_join(ref, by = c("virus", "variable")) |>
    dplyr::mutate(shift_in_sd = (median - m0) / s0)

  pooled <- lad |> dplyr::group_by(virus, variable) |>
    dplyr::summarise(Ub = mean(sd^2), B = stats::var(median), m = dplyr::n(),
                     inflation = sqrt((Ub + (1 + 1 / m) * B) / Ub), .groups = "drop")

  overall <- lad |> dplyr::group_by(virus) |>
    dplyr::summarise(max_abs_shift = max(abs(shift_in_sd)),
                     max_rhat = max(rhat), .groups = "drop")

  list(k1_ladder = lad, k1_inflation = pooled, k1_ladder_max_shift = overall)
}

k1l_plot <- function(lad) {
  lad |>
    dplyr::filter(grepl("^(lambda_1|kappa|psi|sigma_phi)", variable)) |>
    dplyr::mutate(label = factor(label, c("EV-A71", "CVA6", "EV-D68"))) |>
    ggplot(aes(k1_mean, median)) +
    geom_pointrange(aes(ymin = q2.5, ymax = q97.5)) +
    geom_line() +
    facet_wrap(~ label + variable, scales = "free", ncol = 4) +
    labs(x = expression("mean"~k[1]~"in subset draws"),
         y = "posterior median and 95% credible interval") +
    theme_minimal()
}

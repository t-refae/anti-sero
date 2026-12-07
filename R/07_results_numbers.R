#### numbers quoted in manuscript ####

RN_STATES <- c("S", "I++", "I+")
RN_VIRUS_LEVELS <- c("EV-A71", "CVA6", "EV-D68")

# prob_by_group is stored row-major: [i,1], [i,2], ..., [i,k], [i+1,1], ...
rn_get_prob <- function(summary_df, n, k) {
  P <- summary_df |>
    dplyr::filter(grepl("^prob_by_group\\[", variable)) |>
    dplyr::mutate(i = as.integer(sub("^prob_by_group\\[(\\d+),.*", "\\1", variable)),
                  j = as.integer(sub(".*,(\\d+)\\]$",              "\\1", variable))) |>
    dplyr::arrange(i, j)
  stopifnot(nrow(P) == n * k)
  m <- matrix(P$mean, nrow = n, ncol = k, byrow = TRUE)
  stopifnot(max(abs(rowSums(m) - 1)) < 1e-6)   # rows should sum to 1
  m
}

# one row per individual (modal serostate and membership probability)
rn_individuals <- function(summary_df, plot_data, label, k, conf = 0.95) {
  n <- length(plot_data$ages)
  P <- rn_get_prob(summary_df, n, k)

  tibble::tibble(
    virus   = factor(label, RN_VIRUS_LEVELS),
    age     = plot_data$ages,
    phi     = plot_data$phi_median,
    modal   = RN_STATES[apply(P, 1, which.max)],
    p_modal = apply(P, 1, max),
    p_S     = P[, 1],
    p_Ipp   = P[, 2],
    p_Ip    = if (k == 3) P[, 3] else NA_real_
  ) |>
    dplyr::mutate(confident = p_modal >= conf)
}

rn_serostate_tables <- function(ind) {

  young <- ind |>
    dplyr::filter(age < 10) |>
    dplyr::group_by(virus) |>
    dplyr::summarise(n = dplyr::n(),
                     pct_Ipp = 100 * mean(modal == "I++"),
                     pct_Ipp_conf = 100 * mean(modal == "I++" & confident),
                     median_phi = stats::median(phi), .groups = "drop")

  older <- ind |>
    dplyr::filter(age >= 40) |>
    dplyr::group_by(virus) |>
    dplyr::summarise(n = dplyr::n(),
                     pct_Ip  = 100 * mean(modal == "I+",  na.rm = TRUE),
                     pct_Ipp = 100 * mean(modal == "I++"),
                     pct_S   = 100 * mean(modal == "S"),
                     median_phi = stats::median(phi), .groups = "drop")

  # assignment confidence by modal serostate
  uncertainty <- ind |>
    dplyr::group_by(virus, modal) |>
    dplyr::summarise(n = dplyr::n(),
                     mean_p_modal = mean(p_modal),
                     pct_confident = 100 * mean(confident), .groups = "drop") |>
    dplyr::arrange(virus, factor(modal, RN_STATES))

  low_ab <- ind |>
    dplyr::filter(age >= 40) |>
    dplyr::group_by(virus) |>
    dplyr::summarise(n = dplyr::n(),
                     pct_modal_S = 100 * mean(modal == "S"),
                     pct_conf_S  = 100 * mean(modal == "S" & confident),
                     pct_phi_lt_100 = 100 * mean(phi < 100),
                     pct_phi_lt_50  = 100 * mean(phi < 50), .groups = "drop")

  # age profile of modal assignment
  by_band <- ind |>
    dplyr::mutate(band = cut(age, c(0, 5, 10, 20, 40, 65, 95), right = FALSE)) |>
    dplyr::group_by(virus, band) |>
    dplyr::summarise(n = dplyr::n(),
                     pct_S   = 100 * mean(modal == "S"),
                     pct_Ipp = 100 * mean(modal == "I++"),
                     pct_Ip  = 100 * mean(modal == "I+", na.rm = TRUE),
                     pct_confident = 100 * mean(confident), .groups = "drop")

  list(serostate_young = young, serostate_older = older,
       serostate_uncertainty = uncertainty, serostate_low_ab = low_ab,
       serostate_by_band = by_band)
}

## population-level numbers

rn_state_traj <- function(d, age_max, n_samples, seed = 1) {
  set.seed(seed)
  idx <- sample.int(nrow(d), size = min(n_samples, nrow(d)))
  lam_cols <- paste0("lambda_long[", seq_len(age_max), "]")
  sims <- lapply(idx, function(r) {
    simulate_serodynamics(as.numeric(d[r, lam_cols]),
                          if ("psi" %in% names(d)) d$psi[r] else 0, age_max)
  })
  # each element: [age 0 .. age_max - 1] x draw
  list(S   = sapply(sims, function(M) M[, "S"]),
       Ipp = sapply(sims, function(M) M[, "I"]),
       Ip  = sapply(sims, function(M) M[, "R"]))
}

rn_traj_summary <- function(M) {
  tibble::tibble(Age  = seq_len(nrow(M)) - 1L,
                 mean = rowMeans(M),
                 lo   = apply(M, 1, stats::quantile, 0.025),
                 hi   = apply(M, 1, stats::quantile, 0.975))
}

rn_population <- function(draws_df, summary_df, plot_data, label, k) {
  d   <- draws_df
  tr  <- rn_state_traj(d, plot_data$age_max, n_samples = 300)
  ipp <- rn_traj_summary(tr$Ipp)
  sus <- rn_traj_summary(tr$S)

  # peak of I++ proportion (three-state models only)
  peak <- if (k == 3) {
    ipp |> dplyr::slice_max(mean, n = 1, with_ties = FALSE) |>
      dplyr::transmute(virus = label, peak_age = Age, peak_pct = 100 * mean,
                       lo = 100 * lo, hi = 100 * hi)
  }

  # first age at which infected proportion (1 - S) reaches 50% and 90%
  cross <- purrr::map_dfr(c(0.5, 0.9), function(th) {
    by_draw <- apply(1 - tr$S, 2, function(x) {
      a <- which(x >= th)
      if (length(a)) a[1] - 1L else NA_integer_
    })
    a_mean <- which(1 - sus$mean >= th)
    tibble::tibble(
      virus = label, threshold = th,
      age_of_mean_curve = if (length(a_mean)) a_mean[1] - 1L else NA_integer_,
      age_median = stats::median(by_draw, na.rm = TRUE),
      age_lo = stats::quantile(by_draw, 0.025, na.rm = TRUE, names = FALSE),
      age_hi = stats::quantile(by_draw, 0.975, na.rm = TRUE, names = FALSE),
      pct_draws_never = 100 * mean(is.na(by_draw)))
  })

  # S proportion at selected ages
  s_at <- sus |> dplyr::filter(Age %in% c(5, 10, 20, 40, 60)) |>
    dplyr::transmute(virus = label, Age, S_pct = 100 * mean,
                     lo = 100 * lo, hi = 100 * hi)

  # mean residence time in I++
  resid <- if ("psi" %in% names(d)) {
    tibble::tibble(virus = label,
                   years_median = stats::median(1 / d$psi),
                   years_lo = stats::quantile(1 / d$psi, 0.025, names = FALSE),
                   years_hi = stats::quantile(1 / d$psi, 0.975, names = FALSE))
  }

  # serostate-weighted mean phi by age
  trw   <- rn_state_traj(d, plot_data$age_max, n_samples = 1000)
  probs <- cbind(S = rowMeans(trw$S), Ipp = rowMeans(trw$Ipp), Ip = rowMeans(trw$Ip))
  mu_x  <- summary_df |> dplyr::filter(grepl("^mu_x\\[", variable)) |>
    dplyr::arrange(variable) |> dplyr::pull(mean)
  sigma <- summary_df |> dplyr::filter(grepl("^sigma_phi\\[", variable)) |>
    dplyr::arrange(variable) |> dplyr::pull(mean)
  wphi  <- mixture_phi_summaries(probs, mu_x, sigma) |> dplyr::mutate(virus = label)
  wpeak <- wphi |> dplyr::slice_max(mean, n = 1, with_ties = FALSE) |>
    dplyr::transmute(virus, peak_age = Age, weighted_mean_phi = mean)
  wat   <- wphi |> dplyr::filter(Age %in% c(10, 20, 30, 40, 60, 80)) |>
    dplyr::transmute(virus, Age, weighted_mean_phi = mean)

  list(population_peak = peak, population_cross = cross, population_s_at = s_at,
       population_resid = resid, population_wpeak = wpeak, population_wat = wat)
}

# list of per-serotype results
rn_bind_population <- function(pops) {
  nms <- names(pops[[1]])
  stats::setNames(lapply(nms, function(nm) dplyr::bind_rows(lapply(pops, `[[`, nm))), nms)
}

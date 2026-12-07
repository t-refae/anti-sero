#### within-serostate, age-stratified PPC ####

PPC_BANDS <- c(0, 5, 10, 20, 40, 65, 95)

# posterior serostate membership
ppc_state_weights <- function(lphi, w, mu, sg) {
  k  <- ncol(w)
  lp <- vapply(seq_len(k), function(j)
    log(pmax(w[, j], 1e-300)) + dnorm(lphi, mu[j], sg[j], log = TRUE),
    numeric(length(lphi)))
  lp <- lp - matrixStats::rowMaxs(lp)
  p  <- exp(lp)
  p / rowSums(p)
}

ppc_discrepancy <- function(lphi, q, age, band, trim = 0) {
  k <- ncol(q)

  wmean <- function(x, w) {
    if (trim <= 0) return(sum(w * x) / sum(w))
    o <- order(x); cw <- cumsum(w[o]) / sum(w)
    keep <- o[cw > trim & cw < 1 - trim]
    sum(w[keep] * x[keep]) / sum(w[keep])
  }

  prof <- purrr::map_dfr(seq_len(k), function(j) {
    tibble::tibble(band = band, w = q[, j], lphi = lphi) |>
      dplyr::group_by(band) |>
      dplyr::summarise(est   = wmean(lphi, w),
                       eff_n = sum(w)^2 / sum(w^2), .groups = "drop") |>
      dplyr::mutate(state = j)
  })

  slope <- vapply(seq_len(k), function(j)
    unname(coef(lm(lphi ~ age, weights = q[, j]))[2]), numeric(1))

  dplyr::bind_rows(prof,
                   tibble::tibble(band = NA, est = slope, eff_n = NA, state = seq_len(k)))
}

ppc_run_one <- function(draws, plot_data, virus, k, n_rep, trim = 0) {
  d  <- posterior::as_draws_df(draws)
  pd <- plot_data
  ages <- pd$ages; n <- length(ages); am <- pd$age_max
  band <- cut(ages, PPC_BANDS, right = FALSE)
  lphi_obs <- log(pd$phi_median)

  # age-specific mixture weights P(X = j | a)
  Scols <- paste0("state_probs[", seq_len(am + 1), ",1]")
  if (all(Scols %in% names(d))) {
    P <- lapply(seq_len(k), function(j)
      as.matrix(d[, paste0("state_probs[", seq_len(am + 1), ",", j, "]")]))
  } else {
    L  <- as.matrix(d[, paste0("lambda_long[", seq_len(am), "]")])
    ps <- if ("psi" %in% names(d)) as.numeric(d$psi) else rep(0, nrow(d))
    S  <- cbind(1, t(apply(L, 1, function(x) exp(-cumsum(x)))))
    I  <- matrix(0, nrow(S), ncol(S))
    for (a in 2:ncol(S)) {
      lam  <- L[, a - 1]
      den  <- ps - lam
      tiny <- abs(den) < 1e-8                       # psi -> lambda limit
      I[, a] <- exp(-ps) * I[, a - 1] +
        ifelse(tiny, lam * S[, a - 1] * exp(-lam),
               (lam / den) * S[, a - 1] * (exp(-lam) - exp(-ps)))
    }
    P <- list(S, I, 1 - S - I)[seq_len(k)]
  }

  mu <- as.matrix(d[, paste0("mu_x[", seq_len(k), "]")])
  nm <- grep("^sigma_phi(\\[[0-9]+\\])?$", names(d), value = TRUE)
  sg <- as.matrix(d[, nm, drop = FALSE])
  if (ncol(sg) == 1) sg <- sg[, rep(1, k), drop = FALSE]

  idx <- sample(nrow(d), n_rep)

  purrr::map_dfr(seq_along(idx), function(m) {
    r <- idx[m]
    w <- vapply(seq_len(k), function(j) P[[j]][r, ages + 1], numeric(n))
    w <- pmax(w, 0); w <- w / rowSums(w)

    # observed
    q_obs <- ppc_state_weights(lphi_obs, w, mu[r, ], sg[r, ])
    o <- ppc_discrepancy(lphi_obs, q_obs, ages, band, trim)

    # replicated under fitted, age-invariant model
    st <- apply(w, 1, function(p) sample.int(k, 1, prob = p))
    lphi_rep <- rnorm(n, mu[r, st], sg[r, st])
    q_rep <- ppc_state_weights(lphi_rep, w, mu[r, ], sg[r, ])
    p <- ppc_discrepancy(lphi_rep, q_rep, ages, band, trim)

    dplyr::bind_rows(dplyr::mutate(o, kind = "observed",   rep = m),
                     dplyr::mutate(p, kind = "replicated", rep = m))
  }) |> dplyr::mutate(virus = virus)
}


ppc_run_all <- function(specs, n_rep = 1000, seed = 1) {
  set.seed(seed)
  purrr::imap(specs, function(s, v) ppc_run_one(s$draws, s$plot, v, s$k, n_rep)) |>
    dplyr::bind_rows() |>
    dplyr::mutate(virus = factor(virus, c("EV71", "CVA6", "EV68")),
                  state = factor(state, 1:3, c("S", "I++", "I+")))
}

ppc_summarise <- function(res) {
  # band profiles: observed point vs replicated interval
  prof <- dplyr::filter(res, !is.na(band))
  prof_summ <- dplyr::left_join(
    prof |> dplyr::filter(kind == "replicated") |> dplyr::group_by(virus, state, band) |>
      dplyr::summarise(lo = quantile(est, .025), hi = quantile(est, .975), .groups = "drop"),
    prof |> dplyr::filter(kind == "observed") |> dplyr::group_by(virus, state, band) |>
      dplyr::summarise(obs = median(est), eff_n = median(eff_n), .groups = "drop"),
    by = c("virus", "state", "band")
  ) |> dplyr::mutate(inside = obs >= lo & obs <= hi)

  # age slope: paired within draw, posterior predictive p-value
  slp <- dplyr::filter(res, is.na(band)) |>
    dplyr::select(virus, state, rep, kind, est) |>
    tidyr::pivot_wider(names_from = kind, values_from = est) |>
    dplyr::group_by(virus, state) |>
    dplyr::summarise(obs_slope = median(observed),
                     rep_lo    = quantile(replicated, .025),
                     rep_hi    = quantile(replicated, .975),
                     ppp       = mean(replicated >= observed), .groups = "drop")

  list(within_serostate_profile = prof_summ, within_serostate_slope = slp)
}

ppc_plot <- function(prof_summ) {
  ggplot(prof_summ, aes(band)) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 3,
                   alpha = .35, colour = "steelblue") +
    geom_point(aes(y = obs), size = 2) +
    facet_grid(state ~ virus, scales = "free_y") +
    labs(x = "Age band", y = expression(weighted~mean~log~phi)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

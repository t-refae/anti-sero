#### seroreversion sensitivity: SII (primary) against SIIS ####

siis_serostate_cols <- c(S = "#1F77B4FF", Ipp = "#FF7F0EFF", Ip = "#8B4513")
siis_serostate_levels <- c("S", "Ipp", "Ip")
siis_serostate_labels <- c(S = "S", Ipp = "I++", Ip = "I+")

siis_scalar_draws <- function(d, stem, default = NULL) {
  nm <- intersect(c(stem, paste0(stem, "[1]")), names(d))
  if (!length(nm)) {
    if (is.null(default)) stop("could not find '", stem, "' in draws")
    return(rep(default, nrow(d)))
  }
  as.numeric(d[[nm[1]]])
}

siis_lambda_long_matrix <- function(d, age_max) {
  flat <- paste0("lambda_long[", seq_len(age_max), "]")
  row1 <- paste0("lambda_long[1,", seq_len(age_max), "]")
  col1 <- paste0("lambda_long[", seq_len(age_max), ",1]")
  cols <- if (all(flat %in% names(d))) flat
  else if (all(row1 %in% names(d))) row1
  else if (all(col1 %in% names(d))) col1
  else stop("could not locate ", age_max, " lambda_long columns")
  as.matrix(d[, cols, drop = FALSE])
}

siis_simulate_serodynamics <- function(lambda_long, psi, age_max, omega = 0) {
  S <- numeric(age_max); I <- numeric(age_max); R <- numeric(age_max)
  S[1] <- 1; I[1] <- 0; R[1] <- 0
  
  if (omega == 0) {
    for (a in 2:age_max) {
      lam  <- lambda_long[a - 1]
      oldS <- S[a - 1]
      oldI <- I[a - 1]
      
      S[a] <- oldS * exp(-lam)
      
      if (abs(psi - lam) > 1e-12) {
        I[a] <- exp(-psi) * oldI + (lam / (psi - lam)) * oldS * (exp(-lam) - exp(-psi))
      } else {
        I[a] <- exp(-psi) * (oldI + psi * oldS)
      }
      
      R[a] <- 1 - (S[a] + I[a])
    }
  } else {
    for (a in 2:age_max) {
      lam <- lambda_long[a - 1]
      A <- matrix(c(-lam,   0,     omega,
                    lam,  -psi,   0,
                    0,     psi,  -omega),
                  nrow = 3, byrow = TRUE)
      x <- as.vector(expm::expm(A) %*% c(S[a - 1], I[a - 1], R[a - 1]))
      S[a] <- x[1]; I[a] <- x[2]; R[a] <- x[3]
    }
  }
  
  cbind(S = S, I = I, R = R)
}

siis_plot_serodynamics_local <- function(draws_df, age_max, title,
                                    n_samples = 300, seed = 1) {
  
  ages <- 0:(age_max - 1)
  lam_mat <- siis_lambda_long_matrix(draws_df, age_max)
  
  psi_v   <- siis_scalar_draws(draws_df, "psi",   default = 0)
  omega_v <- siis_scalar_draws(draws_df, "omega", default = 0)
  
  set.seed(seed)
  idx <- sample.int(nrow(draws_df), size = min(n_samples, nrow(draws_df)))
  
  sims <- lapply(idx, function(r) {
    siis_simulate_serodynamics(lam_mat[r, ], psi_v[r], age_max, omega_v[r])
  })
  
  S_mat <- do.call(cbind, lapply(sims, function(M) M[, "S"]))
  I_mat <- do.call(cbind, lapply(sims, function(M) M[, "I"]))
  R_mat <- do.call(cbind, lapply(sims, function(M) M[, "R"]))
  
  state_names <- siis_serostate_levels
  
  df <- data.frame(Age = ages)
  df$S_mean <- rowMeans(S_mat)
  df$S_lo   <- apply(S_mat, 1, quantile, 0.025)
  df$S_hi   <- apply(S_mat, 1, quantile, 0.975)
  df$Ipp_mean <- rowMeans(I_mat)
  df$Ipp_lo   <- apply(I_mat, 1, quantile, 0.025)
  df$Ipp_hi   <- apply(I_mat, 1, quantile, 0.975)
  df$Ip_mean  <- rowMeans(R_mat)
  df$Ip_lo    <- apply(R_mat, 1, quantile, 0.025)
  df$Ip_hi    <- apply(R_mat, 1, quantile, 0.975)
  
  df_long <- tidyr::pivot_longer(
    df, cols = -Age,
    names_to = c("State", ".value"),
    names_pattern = "(.*)_(mean|lo|hi)"
  )
  df_long$State <- factor(df_long$State, levels = state_names)
  
  ggplot(df_long, aes(x = Age)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = State), alpha = 0.18) +
    geom_line(aes(y = mean, color = State), linewidth = 1.3) +
    scale_color_manual(values = siis_serostate_cols[state_names],
                       breaks = state_names,
                       labels = siis_serostate_labels[state_names],
                       limits = state_names, drop = FALSE) +
    scale_fill_manual(values = siis_serostate_cols[state_names],
                      breaks = state_names,
                      labels = siis_serostate_labels[state_names],
                      limits = state_names, drop = FALSE) +
    scale_x_continuous(breaks = seq(0, 90, by = 10), limits = c(0, age_max)) +
    labs(title = title, x = "Age (Years)", y = "Proportion",
         color = "Serostate", fill = "Serostate") +
    theme_minimal() +
    theme(
      legend.position = "right",
      plot.title   = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x  = element_text(size = 14),
      axis.text.y  = element_text(size = 14),
      legend.box = "vertical", legend.direction = "vertical",
      legend.title = element_text(size = 14, face = "bold"),
      legend.text  = element_text(size = 14),
      legend.key.height = grid::unit(1, "cm"),
      legend.key.width  = grid::unit(2, "cm")
    ) +
    guides(color = guide_legend(override.aes = list(linewidth = 2)))
}

siis_foi_summary_local <- function(draws_df, age_max) {
  M <- siis_lambda_long_matrix(draws_df, age_max)
  data.frame(Age  = seq_len(age_max),
             mean = colMeans(M),
             `q2.5`   = apply(M, 2, stats::quantile, 0.025),
             `q97.5`  = apply(M, 2, stats::quantile, 0.975))
}

siis_serodynamics_summary <- function(draws_df, age_max, label,
                                 n_samples = 300, seed = 1) {
  
  ages    <- 0:(age_max - 1)
  lam_mat <- siis_lambda_long_matrix(draws_df, age_max)
  psi_v   <- siis_scalar_draws(draws_df, "psi",   default = 0)
  omega_v <- siis_scalar_draws(draws_df, "omega", default = 0)
  
  set.seed(seed)
  idx <- sample.int(nrow(draws_df), size = min(n_samples, nrow(draws_df)))
  
  sims <- lapply(idx, function(r) {
    siis_simulate_serodynamics(lam_mat[r, ], psi_v[r], age_max, omega_v[r])
  })
  
  S_mat <- do.call(cbind, lapply(sims, function(M) M[, "S"]))
  I_mat <- do.call(cbind, lapply(sims, function(M) M[, "I"]))
  R_mat <- do.call(cbind, lapply(sims, function(M) M[, "R"]))
  
  df <- data.frame(Age = ages)
  df$S_mean   <- rowMeans(S_mat)
  df$S_lo     <- apply(S_mat, 1, quantile, 0.025)
  df$S_hi     <- apply(S_mat, 1, quantile, 0.975)
  df$Ipp_mean <- rowMeans(I_mat)
  df$Ipp_lo   <- apply(I_mat, 1, quantile, 0.025)
  df$Ipp_hi   <- apply(I_mat, 1, quantile, 0.975)
  df$Ip_mean  <- rowMeans(R_mat)
  df$Ip_lo    <- apply(R_mat, 1, quantile, 0.025)
  df$Ip_hi    <- apply(R_mat, 1, quantile, 0.975)
  
  out <- tidyr::pivot_longer(
    df, cols = -Age,
    names_to = c("State", ".value"),
    names_pattern = "(.*)_(mean|lo|hi)"
  )
  out$State <- factor(out$State, levels = siis_serostate_levels)
  out$Model <- label
  out
}


siis_fmt_val <- function(x) {
  ifelse(is.na(x), "\u2013",
         ifelse(abs(x) >= 10,   sprintf("%.1f", x),
                ifelse(abs(x) >= 1,    sprintf("%.2f", x),
                       ifelse(abs(x) >= 0.01, sprintf("%.3f", x),
                              sprintf("%.4f", x)))))
}

siis_row_map <- c(
  "mu_x[1]"      = "\\mu_{S}",
  "mu_x[2]"      = "\\mu_{I_{++}}",
  "mu_x[3]"      = "\\mu_{I_{+}}",
  "sigma_phi[1]" = "\\sigma_{\\phi}",
  "psi"          = "\\psi",
  "omega"        = "\\omega",
  "lambda_1"     = "\\lambda_{1}",
  "kappa"        = "\\kappa",
  "half_life"    = "t_{1/2}\\ \\text{(years)}"
)

siis_canonicalise <- function(v) {
  scalars <- c("psi", "omega", "lambda_1", "kappa")
  ifelse(v %in% paste0(scalars, "[1]"), sub("\\[1\\]$", "", v), v)
}

siis_model_summary <- function(d, label) {
  d <- as_draws_df(d)
  
  # derived seroreversion half-life (SIIS only)
  om <- intersect(c("omega", "omega[1]"), names(d))
  if (length(om)) d$half_life <- log(2) / d[[om[1]]]
  
  keep <- names(d)[siis_canonicalise(names(d)) %in% names(siis_row_map)]
  
  summarise_draws(subset_draws(d, variable = keep),
                  median, sd, ~quantile(.x, c(0.025, 0.975)),
                  rhat, ess_bulk) |>
    as_tibble() |>
    rename(`q2.5` = `2.5%`, `q97.5` = `97.5%`) |>
    mutate(variable = siis_canonicalise(variable),
           Model = label)
}

siis_run <- function(sii, siis, plot_data, label, col) {

s <- list(label = label, col = col)
age_max <- plot_data$age_max

foi <- bind_rows(
  siis_foi_summary_local(sii,  age_max) |> mutate(Model = "SII"),
  siis_foi_summary_local(siis, age_max) |> mutate(Model = "SIIS")
) |> mutate(Model = factor(Model, levels = c("SII", "SIIS")))

pA <- ggplot(foi, aes(Age, mean, colour = Model, fill = Model)) +
  ggtitle(s$label) +
  geom_ribbon(aes(ymin = `q2.5`, ymax = `q97.5`), alpha = 0.3, colour = NA) +
  geom_line(linewidth = 1.5) +
  scale_colour_manual(values = c(SII = s$col, SIIS = "grey55")) +
  scale_fill_manual(  values = c(SII = s$col, SIIS = "grey55")) +
  scale_x_log10() +
  labs(x = "Age (Years)", y = "Force of Infection",
       colour = "Model", fill = "Model") +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 12),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text  = element_text(size = 12),
    legend.position = c(0.75, 0.75),
    legend.justification = c("left", "bottom"),
    legend.background = element_rect(fill = alpha("white", 0.8), colour = NA),
    legend.key.width = grid::unit(1.5, "cm")
  ) +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.5)))

sero_both <- bind_rows(
  siis_serodynamics_summary(sii,  age_max, "SII"),
  siis_serodynamics_summary(siis, age_max, "SIIS")
) |>
  mutate(Model = factor(Model, levels = c("SII", "SIIS")))

pB <- ggplot(sero_both, aes(x = Age)) +
  geom_ribbon(
    data = dplyr::filter(sero_both, Model == "SII"),
    aes(ymin = lo, ymax = hi, fill = State),
    alpha = 0.22
  ) +
  geom_ribbon(
    data = dplyr::filter(sero_both, Model == "SIIS"),
    aes(ymin = lo, ymax = hi, fill = State),
    alpha = 0.12
  ) +
  geom_line(aes(y = mean, colour = State, linetype = Model), linewidth = 1.3) +
  scale_color_manual(values = siis_serostate_cols[siis_serostate_levels],
                     breaks = siis_serostate_levels,
                     labels = siis_serostate_labels[siis_serostate_levels],
                     limits = siis_serostate_levels, drop = FALSE) +
  scale_fill_manual(values = siis_serostate_cols[siis_serostate_levels],
                    breaks = siis_serostate_levels,
                    labels = siis_serostate_labels[siis_serostate_levels],
                    limits = siis_serostate_levels, drop = FALSE) +
  scale_linetype_manual(values = c(SII = "solid", SIIS = "22")) +
  scale_x_continuous(breaks = seq(0, 90, by = 10), limits = c(0, age_max)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Age (Years)", y = "Proportion",
       colour = "Serostate", fill = "Serostate", linetype = "Model") +
  theme_minimal() +
  theme(
    legend.position = "right",
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.box = "vertical", legend.direction = "vertical",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text  = element_text(size = 14),
    legend.key.height = grid::unit(1, "cm"),
    legend.key.width  = grid::unit(2, "cm")
  ) +
  guides(
    colour   = guide_legend(order = 1, override.aes = list(linewidth = 2, linetype = "solid")),
    fill     = "none",
    linetype = guide_legend(order = 2, override.aes = list(linewidth = 1, colour = "black"))
  )

fig <- (pA | pB) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold"))

chk <- sero_both |>
  group_by(Model, Age) |>
  summarise(tot = sum(mean), .groups = "drop")
stopifnot(max(abs(chk$tot - 1)) < 1e-8)

tab_long <- bind_rows(siis_model_summary(sii, "SII"), siis_model_summary(siis, "SIIS")) |>
  transmute(
    variable,
    Model,
    median   = siis_fmt_val(median),
    interval = paste0(siis_fmt_val(`q2.5`), " \u2013 ", siis_fmt_val(`q97.5`)),
    rhat     = sprintf("%.3f", rhat),
    ess      = sprintf("%.0f", ess_bulk)
  )

tab <- tab_long |>
  pivot_wider(names_from = Model, values_from = c(median, interval, rhat, ess),
              names_glue = "{Model}_{.value}") |>
  mutate(variable = factor(variable, levels = names(siis_row_map))) |>
  arrange(variable) |>
  mutate(variable = paste0("$", siis_row_map[as.character(variable)], "$")) |>
  mutate(across(everything(), ~ tidyr::replace_na(.x, "\u2013"))) |>
  select(variable,
         SII_median,  SII_interval,  SII_rhat,  SII_ess,
         SIIS_median, SIIS_interval, SIIS_rhat, SIIS_ess)

gt_tab <- gt(tab) |>
  tab_header(
    title = paste0(s$label, ": SII and SIIS parameter estimates")
  ) |>
  gt_theme_nytimes() |>
  fmt_markdown(columns = variable) |>
  cols_label(
    variable      = "",
    SII_median    = "Median",  SII_interval = html(
      "95% C<span style='font-variant: normal; text-transform: none;'>r</span>I"
    ),
    SII_rhat      = "R-hat",   SII_ess       = "ESS",
    SIIS_median   = "Median",  SIIS_interval = html(
      "95% C<span style='font-variant: normal; text-transform: none;'>r</span>I"
    ),
    SIIS_rhat     = "R-hat",   SIIS_ess      = "ESS"
  ) |>
  tab_spanner(label = "SII (primary)",
              columns = c(SII_median, SII_interval, SII_rhat, SII_ess)) |>
  tab_spanner(label = "SIIS (sensitivity)",
              columns = c(SIIS_median, SIIS_interval, SIIS_rhat, SIIS_ess)) |>
  cols_align(align = "center", columns = variable) |>
  cols_align(align = "right",  columns = -variable) |>
  tab_style(
    style = list(cell_text(weight = "bold"),
                 cell_borders(sides = "bottom", color = "#222222", weight = px(1))),
    locations = cells_column_labels(everything())
  ) |>
  tab_style(
    style = cell_borders(sides = "left", color = "#D9D9D9", weight = px(1)),
    locations = cells_body(columns = SIIS_median)
  ) |>
  tab_style(
    style = cell_text(style = "italic"),
    locations = cells_body(rows = variable == paste0("$", siis_row_map[["half_life"]], "$"))
  ) |>
  cols_width(
    variable ~ px(110),
    ends_with("_median")   ~ px(72),
    ends_with("_interval") ~ px(118),
    ends_with("_rhat")     ~ px(58),
    ends_with("_ess")      ~ px(64)
  )|>
  tab_options(
    table.font.size = px(14),
    heading.title.font.size = px(14),
    heading.align = "center",
    column_labels.font.weight = "bold",
    column_labels.padding = px(5),
    data_row.padding = px(4),
    table.border.top.color = "#222222",
    table.border.top.width = px(1),
    table.border.bottom.color = "#222222",
    table.border.bottom.width = px(1),
    column_labels.border.bottom.color = "#222222",
    column_labels.border.bottom.width = px(1),
    table_body.hlines.color = "#D9D9D9",
    table_body.hlines.width = px(0.5),
    
    container.overflow.x = FALSE,
    container.overflow.y = FALSE,
    container.width = px(820),
    table.width = px(800)
  )


peak <- sero_both |>
  filter(State == "Ipp") |>
  group_by(Model) |>
  slice_max(mean, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(virus = s$label, Model, quantity = "I++ peak", Age,
            pct = 100 * mean, lo = 100 * lo, hi = 100 * hi)

susc <- sero_both |>
  filter(State == "S", Age %in% c(40, 60)) |>
  transmute(virus = s$label, Model, quantity = "S proportion", Age,
            pct = 100 * mean, lo = 100 * lo, hi = 100 * hi)

list(fig = fig, numbers = bind_rows(peak, susc), table = tab, gt = gt_tab)
}

siis_save <- function(res, dir = "outputs/seroreversion") {
  ensure_dir(dir)
  files <- character(0)

  for (v in names(res)) {
    f_fig <- file.path(dir, paste0(v, "_SIIS_sensitivity.pdf"))
    ggsave(f_fig, res[[v]]$fig, width = 12, height = 5, device = cairo_pdf)

    f_csv <- file.path(dir, paste0(v, "_SIIS_parameter_table.csv"))
    readr::write_csv(res[[v]]$table, f_csv)

    f_tab <- save_gt_pdf(res[[v]]$gt,
                         file.path(dir, paste0(v, "_SIIS_parameter_table.pdf")))
    files <- c(files, f_fig, f_csv, f_tab)
  }

  f_num <- file.path(dir, "SIIS_key_numbers.csv")
  readr::write_csv(bind_rows(lapply(res, `[[`, "numbers")), f_num)

  # one figure for supplement (one row per serotype)
  fig_all <- patchwork::wrap_plots(lapply(res, `[[`, "fig"), ncol = 1) +
    plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
    theme(plot.tag = element_text(face = "bold"))
  f_all <- file.path(dir, "SIIS_sensitivity.pdf")
  ggsave(f_all, fig_all, width = 12, height = 5 * length(res), device = cairo_pdf)

  c(files, f_num, f_all)
}

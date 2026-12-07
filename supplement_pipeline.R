## Supplementary analyses
## sourced from _targets file after global MCMC settings, a la k0_pipeline
## associated functions in R/06_supplement_helpers ... R/14_simulation

#### shared compiled models ####

supp_model_targets <- list(
  tar_target(supp_file_sis,       "Stan/antibody_sero_sis.stan",            format = "file"),
  tar_target(supp_file_siis,      "Stan/antibody_sero_siis.stan",           format = "file"),
  tar_target(supp_file_joint_sii, "Stan/antibody_sero_joint.stan",          format = "file"),
  tar_target(supp_file_joint_si,  "Stan/antibody_sero_joint_two_comp.stan", format = "file"),
  tar_target(supp_file_mech,      "Stan/antibody_mech.stan",                format = "file"),

  tar_target(supp_model_sis,       supp_model(supp_file_sis)),
  tar_target(supp_model_siis,      supp_model(supp_file_siis)),
  tar_target(supp_model_joint_sii, supp_model(supp_file_joint_sii)),
  tar_target(supp_model_joint_si,  supp_model(supp_file_joint_si)),
  tar_target(supp_model_mech,      supp_model(supp_file_mech))
)


#### manuscript statements quantified ####

rn_targets <- list(
  tar_target(rn_ind, dplyr::bind_rows(
    rn_individuals(EV71_shared_summary_antibody_sero, sero_plot_data_EV71, "EV-A71", 3),
    rn_individuals(CVA6_shared_summary_antibody_sero, sero_plot_data_CVA6, "CVA6",   3),
    rn_individuals(EV68_summary_antibody_sero_two_compartment,
                   sero_plot_data_EV68, "EV-D68", 2))),

  tar_target(rn_serostate, rn_serostate_tables(rn_ind)),

  tar_target(rn_pop_EV71, rn_population(EV71_shared_draws_antibody_sero,
                                        EV71_shared_summary_antibody_sero,
                                        sero_plot_data_EV71, "EV-A71", 3)),
  tar_target(rn_pop_CVA6, rn_population(CVA6_shared_draws_antibody_sero,
                                        CVA6_shared_summary_antibody_sero,
                                        sero_plot_data_CVA6, "CVA6", 3)),
  tar_target(rn_pop_EV68, rn_population(EV68_draws_antibody_sero_two_compartment,
                                        EV68_summary_antibody_sero_two_compartment,
                                        sero_plot_data_EV68, "EV-D68", 2)),

  tar_target(rn_population_tables,
             rn_bind_population(list(rn_pop_EV71, rn_pop_CVA6, rn_pop_EV68))),

  tar_target(rn_files,
             supp_write_csvs(c(rn_serostate, rn_population_tables),
                             "outputs/results_numbers"),
             format = "file")
)


#### seroreversion sensitivity, SII vs. SIIS for EV-A71 and CVA6 ####

siis_targets <- list(
  tar_target(siis_res_EV71,
             siis_run(EV71_shared_draws_antibody_sero,
                      EV71_sr_3_shared_draws_antibody_sero_siis,
                      sero_plot_data_EV71, label = "EV-A71", col = "#A020F0")),
  tar_target(siis_res_CVA6,
             siis_run(CVA6_shared_draws_antibody_sero,
                      CVA6_sr_3_shared_draws_antibody_sero_siis,
                      sero_plot_data_CVA6, label = "CVA6", col = "#009E73")),

  tar_target(siis_files,
             siis_save(list(EV71 = siis_res_EV71, CVA6 = siis_res_CVA6),
                       dir = "outputs/seroreversion"),
             format = "file")
)


#### age-stratified PPC ####

ppc_targets <- list(
  tar_target(ppc_res, ppc_run_all(list(
    EV71 = list(draws = EV71_shared_draws_antibody_sero,
                plot  = sero_plot_data_EV71, k = 3),
    CVA6 = list(draws = CVA6_shared_draws_antibody_sero,
                plot  = sero_plot_data_CVA6, k = 3),
    EV68 = list(draws = EV68_draws_antibody_sero_two_compartment,
                plot  = sero_plot_data_EV68, k = 2)
  ), n_rep = 1000, seed = 1)),

  tar_target(ppc_summary, ppc_summarise(ppc_res)),

  tar_target(ppc_files,
             c(supp_write_csvs(ppc_summary, "outputs/ppc_age"),
               save_plot_pdf(ppc_plot(ppc_summary$within_serostate_profile),
                             "outputs/ppc_age/within_serostate_ppc.pdf", 10, 7)),
             format = "file")
)


#### piecewise-constant FOI ####

pw_targets <- list(
  tar_target(pw_draws_EV71,
             pw_fit(supp_model_siis, sero_stan_data_EV71, sigma_by_state = 0L,
                    seed = sero_seed, threads_per_chain = sero_threads)),
  tar_target(pw_draws_CVA6,
             pw_fit(supp_model_siis, sero_stan_data_CVA6, sigma_by_state = 0L,
                    seed = sero_seed, threads_per_chain = sero_threads)),
  tar_target(pw_draws_EV68,
             pw_fit(supp_model_sis, sero_stan_data_EV68, sigma_by_state = 1L,
                    seed = sero_seed, threads_per_chain = sero_threads)),

  tar_target(pw_results, pw_compare(list(
    EV71 = list(label = "EV-A71", exp = EV71_shared_draws_antibody_sero,
                pw = pw_draws_EV71, ages = sero_stan_data_EV71$ages),
    CVA6 = list(label = "CVA6", exp = CVA6_shared_draws_antibody_sero,
                pw = pw_draws_CVA6, ages = sero_stan_data_CVA6$ages),
    EV68 = list(label = "EV-D68", exp = EV68_draws_antibody_sero_two_compartment,
                pw = pw_draws_EV68, ages = sero_stan_data_EV68$ages)
  ))),

  tar_target(pw_files,
             c(save_plot_pdf(pw_results$plot,
                             "outputs/piecewise_foi/piecewise_vs_exponential.pdf", 11, 4),
               supp_write_csvs(pw_results$tables, "outputs/piecewise_foi")),
             format = "file")
)


#### k1 sensitivity ####

k1l_grid <- tidyr::expand_grid(
  tibble::tibble(virus = c("EV71", "CVA6", "EV68"),
                 label = c("EV-A71", "CVA6", "EV-D68")),
  tibble::tibble(q  = c(0.05, 0.25, 0.50, 0.75, 0.95),
                 id = c("q05", "q25", "q50", "q75", "q95"))
) |>
  dplyr::mutate(
    s1 = rlang::syms(paste0("k1l_s1_", virus)),
    sero_data = rlang::syms(ifelse(virus == "EV68", "sero_stan_data_EV68",
                                   paste0("sero_stan_data_", virus, "_shared"))),
    sero_model = rlang::syms(ifelse(virus == "EV68", "ps_sero_model_si",
                                    "ps_sero_model_sii"))
  )

k1l_targets <- list(
  tar_target(k1l_s1_EV71, k1l_stage1(ab_EV71_draws_antibody_mech)),
  tar_target(k1l_s1_CVA6, k1l_stage1(ab_CVA6_draws_antibody_mech)),
  tar_target(k1l_s1_EV68, k1l_stage1(ab_EV68_draws_antibody_mech)),

  tar_map(
    values = k1l_grid,
    names = c(virus, id),
    tar_target(
      k1l_rung,
      k1l_fit_rung(
        model = sero_model, s1 = s1, sero_stan_data = sero_data,
        q = q, n_keep = n_phi_draws_thin, virus = virus, label = label,
        seed              = sero_seed,
        iter_warmup       = sero_iter_warmup,
        iter_sampling     = sero_iter_sampling - sero_iter_warmup,
        chains            = sero_chains,
        parallel_chains   = sero_parallel,
        threads_per_chain = sero_threads
      )
    )
  ),

  tar_target_raw(
    "k1l_tables",
    rlang::call2("k1l_collect",
                 !!!rlang::syms(paste0("k1l_rung_", k1l_grid$virus, "_", k1l_grid$id)))
  ),

  tar_target(k1l_files,
             c(supp_write_csvs(k1l_tables, "outputs/k1_ladder"),
               save_plot_pdf(k1l_plot(k1l_tables$k1_ladder),
                             "outputs/k1_ladder/k1_ladder.pdf", 12, 9)),
             format = "file")
)


#### EV-D68 model selection by year ####

bys_grid <- tidyr::expand_grid(
  year = c(2006L, 2011L, 2017L),
  tibble::tribble(
    ~model_id,     ~family, ~sigma, ~free_omega, ~model_name,
    "SI_shared",   "si",    0L,     FALSE,       "ps_sero_model_si",
    "SI_bystate",  "si",    1L,     FALSE,       "ps_sero_model_si",
    "SII_shared",  "sii",   0L,     FALSE,       "ps_sero_model_sii",
    "SIS_shared",  "sis",   0L,     TRUE,        "supp_model_sis",
    "SIS_bystate", "sis",   1L,     TRUE,        "supp_model_sis",
    "SIIS_shared", "siis",  0L,     TRUE,        "supp_model_siis"
  )
) |>
  dplyr::mutate(sero_model = rlang::syms(model_name))

bys_keys <- paste0(bys_grid$year, "_", bys_grid$model_id)

bys_targets <- list(
  tar_map(
    values = dplyr::select(bys_grid, -model_name),
    names = c(year, model_id),
    tar_target(
      bys_draws,
      bys_fit(
        model = sero_model,
        base_sero_data = sero_stan_data_EV68,
        serum_meta     = ab_prep_EV68$serum_meta,
        year = year, family = family,
        sigma_by_state = sigma, free_omega = free_omega,
        omega_prior_sd = sero_omega_prior_sd,
        seed              = sero_seed,
        iter_warmup       = sero_iter_warmup,
        iter_sampling     = sero_iter_sampling - sero_iter_warmup,
        sr_iter_warmup    = sero_sr_iter_warmup,
        sr_adapt_delta    = sero_sr_adapt_delta,
        chains            = sero_chains,
        parallel_chains   = sero_parallel,
        threads_per_chain = sero_threads
      )
    )
  ),

  tar_target_raw(
    "bys_summary",
    rlang::call2("bys_summarise",
                 rlang::call2("list",
                              !!!stats::setNames(rlang::syms(paste0("bys_draws_", bys_keys)),
                                                 bys_keys)))
  ),

  tar_target(bys_files,
             c(supp_write_csvs(bys_summary, "outputs/model_selection_by_year"),
               save_plot_pdf(bys_plot(bys_summary$loo_by_year),
                             "outputs/model_selection_by_year/loo_by_year.pdf", 11, 4)),
             format = "file")
)


#### joint vs two-stage inference ####

joint_targets <- list(
  tar_target(joint_data_EV71, joint_data(ab_prep_EV71, n_states = 3, sigma_by_state = 0L)),
  tar_target(joint_data_CVA6, joint_data(ab_prep_CVA6, n_states = 3, sigma_by_state = 0L)),
  tar_target(joint_data_EV68, joint_data(ab_prep_EV68, n_states = 2, sigma_by_state = 1L)),

  tar_target(joint_draws_EV71, joint_fit(supp_model_joint_sii, joint_data_EV71)),
  tar_target(joint_draws_CVA6, joint_fit(supp_model_joint_sii, joint_data_CVA6)),
  tar_target(joint_draws_EV68, joint_fit(supp_model_joint_si,  joint_data_EV68)),

  tar_target(joint_cmp_EV71,
             joint_compare(joint_draws_EV71, EV71_shared_draws_antibody_sero,
                           # EV71_unw_draws_antibody_sero,
                           ab_EV71_draws_antibody_mech, "EV71")),
  tar_target(joint_cmp_CVA6,
             joint_compare(joint_draws_CVA6, CVA6_shared_draws_antibody_sero,
                           # CVA6_unw_draws_antibody_sero,
                           ab_CVA6_draws_antibody_mech, "CVA6")),
  tar_target(joint_cmp_EV68,
             joint_compare(joint_draws_EV68, EV68_draws_antibody_sero_two_compartment,
                           # EV68_unw_draws_antibody_sero_two_compartment,
                           ab_EV68_draws_antibody_mech, "EV68")),

  tar_target(joint_tables,
             joint_collect(list(joint_cmp_EV71, joint_cmp_CVA6, joint_cmp_EV68))),

  tar_target(joint_files,
             c(save_plot_pdf(joint_plot(joint_tables$joint_vs_two_stage_all),
                             "outputs/joint_vs_two_stage/joint_vs_two_stage_all.pdf", 14, 6),
               supp_write_csvs(joint_tables, "outputs/joint_vs_two_stage")),
             format = "file")
)


#### simulation and parameter recovery study ####

# generating values 
SIM_TRUE <- list(lambda_1 = 0.1, kappa = 0.3, psi = 0.05,
                 mu = c(2, 6, 4),   # S, I++, I+
                 sigma = 1, k1 = 4)

sim_targets <- list(
  tar_target(sim_data, sim_generate(sero_stan_data_EV71$ages, SIM_TRUE, seed = 1)),

  # stage 1 recovery, and stage 1 of the full-pipeline recovery
  tar_target(sim_s1_fit,  sim_fit_stage1(supp_model_mech, sim_data$s1$data,
                                         threads_per_chain = ab_threads)),
  tar_target(sim_s1b_fit, sim_fit_stage1(supp_model_mech, sim_data$s2$data,
                                         threads_per_chain = ab_threads)),

  tar_target(sim_sero_data,
             sim_make_sero_data(sim_s1b_fit, sim_data, n_keep = n_phi_draws_thin)),
  tar_target(sim_s2_draws,
             sim_fit_stage2(ps_sero_model_sii, sim_sero_data,
                            seed = sero_seed, threads_per_chain = sero_threads)),

  tar_target(sim_rec1, sim_stage1_recovery(sim_s1_fit, sim_data)),
  tar_target(sim_rec2, sim_stage2_recovery(sim_s2_draws, sim_data)),

  tar_target(sim_files, sim_save(sim_data, sim_rec1, sim_rec2), format = "file")
)

# Bayesian inference from virus neutralisation assay data

R and Stan code for the analysis in: <https://doi.org/10.64898/2026.05.18.726027>

A two-stage Bayesian pipeline from well-level virus neutralisation assay data to age-dependent force of infection for CVA6, EV-A71 and EV-D68.

1.  **Antibody model.** A probit dose-response model estimates each individual's antibody concentration (`φ`) from well-level survival across a dilution series, with a slope `k1` shared across individuals.
2.  **Serocatalytic mixture model.** Posterior draws of `log φ` are carried into an age-structured serocatalytic mixture model. The model infers the force of infection `λ(a) = λ₁exp(−κ(a−1))`, the serostate-specific antibody distributions and, where present, the waning rate `ψ` and seroreversion rate `ω`.

## Models

| File | Model |
|------------------------------------|------------------------------------|
| `Stan/antibody_mech.stan` | Stage 1: binomial well counts, probit link, shared slope `k1`, half-Cauchy(0, 500) prior on `φ`. |
| `Stan/antibody_mech_k0.stan` | Stage 1 with a fixed or free intercept `k0` and adjustable prior scales (intercept and prior-sensitivity analyses). |
| `Stan/antibody_sero_two_compartment.stan` | **SI** (S → I++). Primary model for EV-D68, with serostate-specific scales. |
| `Stan/antibody_sero.stan` | **SII** (S → I++ → I+). Primary model for CVA6 and EV-A71, with a shared scale. |
| `Stan/antibody_sero_sis.stan` | **SIS** (SI with seroreversion at rate `ω`). |
| `Stan/antibody_sero_siis.stan` | **SIIS** (SII with seroreversion at rate `ω`). |
| `Stan/antibody_sero_joint.stan` | Stages 1 and 2 fitted jointly, SII. |
| `Stan/antibody_sero_joint_two_comp.stan` | Stages 1 and 2 fitted jointly, SI. |

Every second-stage model takes `sigma_by_state` (1 = one scale per serostate, 0 = shared) and `log_w` (the log importance weight of each first-stage draw).

## Layout

```         
_targets.R                        # main pipeline (targets + stantargets)
k0_pipeline.R                     # targets: intercept (k0) analysis
phi_k1_prior_pipeline.R           # targets: prior sensitivity for phi and k1
supplement_pipeline.R             # targets: supplementary analyses (functions in R/06 to R/14)
make_combined_parameter_table.R   # to generate Table S5, run manually after main pipeline
R/                                # 00_utils, 01_antibody_ppc, 02_antibody_to_sero_data,
                                  # 03_combine, 04_plots, 05_seroreversion_and_prior_sensitivity,
                                  # 06_supplement_helpers, 07_results_numbers, 08_siis_sensitivity,
                                  # 09_age_ppc, 10_piecewise_foi, 11_k1_ladder, 12_by_year_selection,
                                  # 13_joint, 14_simulation
Stan/                             # the .stan files above
data/raw/                         # {CA6,EV71,E68}_raw_well_observations.csv
data/processed/                   # fits from the earlier threshold-based analysis ("Old" force of infection)
```

Each raw data CSV has one row per individual and dilution, with `serumID` (pseudonymised), `Age`, `Year`, `titer`, `rep1`, `rep2`, `outcome` and `dilutions`.

## Requirements

-   R 4.5.2 and the packages listed at the top of `_targets.R`.
-   CmdStan 2.38.0, installed with `cmdstanr::install_cmdstan()`. Models are fitted with `cmdstanr`.
-   A headless Chrome or Edge for `gt::gtsave()` PDF export.

## Run

``` r
targets::tar_make()        # or: source("run_and_time_pipeline.R")
targets::tar_visnetwork()
```

MCMC settings, the number of first-stage draws carried into the second stage (`n_phi_draws_thin`) and the seeds are set at the top of `_targets.R`.

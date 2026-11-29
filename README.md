# cisMR-Horse and TEcisMR-Horse code

This repository contains the model implementation and simulation code supplied for **cisMR-Horse** and **TEcisMR-Horse**. Application-analysis scripts are intentionally excluded.

## Repository structure

```text
models/
  cis_mr_horse_jags_norho_0205.R
  TEcisMR.R

simulations/
  cisMR-Horse/
    cisMRHorse_J20.R
    cisMRHorse_J60.R
    cisMRHorse_J20_仅暴露SNP.R
    cisMRHorse_J60_仅暴露SNP.R
    cisMRHorse_weaklyinvalid.R
    cisMRHorse_weaklyassociated.R
  TEcisMR-Horse/
    TEcisMR_run_sim.R
```

## Model code

- `models/cis_mr_horse_jags_norho_0205.R`: JAGS implementation and R wrapper used for the supplied cisMR-Horse code.
- `models/TEcisMR.R`: JAGS implementation and R wrapper supplied for the trans-ethnic model code.

## Simulation code

The scripts under `simulations/cisMR-Horse/` contain the supplied single-ancestry simulation programs, including the J = 20 and J = 60 settings, exposure-associated-variant-only analyses, weak-pleiotropy simulations, and weak cross-set association simulations.

`simulations/TEcisMR-Horse/TEcisMR_run_sim.R` contains the supplied trans-ethnic simulation program.

The numerical settings in these scripts are retained as supplied. No attempt has been made to harmonize parameter values across scripts or with manuscript text.

## Software dependencies used in the supplied scripts

The code calls R/JAGS and the following R packages across the model and simulation files:

`R2jags`, `tidyverse`, `furrr`, `progressr`, `rlang`, `data.table`, `MAPLE`, `MendelianRandomization`, `MR.LDP`, `MR.Corr2`, `MRAID`, `MR.CUE`, `MASS`, `Matrix`, `stats4`, and `TEMR`.

JAGS is required by the model scripts through `R2jags`.

## Public-release cleanup

The statistical code and simulation parameter values are retained from the uploaded code. Only machine-specific `setwd()` statements containing local workstation/HPC paths were removed or replaced with a generic working-directory fallback. macOS metadata and application-analysis code were excluded.

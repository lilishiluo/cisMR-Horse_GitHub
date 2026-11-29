#!/usr/bin/env Rscript

rm(list = ls()); gc()

args   <- commandArgs(trailingOnly = TRUE)

scen_i <- if (length(args) >= 1 && nzchar(args[1]) && args[1] != "NA") as.integer(args[1]) else NA_integer_
arr1   <- suppressWarnings(as.integer(Sys.getenv("PBS_ARRAYID", "")))
arr2   <- suppressWarnings(as.integer(Sys.getenv("PBS_ARRAY_INDEX", "")))
if (is.na(scen_i) && !is.na(arr1)) scen_i <- arr1
if (is.na(scen_i) && !is.na(arr2)) scen_i <- arr2

ncores <- if (length(args) >= 2 && nzchar(args[2])) as.integer(args[2]) else NA_integer_
if (is.na(ncores)) ncores <- as.integer(Sys.getenv("PBS_NP", unset = "4"))

Sys.setenv(OMP_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1",
           OPENBLAS_NUM_THREADS = "1")

setwd(Sys.getenv("PBS_O_WORKDIR", getwd()))


suppressPackageStartupMessages({
  library(MASS)
  library(Matrix)
  library(stats4)
  library(TEMR)
  library(tidyverse)
  library(data.table)
  library(R2jags)
  library(furrr)
  library(rlang)
})
# Project-specific setwd() removed for public repository.

source("./code/载入函数/functions.R")
source("./code/载入函数/cisMR-Horse_jags_V2_VX.R")
source("./code/载入函数/TEcisMR-Horse-full.R")
source("./code/载入函数/TE-cisMR-Horse-G.R")
source("./code/载入函数/cisMR-cML.R")

S1_nopleio  <- expand_sc(
  "S1",
  J = 30, rho_T = c(0.2, 0.4, 0.6), rho_A = c(0.2, 0.4, 0.6), 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = 0, K2 = 0, tau_T = 0, tau_A = 0, 
  NxT = 2000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = 0.2)
S1_regular  <- expand_sc(
  "S1_regular",
  J = 30, rho_T = 0.4, rho_A = 0.4, 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = 0, K2 = 0, tau_T = 0, tau_A = 0, 
  NxT = 2000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = c(0, 0.2, 0.4, 0.6, 0.8))

S2_pleio1  <- expand_sc(
  "S2_pleio1",
  J = 30, rho_T = 0.4, rho_A = 0.4, 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = c(3, 6, 9), K2 = 0, tau_T = 0, tau_A = 0, 
  NxT = 2000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = c(0, 0.2, 0.4, 0.6, 0.8))

S2_pleio2  <- expand_sc(
  "S2_pleio2",
  J = 30, rho_T = 0.4, rho_A = 0.4, 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = c(3, 6, 9), K2 = 0, tau_T = 0.02, tau_A = 0.02, 
  NxT = 2000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = c(0, 0.2, 0.4, 0.6, 0.8))
S2_pleio3  <- expand_sc(
  "S2_pleio3",
  J = 30, rho_T = 0.4, rho_A = 0.4, 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = c(3, 6, 9), K2 = 0, tau_T = -0.02, tau_A = 0.02, 
  NxT = 2000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = c(0, 0.2, 0.4, 0.6, 0.8))

S2_pleio4  <- expand_sc(
  "S2_pleio4",
  J = 30, rho_T = c(0.2, 0.4, 0.6), rho_A = c(0.2, 0.4, 0.6), 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = c(3, 6, 9), K2 = 0, tau_T = 0, tau_A = 0, 
  NxT = 2000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = 0.6)


S3_weak  <- expand_sc(
  "S3_weak",
  J = 30, rho_T = 0.4, rho_A = 0.4, 
  p_causal = 1, h2e_T = 0.1, h2e_A = 0.1,
  K1 = c(3, 6, 9), K2 = 0, tau_T = 0, tau_A = 0, 
  NxT = 1000, NxA = 50000, h2y_T = 0.05, h2y_A = 0.05, 
  NyT = 5000, NyA = 50000,
  bT = c(0, 0.2), bA = c(0, 0.2), rho_b = c(0, 0.2, 0.4, 0.6, 0.8))


scene_tbl <- dplyr::bind_rows(
  S1_nopleio, S1_regular, S2_pleio1, S2_pleio2,S2_pleio3, S2_pleio4, S3_weak) |>
  dplyr::arrange(scenario, sub) |>
  dplyr::mutate(scen_id = sprintf("%s_%02d", scenario, dplyr::row_number())) |>
  dplyr::select(scen_id, dplyr::everything())
dir.create("01_results", showWarnings = FALSE)
data.table::fwrite(scene_tbl, "scene_tbl.csv")

plan(multisession, workers = 6)                
furrr_opt <- furrr::furrr_options(seed = TRUE)
#J = 30; rho_T = 0.2; rho_A = 0.2; p_causal = 1; h2e_T = 0.1; h2e_A = 0.1;
#K1 = 3; K2 = 0; tau_T = 0; tau_A = 0; NxT = 5000; NxA = 50000; h2y_T = 0.05; h2y_A = 0.05; 
#NyT = 5000; NyA = 50000; bT = 0.1; bA = 0.1; rho_b = 0.2; seed =202
#sim <- DataGeneration(J, rho_T, rho_A, p_causal,h2e_T,h2e_A,
#                 K1, K2, tau_T,tau_A,NxT,NxA,h2y_T,h2y_A,NyT,NyA,
#                 bT,bA,rho_b, seed)

scen_row <- scene_tbl[402, ]
n_rep = 1

rep_id = 1
param_list <- replicate(n_rep, scen_row, simplify = FALSE)
params = param_list[[1]]
base_seed = 20250708



run_one_rep <- function(rep_id, params, base_seed = 20250708) {
  sim <- with(as.list(params), {
    DataGeneration(J, rho_T, rho_A, p_causal, h2e_T, h2e_A,
                   K1, K2, tau_T, tau_A, NxT, NxA, h2y_T, h2y_A, NyT, NyA,
                   bT, bA, rho_b, seed = base_seed + rep_id)
  })
  
  ## --------- 基础一致性检查（避免长度/类型问题直接爆掉） ----------
  stopifnot(
    is.numeric(sim$D_margT$bxT), is.numeric(sim$D_margT$byT),
    is.numeric(sim$D_margT$sxT), is.numeric(sim$D_margT$syT),
    length(sim$D_margT$bxT) == length(sim$D_margT$byT),
    length(sim$D_margT$bxT) == length(sim$D_margT$sxT),
    length(sim$D_margT$bxT) == length(sim$D_margT$syT)
  )
  
  na_row <- function(method) {
    data.frame(theta = NA_real_, se = NA_real_, p = NA_real_,
               lci = NA_real_, uci = NA_real_, method = method,
               stringsAsFactors = FALSE)
  }
  mrinput <- MendelianRandomization::mr_input(
    bx = sim$D_margT$bxT, bxse = sim$D_margT$sxT,
    by = sim$D_margT$byT, byse = sim$D_margT$syT)
  K <-  length(sim$D_margT$bxT)
  ## --------- 各 MR 方法：先判断“最小可用 IV 数”，再 tryCatch ----------
  res_list <- list()
  
  # IVW（至少 2 个点更稳妥）
  res_list$IVW <- tryCatch({
    if (K >= 2) {
      fit <- MendelianRandomization::mr_ivw(mrinput)
      data.frame(theta = fit@Estimate, se = fit@StdError,
                 p = fit@Pvalue, lci = fit@CILower, uci = fit@CIUpper,
                 method = "MR-IVW")
    } else na_row("MR-IVW")
  }, error = function(e) na_row("MR-IVW"))
  
  # Egger（建议 ≥3，避免自由度问题）
  res_list$Egger <- tryCatch({
    if (K >= 3) {
      fit <- MendelianRandomization::mr_egger(mrinput)
      data.frame(theta = fit@Estimate, se = fit@StdError.Est,
                 p = fit@Pvalue.Est, lci = fit@CILower.Est, uci = fit@CIUpper.Est,
                 method = "MR-Egger")
    } else na_row("MR-Egger")
  }, error = function(e) na_row("MR-Egger"))
  
  # Median（至少 3 更稳）
  res_list$Median <- tryCatch({
    if (K >= 3) {
      fit <- MendelianRandomization::mr_median(mrinput)
      data.frame(theta = fit@Estimate, se = fit@StdError,
                 p = fit@Pvalue, lci = fit@CILower, uci = fit@CIUpper,
                 method = "MR-Median")
    } else na_row("MR-Median")
  }, error = function(e) na_row("MR-Median"))
  
  # Lasso（至少 3）
  res_list$Lasso <- tryCatch({
    if (K >= 3) {
      fit <- MendelianRandomization::mr_lasso(mrinput)
      data.frame(theta = fit@Estimate, se = fit@StdError,
                 p = fit@Pvalue, lci = fit@CILower, uci = fit@CIUpper,
                 method = "MR-Lasso")
    } else na_row("MR-Lasso")
  }, error = function(e) na_row("MR-Lasso"))
  
  ## --------- cisMR-cML：矩阵需正定，chol 可能失败，tryCatch ----------
  ciscMLres <- tryCatch({
    stick0 <<- sim$D_TEcisMR$betaY_T
    Sig_exp_inv <- chol2inv(chol(sim$D_TEcisMR$SigmaX_T))
    Sig_out_inv <- chol2inv(chol(sim$D_TEcisMR$SigmaY_T))
    ciscML <- cismr_cML(b_exp = sim$D_TEcisMR$betaX_T,
                        b_out = sim$D_TEcisMR$betaY_T,
                        Sig_exp_inv, Sig_out_inv,
                        n = sim$NxT)
    tibble::tibble(theta = ciscML$BIC_theta, se = ciscML$BIC_se,
                   p = ciscML$BIC_p, lci = NA_real_, uci = NA_real_,
                   method = "cisMR-cML")
  }, error = function(e) na_row("cisMR-cML"))
  res_list$ciscML <- ciscMLres
  
  
  cisMRHorseres <- tryCatch({
    D <- list(
      betaX_T  = sim$D_TEcisMR$betaX_T,betaY_T  = sim$D_TEcisMR$betaY_T,
      SigmaX_T = sim$D_TEcisMR$SigmaX_T,SigmaY_T = sim$D_TEcisMR$SigmaY_T,
      group = rep(0, length(sim$D_TEcisMR$betaX_T))  
    )
    set.seed(seed)
    cisMRHorse <- cis_mr_horse_jags_vx(D)
    sims_2  <- cisMRHorse$BUGSoutput$sims.list
    p_theta <- 2*min(mean(sims_2$theta > 0), mean(sims_2$theta < 0))
    
    tibble::tibble(
      theta = cisMRHorse$BUGSoutput$summary["theta", "mean"],se = cisMRHorse$BUGSoutput$summary["theta", "sd"],
      lci = cisMRHorse$BUGSoutput$summary["theta","2.5%"],uci = cisMRHorse$BUGSoutput$summary["theta","97.5%"],
      p = p_theta, method = "cisMR-Horse",
      deviance = cisMRHorse$BUGSoutput$summary["deviance","mean"],DIC = cisMRHorse$BUGSoutput$DIC,
      Rhat = cisMRHorse$BUGSoutput$summary["theta","Rhat"],n.eff = cisMRHorse$BUGSoutput$summary["theta","n.eff"]
    )
  }, error = function(e) na_row("cisMR-Horse"))
  res_list$cisMRHorseres <- cisMRHorseres
  

  
  ## --------- TEMR ----------
  res_list$TEMR <- tryCatch({
    rho <- matrix(c(1, sim$rho_theta, sim$rho_theta, 1), 2, 2)
    out <- TEMR::TEMR(betaXG = sim$D_TEMR$betaXG, betaYG = sim$D_TEMR$betaYG,
                      sebetaXG = sim$D_TEMR$sebetaXG, sebetaYG = sim$D_TEMR$sebetaYG,
                      rho = rho, meth = "CG")
    data.frame(theta = out[["resultall"]][[1]][["beta"]][["bbe1"]],
               se = NA_real_, lci = NA_real_, uci = NA_real_,
               p = out[["resultall"]][[1]][["pvalue"]],
               method = "TEMR")
  }, error = function(e) na_row("TEMR"))
  
  ## --------- TEMR-MLE ----------
  res_list$MLE <- tryCatch({
    out <- MLikelihood(betat1 = sim$D_MLE$betat1, betat2 = sim$D_MLE$betat2,
                       b2 = sim$D_MLE$b2, sigma_b1 = sim$D_MLE$sigma_b1,
                       sigma_b2 = sim$D_MLE$sigma_b2, rho_b = sim$D_MLE$rho_b,
                       gamma1 = sim$D_MLE$gamma1, gamma2 = sim$D_MLE$gamma2)
    data.frame(theta = out[1], se = NA_real_, lci = NA_real_, uci = NA_real_,
               p = out[2], method = "TEMR-MLE")
  }, error = function(e) na_row("TEMR-MLE"))
  
  ## --------- TEcisMR-Horse（JAGS 可能收敛/编译失败，兜底） ----------
  res_list$TEcisMR <- tryCatch({
    fit <- TEcisMR_Horse(
      betaX_T  = sim$D_TEcisMR$betaX_T, betaY_T  = sim$D_TEcisMR$betaY_T,
      SigmaX_T = sim$D_TEcisMR$SigmaX_T, SigmaY_T = sim$D_TEcisMR$SigmaY_T,
      betaX_A  = sim$D_TEcisMR$betaX_A, betaY_A  = sim$D_TEcisMR$betaY_A,
      SigmaX_A = sim$D_TEcisMR$SigmaX_A, SigmaY_A = sim$D_TEcisMR$SigmaY_A,
      RT = sim$D_TEcisMR$RT, RA = sim$D_TEcisMR$RA, rho_hat = sim$D_TEcisMR$rho_hat,
      chains = 3, n.adapt = 2000, n.burnin = 2000, n.iter = 6000,
      hs_type = "hs", corr_pleio = "none", shared_form = "vector", link_taus = "tied",
      slab_mode = "diff", slab_scale0 = 0.25, slab_scaleT = 0.20, slab_scaleA = 0.20,
      monitor_alphas = FALSE
    )
    sumry <- fit$jags_fit$BUGSoutput$summary
    sims  <- fit$jags_fit$BUGSoutput$sims.list
    p_thetaT <- 2*min(mean(sims$theta_T > 0), mean(sims$theta_T < 0))
    data.frame(
      theta = sumry["theta_T","mean"],
      se    = sumry["theta_T","sd"],
      lci   = sumry["theta_T","2.5%"],
      uci   = sumry["theta_T","97.5%"],
      p     = p_thetaT,
      method   = "TEcisMR-Horse",
      deviance = sumry["deviance","mean"],
      DIC      = fit$jags_fit$BUGSoutput$DIC,
      time2run = fit$jags_fit$BUGSoutput$time2run,
      Rhat     = sumry["theta_T","Rhat"],
      n.eff    = sumry["theta_T","n.eff"]
    )
  }, error = function(e) na_row("TEcisMR-Horse"))
  
  resAll <- dplyr::bind_rows(res_list$IVW, res_list$Egger, res_list$Median,
                             res_list$Lasso, res_list$ciscML, res_list$cisMRHorseres,
                             res_list$TEMR, res_list$MLE, res_list$TEcisMR) %>%
    dplyr::mutate(
      F_A = sim$F_meanA, F_T = sim$F_meanT,
      rep_id = rep_id,
      scen_id = params$scen_id %||% NA_character_,
      scenario = params$scenario %||% NA_character_
    )
  return(resAll)
}

run_one_scen <- function(scen_row,
                         n_rep,
                         base_seed = 20250708,
                         out_root  = "01_results") {
  
  scen_row <- tibble::as_tibble(scen_row)
  stopifnot(nrow(scen_row) == 1L)
  
  scen_id <- scen_row$scen_id %||% sprintf("scen%03d", sample.int(999, 1))
  
  
  param_list <- replicate(n_rep, scen_row, simplify = FALSE)
  
  results_tbl <- furrr::future_map2_dfr(
    .x = seq_len(n_rep),
    .y = param_list,
    .f = function(.x, .y) run_one_rep(rep_id = .x, params = .y, base_seed = base_seed),
    .options = furrr_opt
  )
  
  calc_metrics <- function(res, true_theta) {
    res %>%
      dplyr::group_by(method) %>%
      dplyr::summarise(
        N_effect = sum(!is.na(theta)),
        Emean    = mean(theta, na.rm = TRUE),
        Bias     = mean(theta - true_theta, na.rm = TRUE),
        MSE      = mean((theta - true_theta)^2, na.rm = TRUE),
        Coverage = mean((lci <= true_theta) & (uci >= true_theta), na.rm = TRUE),
        Avg_SE   = mean(se, na.rm = TRUE),
        Emp_SE   = stats::sd(theta, na.rm = TRUE),
        Power1    = mean(stats::pnorm(-abs(theta / se)) * 2 < 0.05, na.rm = TRUE),
        Power2   = mean(p < 0.05, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  
  metrics_tbl0 <- calc_metrics(results_tbl, true_theta = scen_row$bT)
  metrics_tbl <- metrics_tbl0 %>%
    mutate(Power = ifelse(is.na(Power1), Power2, Power1))
  out_dir <- file.path(out_root, scen_id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  data.table::fwrite(results_tbl, file = file.path(out_dir, sprintf("%s_allReps.csv", scen_id)))
  data.table::fwrite(metrics_tbl, file = file.path(out_dir, sprintf("%s_index.csv",   scen_id)))
  
  message(sprintf("[%s] %s 完成：%d 次重复 → %s ; %s",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scen_id, n_rep,
                  file.path(out_dir, sprintf("%s_allReps.csv", scen_id)),
                  file.path(out_dir, sprintf("%s_index.csv",   scen_id))))
  invisible(list(results = results_tbl, metrics = metrics_tbl))
}

## ===== 主控：数组作业跑单场景 =====
n_scen     <- nrow(scene_tbl)
n_rep_each <- 50L
out_root   <- "01_results"


scen_results <- vector("list", n_scen)   
seq_len(n_scen)
progressr::with_progress({                 
  pb <- progressr::progressor(steps = n_scen)   
  
  scen_results <- vector("list", n_scen)
  for (i in 3:4) {
    pb(sprintf("场景 %d / %d", i, n_scen))
    
    scen_results[[i]] <- run_one_scen(
      scen_row = scene_tbl[i, ],
      n_rep    = n_rep_each,
      out_root = out_root
    )
  }
})






message(sprintf("n_scen=%d, scen_i=%s, ncores=%d",
                n_scen, ifelse(is.na(scen_i), "ALL", as.character(scen_i)), ncores))

if (!is.na(scen_i)) {
  if (scen_i < 1 || scen_i > n_scen) {
    message(sprintf("索引 %s 超出范围 [1, %d]，不执行。", as.character(scen_i), n_scen))
    quit(save = "no", status = 0)
  }
  run_one_scen(scene_tbl[scen_i, ], n_rep = n_rep_each, out_root = out_root)
} else {
  for (i in seq_len(n_scen)) {
    run_one_scen(scene_tbl[i, ], n_rep = n_rep_each, out_root = out_root)
  }
}


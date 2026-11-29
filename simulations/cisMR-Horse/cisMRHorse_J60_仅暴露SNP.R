#!/usr/bin/env Rscript

## ===== 基本设置 =====
rm(list = ls()); gc()

args   <- commandArgs(trailingOnly = TRUE)

## 场景索引：命令行优先，其次 Torque 环境变量 PBS_ARRAYID（兼容 PBS_ARRAY_INDEX）
scen_i <- if (length(args) >= 1 && nzchar(args[1]) && args[1] != "NA") as.integer(args[1]) else NA_integer_
arr1   <- suppressWarnings(as.integer(Sys.getenv("PBS_ARRAYID", "")))
arr2   <- suppressWarnings(as.integer(Sys.getenv("PBS_ARRAY_INDEX", "")))
if (is.na(scen_i) && !is.na(arr1)) scen_i <- arr1
if (is.na(scen_i) && !is.na(arr2)) scen_i <- arr2

## 并行核数：命令行 > PBS_NP > 默认 4
ncores <- if (length(args) >= 2 && nzchar(args[2])) as.integer(args[2]) else NA_integer_
if (is.na(ncores)) ncores <- as.integer(Sys.getenv("PBS_NP", unset = "4"))

## 固定 BLAS/OpenMP 线程，避免与 furrr 争抢
Sys.setenv(OMP_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1",
           OPENBLAS_NUM_THREADS = "1")

## 工作目录：PBS 提交目录优先
setwd(Sys.getenv("PBS_O_WORKDIR", getwd()))

## ===== 依赖（conda 环境已安装）=====
suppressPackageStartupMessages({
  library(tidyverse)
  library(furrr)
  library(progressr)
  library(R2jags)
  library(rlang)                  
  library(data.table) 
  library(MAPLE)
  library(MendelianRandomization)
  library(MR.LDP)
  library(MR.Corr2)
  library(MRAID)
  #library(MR.CUE)
})

source("./载入函数/cis_mr_horse_jags_norho_0205.R")
source("./载入函数/mr_horse.R") 
source("./载入函数/数据生成函数.R")     

## ===== 场景设置（与你提供的一致）=====
expand_sc <- function(label, ...){ 
  crossing(...) %>% 
    mutate(scenario = label, .before = 1) %>% 
    tidyr::uncount(1, .id = "sub")
}

sc2 <- expand_sc("Base2",
                 rho = c(0.2, 0.4, 0.6, 0.8), K1 = c(0, 3, 6), gamma = c(0, 0.2),
                 J = 60, K2 = c(6, 12), tau = 0, h2e = 0.05, h2y = 0.05,
                 N1 = 30000, N2 = 50000, p_causal = 0.5)
sc3 <- expand_sc("Base2",
                 rho = c(0.2, 0.4, 0.6, 0.8), K1 = c(0, 3, 6), gamma = c(0, 0.2),
                 J = 60, K2 = c(18), tau = 0, h2e = 0.05, h2y = 0.05,
                 N1 = 30000, N2 = 50000, p_causal = 0.5)
sc4 <- expand_sc("Base2",
                 rho = c(0.2, 0.4, 0.6, 0.8), K1 = c(12, 18), gamma = c(0, 0.2),
                 J = 60, K2 = c(6, 12, 18), tau = 0, h2e = 0.05, h2y = 0.05,
                 N1 = 30000, N2 = 50000, p_causal = 0.5)

scen_tbl <- bind_rows(sc2, sc3, sc4) %>% 
  mutate(scen_id = sprintf("%s_%02d", scenario, row_number())) %>% 
  dplyr::select(scen_id, everything())

fwrite(scen_tbl, file = "scene_tbl_J60_X_0209.csv")
dir.create("03_results_J60_仅暴露相关SNP", showWarnings = FALSE)


## ===== 并行与子程序 =====
plan(multisession, workers = ncores)         
furrr_opt <- furrr::furrr_options(seed = TRUE)   

run_one_rep <- function(rep_id, params, base_seed = 2026){
  with(as.list(params), {
    
    s <- LDA_Egger_simulation(
      seed = base_seed + rep_id, h2e = h2e, h2y = h2y,
      gamma = gamma, N1 = N1, N2 = N2, rho = rho,
      J = J, K1 = K1, K2 = K2, tau = tau, p_causal = p_causal
    )
    exp_IV <- s$exp_IV 
    subset_by_idx <- function(x, idx) {
      if (is.matrix(x) && nrow(x) == ncol(x) && nrow(x) > 1) {
        if (max(idx) <= nrow(x)) {
          return(x[idx, idx, drop = FALSE]) 
        }
      }
      if (NROW(x) >= max(idx)) {
        return(x[idx])
      }
      return(x)
    }
    s_sub <- lapply(s, subset_by_idx, idx = exp_IV)
    
    s <- s_sub
    ## ---- 条件效应 ----
    R_inv <- chol2inv(chol(s$LD_mat))
    b_exp <- as.numeric(R_inv %*% s$betax) 
    b_out <- as.numeric(R_inv %*% s$betay)
    se_exp <- s$sdx
    se_out <- s$sdy
    
    Sig_exp <- R_inv %*% (s$LD_mat * tcrossprod(se_exp)) %*% R_inv
    Sig_out <- R_inv %*% (s$LD_mat * tcrossprod(se_out)) %*% R_inv
    Sig_exp_inv <- chol2inv(chol(Sig_exp))
    Sig_out_inv <- chol2inv(chol(Sig_out))
    
    stick0 <<- b_out                         
    
    ## ---- 方法估计 ----
    g <- rep(0, length(exp_IV))  
    D <- list(betaX = b_exp, betaY = b_out,
              SigmaX = Sig_exp, SigmaY = Sig_out,
              group  = g)
    # cisMR-cML 
    d_c <- safe_exec({
      ciscML <- cismr_cML(b_exp, b_out,
                          Sig_exp_inv, Sig_out_inv, n = N1)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "cisMR-cML",
        theta   = ciscML$BIC_theta,
        se      = ciscML$BIC_se,
        p       = ciscML$BIC_p
      )
    }, "cisMR-cML", scen_id, rep_id)
    ## 3.2 cisMR‑Horse 
    d_h <- safe_exec({
      #fit <- cis_mr_horse_jags_A_rho(D)
      fit <- cis_mr_horse_jags(D)
      sims <- as.vector(fit$BUGSoutput$sims.list$theta)
      p_mcmc <- 2 * min(mean(sims < 0), mean(sims > 0))
      min_p <- 1 / length(sims)
      p_final <- max(p_mcmc, min_p)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "cisMR-Horse",
        theta   = fit$BUGSoutput$summary["theta", "mean"],
        se      = fit$BUGSoutput$summary["theta", "sd"],
        p       = p_final,
        Rhat    = fit$BUGSoutput$summary["theta", "Rhat"],
        n_eff   = fit$BUGSoutput$summary["theta", "n.eff"]
      )
    }, "cisMR-Horse", scen_id, rep_id)
    
    
    ## LDA.Egger
    d_lda <- safe_exec({
      LDAegger_res = LDA.MREgger(X=b_exp,Y=b_out,W=Sig_out_inv)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "LEgger",
        theta   = LDAegger_res[2,1],
        se      = sqrt(LDAegger_res[2,2]),
        p       = LDAegger_res[2,4]
      )
    }, "LEgger", scen_id, rep_id)
    
    # MAPLE
    #load the z-score
    zscorex = as.vector(s$betax/s$sdx)
    zscorey = as.vector(s$betay/s$sdy)
    Sigmaxin = as.matrix(s$LD_mat)
    Sigmayin = as.matrix(s$LD_mat)
    #load the nuisance error parameter
    d_m <- safe_exec({
      mapleres <- MAPLE(Zscore_1 = zscorex, Zscore_2 = zscorey, 
                        Sigma1in = Sigmaxin, Sigma2in = Sigmayin, 
                        samplen1 = N1, samplen2 = N2, t1 = 1, t2 = 1, t12 = 0)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MAPLE",
        theta   = mapleres$causal_effect,
        se      = mapleres$cause.se,
        p       = mapleres$causal_pvalue
      )
    }, "MAPLE", scen_id, rep_id)
    
    
    ###GIVW
    R = as.matrix(s$LD_mat)
    mrinput = mr_input(bx=as.vector(s$betax), bxse=as.vector(s$sdx), 
                       by=as.vector(s$betay), byse=as.vector(s$sdy), correlation=R)
    d_givw <- safe_exec({
      ivw_res <- mr_ivw(mrinput, correl = TRUE)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "GIVW",
        theta   = ivw_res@Estimate,
        se      = ivw_res@StdError,
        p       = ivw_res@Pvalue
      )
    }, "GIVW", scen_id, rep_id)
    
    ###GEgger
    R = as.matrix(s$LD_mat)
    mrinput = mr_input(bx=as.vector(s$betax), bxse=as.vector(s$sdx), 
                       by=as.vector(s$betay), byse=as.vector(s$sdy), correlation=R)
    d_gegger <- safe_exec({
      egger_res <- mr_egger(mrinput, correl = TRUE)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "GEgger",
        theta   = egger_res@Estimate,
        se      = egger_res@StdError.Est,
        p       = egger_res@Pvalue.Est
      )
    }, "GEgger", scen_id, rep_id)
    
    ### MRLDP ###
    R = as.matrix(s$LD_mat)
    
    d_mrlp <- safe_exec({
      pxres = MRLDP_SimPXvb(s$betax, s$betay, s$sdx, s$sdy, 
                            rep(0.01, length(s$betax)), rep(0.01, length(s$betax)), 
                            0, 0.01, 0.01, R,
                            constr = 0, 1e-7, 10000, model = 2)
      pxres0 = MRLDP_SimPXvb(s$betax, s$betay, s$sdx, s$sdy,
                             rep(0.01, length(s$betax)), rep(0.01, length(s$betax)), 
                             0, 0.01, 0.01, R,
                             constr = 1, 1e-7, 10000, model = 2)
      tstat = 2 * (pxres$tstat - pxres0$tstat)
      mrlp_pval = pchisq(tstat, 1, lower.tail = FALSE)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MRLDP",
        theta   = pxres$beta0,
        se      = NA_real_,  
        p       = mrlp_pval
      )
    }, "MRLDP", scen_id, rep_id)
    
    ### MRCORR2 ###
    opt = list(agm = 0.001, bgm = 0.001, aal = 0.001, bal = 0.001,
               a = 1, b = 1, maxIter = 4000, thin = 10, burnin = 1000)
    
    R = as.matrix(s$LD_mat)
    
    block_inf  <- cbind(
      seq(1, length(s$betax), length(s$betax)),
      seq(length(s$betax), length(s$betax), length(s$betax))
    )
    block_inf1 <- block_inf - 1
    
    d_mrcorr2 <- safe_exec({
      mrcorr = MRCorr2Sim(s$betax, s$betay, s$sdx, s$sdy, R, block_inf1, 1, opt)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MRCORR2",
        theta   = mean(mrcorr$Beta0res),
        se      = sd(mrcorr$Beta0res),
        p       = 2 * (1 - pnorm(abs(mean(mrcorr$Beta0res) / sd(mrcorr$Beta0res))))
      )
    }, "MRCORR2", scen_id, rep_id)
    
    ### MRCUE ###
    # R = as.matrix(s$LD_mat)
    # 
    # d_mrcue <- safe_exec({
    #   mrcue = MRCUESim(s$betax, s$betay, s$sdx, s$sdy, 0, R, block_inf1, 1)
    #   tibble(
    #     scen_id = scen_id, rep = rep_id, method = "MRCUE",
    #     theta   = mrcue$beta.hat,
    #     se      = mrcue$beta.se,
    #     p       = mrcue$beta.p.value
    #   )
    # }, "MRCUE", scen_id, rep_id)
    
    ### MRAID ###
    Zscore_1 = s$betax / s$sdx
    Zscore_2 = s$betay / s$sdy
    Sigma1sin = Sigma2sin = as.matrix(s$LD_mat)
    
    d_mraid <- safe_exec({
      mraid <- MRAID(Zscore_1, Zscore_2, Sigma1sin, Sigma2sin, 
                     N1, N2,  
                     Gibbsnumber = 1000, burninproportion = 0.2,
                     pi_beta_shape = 0.5, pi_beta_scale = 4.5,
                     pi_c_shape = 0.5, pi_c_scale = 9.5,
                     pi_1_shape = 0.5, pi_1_scale = 1.5,
                     pi_0_shape = 0.05, pi_0_scale = 9.95)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MRAID",
        theta   = mraid$causal_effect,
        se      = NA_real_,  
        p       = mraid$causal_pvalue
      )
    }, "MRAID", scen_id, rep_id)
    
    ###IVW-IND
    ## LD prune
    cor_matrix = (abs(R)^2 < 0.01)^2
    colnames(cor_matrix) = 1:ncol(cor_matrix)
    cor_matrix = cor_matrix + diag(1,ncol(cor_matrix))
    i = 1
    while(i < nrow(cor_matrix) )
    {
      ind = which(cor_matrix[i,] == 1)
      cor_matrix = cor_matrix[ind,ind,drop=FALSE]
      i = i + 1
    }
    cor_name = colnames(cor_matrix)
    indep_IV0 = as.numeric(cor_name)
    if(length(indep_IV0) < 1){
      pz <- abs(s$betax/s$sdx)
      indep_IV <- which.max(pz)
    } else {
      indep_IV = indep_IV0
    }
    
    ##mr_horse
    D_horse <- data.frame(
      betaY = as.vector(s$betay[indep_IV]),
      betaYse = as.vector(s$sdy[indep_IV]),
      betaX = as.vector(s$betax[indep_IV]),
      betaXse = as.vector(s$sdx[indep_IV])
    )
    mrinput_indep = mr_input(bx=as.vector(s$betax[indep_IV]), bxse=as.vector(s$sdx[indep_IV]), 
                             by=as.vector(s$betay[indep_IV]), byse=as.vector(s$sdy[indep_IV]))
    d_mrhorse <- safe_exec({
      horse_res = mr_horse(D_horse)
      sims <- horse_res$MR_Coda[[1]][,2]
      p_mcmc <- 2 * min(mean(sims < 0), mean(sims > 0))
      min_p <- 1 / length(sims)
      p_final <- max(p_mcmc, min_p)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MR-Horse",
        theta   = horse_res$MR_Estimate$Estimate,
        se      = horse_res$MR_Estimate$SD,
        p       = p_final,
        Rhat = horse_res$MR_Estimate$Rhat
      )
    }, "MR-Horse", scen_id, rep_id)
    
    ##3.5 IVW‑IND 
    d_ivw <- safe_exec({
      ivwIND_res = mr_ivw(mrinput_indep)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "IVW",
        theta   = ivwIND_res@Estimate,
        se      = ivwIND_res@StdError,
        p       = ivwIND_res@Pvalue
      )
    }, "IVW", scen_id, rep_id)
    
    
    
    ###MR-median
    d_median <- safe_exec({
      median_res = mr_median(mrinput_indep) 
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MR-Median",
        theta   = median_res@Estimate,
        se      = median_res@StdError,
        p       = median_res@Pvalue
      )
    }, "MR-Median", scen_id, rep_id)
    
    ####MR-Egger
    d_egger <- safe_exec({
      e_res = mr_egger(mrinput_indep) 
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MR-Egger",
        theta = e_res@Estimate,
        se    = e_res@StdError.Est,
        p     = e_res@Pvalue.Est
      )
    }, "MR-Egger", scen_id, rep_id)
    ####mr.wald
    top_iv <- s$top_iv
    d_top <- safe_exec({
      wald_res = TwoSampleMR::mr_wald_ratio(b_exp=as.vector(s$betax[top_iv]), se_exp=as.vector(s$sdx[top_iv]), 
                                            b_out=as.vector(s$betay[top_iv]), se_out=as.vector(s$sdy[top_iv]))
      tibble(
        scen_id = scen_id, rep = rep_id, method = "Wald Ratio",
        theta   = wald_res$b,
        se      = wald_res$se,
        p       = wald_res$pval
      )
    }, "Wald Ratio", scen_id, rep_id)
    
    bind_rows(d_c, d_h, d_mrhorse, d_m, d_givw, d_ivw, d_median, d_lda, d_gegger, d_top, d_egger,
              d_mraid,d_mrlp,d_mrcorr2)
  })
}


run_one_scen <- function(scen_row,
                         n_rep,
                         base_seed = 2026,
                         out_root  = "03_results_J60_仅暴露相关SNP") {
  
  scen_row <- as_tibble(scen_row)
  stopifnot(nrow(scen_row) == 1L)
  
  scen_id <- scen_row$scen_id %||%
    sprintf("scen%03d", sample.int(999, 1))
  
  ## 并行重复
  param_list <- replicate(n_rep, scen_row, simplify = FALSE)
  results_tbl <- progressr::with_progress({
    future_map2_dfr(
      .x = seq_len(n_rep),
      .y = param_list,
      .f = run_one_rep,
      .options = furrr_options(seed = TRUE)
    )
  })
  
  ## 指标
  calc_metrics <- function(res, true_theta) {
    res %>% 
      group_by(method) %>% 
      summarise(
        N_effect = sum(!is.na(theta)),
        Emean    = mean(theta, na.rm = TRUE),
        Bias     = mean(theta - true_theta, na.rm = TRUE),
        MSE      = mean((theta - true_theta)^2, na.rm = TRUE),
        Coverage = mean(
          (theta - 1.96 * se <= true_theta) &
            (theta + 1.96 * se >= true_theta),
          na.rm = TRUE
        ),
        Avg_SE   = mean(se, na.rm = TRUE),
        Emp_SE   = sd(theta, na.rm = TRUE),
        Power1    = mean(
          pnorm(-abs(theta / se)) * 2 < 0.05,
          na.rm = TRUE
        ),
        Power2    = mean(
          p <= 0.05,
          na.rm = TRUE
        ),
        
        .groups = "drop"
      )
  }
  metrics_tbl <- calc_metrics(results_tbl, true_theta = scen_row$gamma)
  
  ## 写文件
  out_dir <- file.path(out_root, scen_id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  fwrite(results_tbl, file = file.path(out_dir, sprintf("%s_allReps.csv", scen_id)))
  fwrite(metrics_tbl, file = file.path(out_dir, sprintf("%s_index.csv",   scen_id)))
  
  ## 信息
  message(sprintf(
    "[%s] %s 完成：%d 重复 → %s, %s",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scen_id, n_rep,
    file.path(out_dir, sprintf("%s_allReps.csv", scen_id)),
    file.path(out_dir, sprintf("%s_index.csv",   scen_id))
  ))
  
  invisible(list(results = results_tbl, metrics = metrics_tbl))
}

## ===== 主控：数组作业跑单场景 =====
n_scen     <- nrow(scen_tbl) 
n_rep_each <- 500L
out_root   <- "03_results_J60_仅暴露相关SNP"

message(sprintf("n_scen=%d, scen_i=%s, ncores=%d",
                n_scen, ifelse(is.na(scen_i), "ALL", as.character(scen_i)), ncores))

if (!is.na(scen_i)) {
  if (scen_i < 1 || scen_i > n_scen) {
    message(sprintf("索引 %s 超出范围 [1, %d]，不执行。", as.character(scen_i), n_scen))
    quit(save = "no", status = 0)
  }
  run_one_scen(scen_tbl[scen_i, ], n_rep = n_rep_each, out_root = out_root)
} else {
  for (i in seq_len(n_scen)) {
    run_one_scen(scen_tbl[i, ], n_rep = n_rep_each, out_root = out_root)
  }
}

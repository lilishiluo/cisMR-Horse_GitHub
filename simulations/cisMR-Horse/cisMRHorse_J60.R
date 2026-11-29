rm(list = ls())
gc()
#library(devtools)
#install_github("yuanzhongshang/MAPLE")
#devtools::install_local("yuanzhongshang-MAPLE-eeb1bb9.tar.gz")
set.seed(20250704) 

library(tidyverse)
library(furrr)
library(progressr)
library(R2jags)
library(rlang)                  
library(data.table) 
library(MAPLE)
library(MendelianRandomization)

# Project-specific setwd() removed for public repository.
source("./code/载入函数/cisMR-Horse_jags_V2_VX.R")
source("./code/载入函数/cis_mr_horse_jags_tau0.R")
source("./code/载入函数/mr_horse.R") 
source("./code/载入函数/数据生成函数.R")               # 含 LDA_Egger_simulation()

plan(multisession, workers = parallel::detectCores() - 1)
handlers(global = TRUE)
handlers("txtprogressbar")

######模拟场景
## （一）基础场景：评估无效IV、LD强度、非平衡多效性、引入仅与结局相关SNP
#### 场景1： J=60, rho={0.2, 0.4, 0.6, 0.8}, N1 = 50000, K1{0, 6, 12, 18}, K2 = 0, tau=0, h2e=0.05, h2y=0.05, gamma{0, 0.2}, p_causal=1
#### 场景2： J=60, rho={0.2, 0.4, 0.6, 0.8}, N1 = 50000, K1{0, 3, 6}, K2{6, 12}, tau=0, h2e=0.05, h2y=0.05, gamma{0, 0.2}, p_causal=0.5
#### 场景3： J=60, rho=0.4, N1 = 20000, K1={2, 4, 6}, K2 = 0, tau=0.1, h2e=0.05, h2y{0.05, 0.15}, gamma{0, 0.2}, p_causal=1

## （二）弱工具变量场景：由测量精度（样本量）、遗传效应（遗传力）降低引起的弱IV
#### 场景4: J=60, rho=0.4, K1=0, N1{500, 1000, 5000}, K2 = 0, tau=0, h2e=0.05, h2y=0.05, gamma{0, 0.2}, p_causal=1
#### 场景5: J=60, rho=0.4, K1=0, h2e{0.005, 0.01}, K2 = 0, tau=0, h2y=0.05, gamma{0, 0.2}, p_causal=1
#### 场景6: J=60, rho=0.4, K1={6, 12, 18}, h2e{0.005, 0.01}, K2 = 0, tau={0,0.1}, h2y=0.05, gamma{0, 0.2}, p_causal=1

## ============================================================
## 1. 生成场景参数表
## ============================================================
expand_sc <- function(label, ...){ 
  crossing(...) %>% 
    mutate(scenario = label, .before = 1) %>% 
    tidyr::uncount(1, .id = "sub")
}
sc1 <- expand_sc("Base1",
                 rho = c(0.2, 0.4, 0.6, 0.8), K1 = c(0, 6, 12, 18), gamma = c(0, 0.2),
                 J = 60, K2 = 0, tau = 0, h2e = 0.05, h2y = 0.05,
                 N1 = 50000, N2 = 50000, p_causal = 1)
sc2 <- expand_sc("Base2",
                 rho = c(0.2, 0.4, 0.6, 0.8), K1 = c(0,3,6), gamma = c(0, 0.2),
                 J = 60, K2 = c(6, 12), tau = 0, h2e = 0.05, h2y = 0.05,
                 N1 = 50000, N2 = 50000, p_causal = 0.5)

###非平衡多效性
sc3 <- expand_sc("Base3",
                 rho = c(0.2, 0.4, 0.6, 0.8), K1 = c(6, 12, 18), K2 = 0, tau = 0.1,
                 h2e = 0.05, h2y = c(0.05, 0.15), gamma = c(0, 0.2),
                 J = 60, N1 = 50000, N2 = 50000, p_causal = 1)

####弱工具变量场景
sc4 <- expand_sc("Weak_IV_h2",
                 h2e = c(0.005, 0.01), gamma = c(0, 0.2),
                 J = 60, rho = 0.4, K1 = 0, K2 = 0, tau = 0,
                 h2y = 0.05, N1 = 50000, N2 = 50000, p_causal = 1)


sc5 <- expand_sc("Weak_IV_h2_p",
                 h2e = c(0.005, 0.01), gamma = c(0, 0.2),
                 J = 60, rho = 0.4, K1 = c(6, 12, 18), K2 = 0, tau = c(0, 0.1),
                 h2y = c(0.05, 0.15), N1 = 50000, N2 = 50000, p_causal = 1)



scen_tbl <- bind_rows(sc1, sc2, sc3, sc4, sc5) %>% 
  mutate(scen_id = sprintf("%s_%02d", scenario, row_number())) %>% 
  dplyr::select(scen_id, everything())

fwrite(scen_tbl, file = "scene_tbl_J60.csv")

#s <- LDA_Egger_simulation(
#  seed = 10, h2e = 0.01, h2y = 0.05,
#  gamma = 0.2, N1 = 50000, N2 = 50000, rho = 0.6,
#  J = 60, K1 = 0, K2 = 0, tau = 0, p_causal = 1
#)

## ============================================================
## 2. 单次重复函数
## ============================================================
run_one_rep <- function(rep_id, params, base_seed = 2026){
  with(as.list(params), {
    
    s <- LDA_Egger_simulation(
      seed = base_seed + rep_id, h2e = h2e, h2y = h2y,
      gamma = gamma, N1 = N1, N2 = N2, rho = rho,
      J = J, K1 = K1, K2 = K2, tau = tau, p_causal = p_causal
    )
    
    ## ---- 条件效应 ----
    R_inv <- chol2inv(chol(s$LD_mat))
    b_exp <- as.numeric(R_inv %*% s$betax)          # ★ 转向量
    b_out <- as.numeric(R_inv %*% s$betay)
    se_exp <- s$sdx
    se_out <- s$sdy
    
    Sig_exp <- R_inv %*% (s$LD_mat * tcrossprod(se_exp)) %*% R_inv
    Sig_out <- R_inv %*% (s$LD_mat * tcrossprod(se_out)) %*% R_inv
    Sig_exp_inv <- chol2inv(chol(Sig_exp))
    Sig_out_inv <- chol2inv(chol(Sig_out))
    
    stick0 <<- b_out                         
    
    ## ---- 方法估计 ----
    g <- rep(1, J);  g[s$exp_IV] <- 0
    D <- list(betaX = b_exp, betaY = b_out,
              SigmaX = Sig_exp, SigmaY = Sig_out,
              group  = g)
    # cisMR-cML 
    d_c <- safe_exec({
      ciscML <- cismr_cML(b_exp, b_out,
                          Sig_exp_inv, Sig_out_inv, n = 20000)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "cisMR-cML",
        theta   = ciscML$BIC_theta,
        se      = ciscML$BIC_se,
        p       = ciscML$BIC_p
      )
    }, "cisMR-cML", scen_id, rep_id)
    ## 3.2 cisMR‑Horse 
    d_h <- safe_exec({
      fit <- cis_mr_horse_jags_vx(D)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "cisMR-Horse",
        theta   = fit$BUGSoutput$summary["theta", "mean"],
        se      = fit$BUGSoutput$summary["theta", "sd"],
        p       = NA_real_
      )
    }, "cisMR-Horse", scen_id, rep_id)
    #d_h2 <- safe_exec({
    #  fit <- cis_mr_horse_jags_tau0(D)
    #  tibble(
    #    scen_id = scen_id, rep = rep_id, method = "cisMR-Horse-tau0",
    #    theta   = fit$BUGSoutput$summary["theta", "mean"],
    #    se      = fit$BUGSoutput$summary["theta", "sd"],
    #    p       = NA_real_
    #  )
    #}, "cisMR-Horse-tau0", scen_id, rep_id)
    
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
    indep_IV = as.numeric(cor_name)
    ##mr_horse
    D_horse <- data.frame(
      betaY = as.vector(s$betay[indep_IV]),
      betaYse = as.vector(s$sdy[indep_IV]),
      betaX = as.vector(s$betax[indep_IV]),
      betaXse = as.vector(s$sdx[indep_IV])
    )
    d_mrhorse <- safe_exec({
      horse_res = mr_horse(D_horse)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MR-Horse",
        theta   = horse_res$MR_Estimate$Estimate,
        se      = horse_res$MR_Estimate$SD,
        p       = NA_real_
      )
    }, "MR-Horse", scen_id, rep_id)
    
    ##3.5 IVW‑IND 
    mrinput_indep = mr_input(bx=as.vector(s$betax[indep_IV]), bxse=as.vector(s$sdx[indep_IV]), 
                             by=as.vector(s$betay[indep_IV]), byse=as.vector(s$sdy[indep_IV]))
    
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
    
    bind_rows(d_c, d_h, d_mrhorse, d_m, d_givw, d_ivw, d_median)
  })
}

## ============================================================
## 3. 单场景封装
## ============================================================
run_one_scen <- function(scen_row,
                         n_rep     = 500,
                         base_seed = 2026,
                         out_root  = "02_results"){
  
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
        N_effect = sum(!is.na(theta) & !is.na(se)),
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

## ============================================================
## 4. 顺序遍历所有场景（内层并行）
## ============================================================
n_scen     <- nrow(scen_tbl)
n_rep_each <- 500
out_root   <- "02_results"

scen_results <- vector("list", n_scen)   

seq_len(n_scen)
progressr::with_progress({                 
  pb <- progressr::progressor(steps = n_scen)   
  
  scen_results <- vector("list", n_scen)
  for (i in 23:122) {
    pb(sprintf("场景 %d / %d", i, n_scen))
    
    scen_results[[i]] <- run_one_scen(
      scen_row = scen_tbl[i, ],
      n_rep    = n_rep_each,
      out_root = out_root
    )
  }
})




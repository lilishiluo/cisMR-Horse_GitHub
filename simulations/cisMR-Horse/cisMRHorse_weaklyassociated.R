rm(list = ls())
gc()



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
library(MR.CUE)


# Project-specific setwd() removed for public repository.
source("./code/载入函数/数据生成函数.R")          


plan(multisession, workers = parallel::detectCores() - 1)
handlers(global = TRUE)
handlers("txtprogressbar")

######特殊场景：ly_weakly_associated_lx
## （一）基础场景：评估无效IV、LD强度、非平衡多效性、引入仅与结局相关SNP

#### 场景1： rho={0.2, 0.4, 0.6, 0.8}, rhoxy{0, 0.1, 0.2}, N1 = 20000, K1={10, 30, 60}, K2 = 10, tau=0, h2e=0.05, h2y=0.05, gamma{0, 0.2}, p_causal=1
#### 场景2： rho={0.2, 0.4, 0.6}, rhoxy{0, 0.1}, N1 = 50000, K1=30, K2 = 30, tau=0, h2e=0.05, h2y=0.05, gamma{0, 0.2}, p_causal=1

## ============================================================
## 1. 生成场景参数表
## ============================================================
expand_sc <- function(label, ...){ 
  crossing(...) %>% 
    mutate(scenario = label, .before = 1) %>% 
    tidyr::uncount(1, .id = "sub")
}
sc1 <- expand_sc("Weaklyassociated",
                 rho = c(0.2, 0.6), rhoxy = c(0, 0.1), K1 = c(30, 60), gamma = c(0, 0.2),
                 K2 = 20, tau = 0, h2e = 0.05, h2y = 0.05,
                 N1 = 20000, N2 = 50000, p_causal = 1)

scen_tbl <- bind_rows(sc1) %>% 
  mutate(scen_id = sprintf("%s_%02d", scenario, row_number())) %>% 
  dplyr::select(scen_id, everything())

fwrite(scen_tbl, file = "scene_tbl_weaklyassociated.csv")


dir.create("03_results_weaklyassociated_mrcue", showWarnings = FALSE)

## ===== 并行与子程序 =====

furrr_opt <- furrr::furrr_options(seed = TRUE)   

# 1) 把对称矩阵强制修成 SPD（特征值截断）
spdify <- function(M, eps = 1e-8, as_cor = FALSE) {
  M <- (M + t(M)) / 2
  eg <- eigen(M, symmetric = TRUE)
  
  vals <- eg$values
  vals[!is.finite(vals)] <- eps
  vals[vals < eps] <- eps
  
  M2 <- eg$vectors %*% (vals * t(eg$vectors))  # V diag(vals) V'
  M2 <- (M2 + t(M2)) / 2
  
  if (as_cor) {
    d <- sqrt(pmax(diag(M2), eps))
    M2 <- M2 / (d %o% d)
    diag(M2) <- 1
    M2 <- (M2 + t(M2)) / 2
  }
  M2
}

# 2) 稳健 chol
chol_spd <- function(M, eps = 1e-8, as_cor = FALSE) {
  chol(spdify(M, eps = eps, as_cor = as_cor))
}

# 3) 稳健逆
inv_spd <- function(M, eps = 1e-8, as_cor = FALSE) {
  chol2inv(chol_spd(M, eps = eps, as_cor = as_cor))
}

# 4) 不改数据生成函数：失败就换 seed 重试
safe_sim <- function(seed, ..., max_try = 50) {
  for (k in 0:(max_try - 1)) {
    out <- try(ly_weakly_associated_lx(seed = seed + k, ...), silent = TRUE)
    if (!inherits(out, "try-error")) {
      attr(out, "seed_used") <- seed + k
      return(out)
    }
  }
  stop("ly_weakly_associated_lx keeps failing (chol) after retries.")
}

# 5) 子集提取（矩阵取 idx,idx；向量取 idx；其余原样）
subset_by_idx <- function(x, idx) {
  if (is.matrix(x) && nrow(x) == ncol(x) && nrow(x) > 1) {
    if (max(idx) <= nrow(x)) return(x[idx, idx, drop = FALSE])
  }
  if (NROW(x) >= max(idx)) return(x[idx])
  x
}

# 6) 统一：从 s 生成条件效应/协方差/精度（并强制 SPD）
make_conditional <- function(s, eps_ld = 1e-8, eps_sig = 1e-10) {
  # LD：强制相关矩阵（对角=1）
  LD <- spdify(as.matrix(s$LD_mat), eps = eps_ld, as_cor = TRUE)
  
  R_inv <- chol2inv(chol(LD))
  
  b_exp <- as.numeric(R_inv %*% s$betax)
  b_out <- as.numeric(R_inv %*% s$betay)
  
  se_exp <- as.numeric(s$sdx)
  se_out <- as.numeric(s$sdy)
  
  # 用 diag(se) * LD * diag(se) 更稳健（避免 tcrossprod 细节差异）
  Sig_exp <- R_inv %*% (diag(se_exp) %*% LD %*% diag(se_exp)) %*% R_inv
  Sig_out <- R_inv %*% (diag(se_out) %*% LD %*% diag(se_out)) %*% R_inv
  
  Sig_exp <- spdify(Sig_exp, eps = eps_sig, as_cor = FALSE)
  Sig_out <- spdify(Sig_out, eps = eps_sig, as_cor = FALSE)
  
  Sig_exp_inv <- chol2inv(chol(Sig_exp))
  Sig_out_inv <- chol2inv(chol(Sig_out))
  
  list(
    LD = LD,
    R_inv = R_inv,
    b_exp = b_exp, b_out = b_out,
    se_exp = se_exp, se_out = se_out,
    Sig_exp = Sig_exp, Sig_out = Sig_out,
    Sig_exp_inv = Sig_exp_inv, Sig_out_inv = Sig_out_inv
  )
}



run_one_rep <- function(rep_id, params, base_seed = 2025,
                        sim_retry = 50, eps_ld = 1e-8, eps_sig = 1e-10) {
  
  with(as.list(params), {
    
    ## -------- 1) 生成数据（可能因 LD 不正定而 chol 失败；这里自动重试） --------
    s <- safe_sim(
      seed = base_seed + rep_id,
      h2e = h2e, h2y = h2y,
      gamma = gamma, N1 = N1, N2 = N2,
      rho = rho, rhoxy = rhoxy,
      K1 = K1, K2 = K2, tau = tau, p_causal = p_causal,
      max_try = sim_retry
    )
    seed_used <- attr(s, "seed_used")
    
    ## -------- 2) 全 SNP：条件效应 + 协方差/精度（统一 SPD 修复） --------
    cc <- make_conditional(s, eps_ld = eps_ld, eps_sig = eps_sig)
    
    # 你原来全局写 stick0，我保留
    J <- length(s$betax)

    

    ### MRCUE ###
    d_mrcue <- safe_exec({
      R <- cc$LD
      block_inf  <- cbind(1, length(s$betax))
      block_inf1 <- block_inf - 1
      
      mrcue = MRCUESim(s$betax, s$betay, s$sdx, s$sdy, 0, R, block_inf1, 1)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MRCUE",
        theta   = mrcue$beta.hat,
        se      = mrcue$beta.se,
        p       = mrcue$beta.p.value
      )
    }, "MRCUE", scen_id, rep_id)
    
    
    ## -------- 5) 仅 exp_IV 子集：再次统一 SPD 修复后跑一遍（_X） --------
    exp_IV <- s$exp_IV
    s_sub  <- lapply(s, subset_by_idx, idx = exp_IV)
    ccX    <- make_conditional(s_sub, eps_ld = eps_ld, eps_sig = eps_sig)
    
    d_mrcue_X <- safe_exec({
      R <- ccX$LD
      block_inf  <- cbind(1, length(s_sub$betax))
      block_inf1 <- block_inf - 1
      
      mrcue = MRCUESim(s_sub$betax, s_sub$betay, s_sub$sdx, s_sub$sdy, 0, R, block_inf1, 1)
      tibble(
        scen_id = scen_id, rep = rep_id, method = "MRCUE-X",
        theta   = mrcue$beta.hat,
        se      = mrcue$beta.se,
        p       = mrcue$beta.p.value
      )
      
    }, "MRCUE-X", scen_id, rep_id)
    
    bind_rows(d_mrcue, d_mrcue_X)
    
  })
}



## ============================================================
## 3. 单场景封装
## ============================================================
run_one_scen <- function(scen_row,
                         n_rep     = 500,
                         base_seed = 2026,
                         out_root  = "03_results_weaklyassociated_mrcue"){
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

## ============================================================
## 4. 顺序遍历所有场景（内层并行）
## ============================================================
n_scen     <- nrow(scen_tbl)
n_rep_each <- 500
out_root   <- "03_results_weaklyassociated_mrcue"

scen_results <- vector("list", n_scen)   

seq_len(n_scen)

############添加外部传入##############
args <- commandArgs(trailingOnly = TRUE)

# 设置默认值
start_index <- 1
end_index <- n_scen

# 解析命令行参数
if (length(args) >= 2) {
  start_index <- as.integer(args[1])
  end_index <- as.integer(args[2])
} else if (length(args) == 1) {
  end_index <- as.integer(args[1])
}

# 验证参数有效性
if (start_index < 1) start_index <- 1
if (end_index > n_scen) end_index <- n_scen
if (start_index > end_index) {
  stop("起始索引不能大于结束索引")
}
num_scenes_to_run <- end_index - start_index + 1
message("正在运行第 ", start_index, " 至 ", end_index, " 场景，共 ", num_scenes_to_run, " 个场景。")

progressr::with_progress({                 
  pb <- progressr::progressor(steps = num_scenes_to_run)   
  
  scen_results <- vector("list", num_scenes_to_run)
  
  for (i in start_index:end_index) {
    # 计算在当前批次中的位置
    batch_position <- i - start_index + 1
    pb(sprintf("场景 %d/%d (总进度: %d/%d)", 
               batch_position, num_scenes_to_run, i, n_scen))
    
    scen_results[[batch_position]] <- run_one_scen(
      scen_row = scen_tbl[i, ],
      n_rep    = n_rep_each,
      out_root = out_root
    )
  }
})



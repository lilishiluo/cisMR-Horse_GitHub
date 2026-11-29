library(R2jags)
te_prscsx_hsalpha_model_string <- "
model{

  ## =========================
  ## 1) Likelihood (conditional effects + precision)
  ## =========================
  bx_hat_T ~ dmnorm(bx_T[], TauX_T[,])
  by_hat_T ~ dmnorm(by_mean_T[], TauY_T[,])

  bx_hat_A ~ dmnorm(bx_A[], TauX_A[,])

  for(j in 1:N){
    by_mean_T[j] <- theta * bx_T[j] + alpha_T[j]
  }

  ## =========================
  ## 1.5) Dynamic Inverse Covariance for Shared Prior
  ##      rho_gen in (0,1)
  ## =========================
  rho_raw ~ dbeta(rho_a, rho_b)
  rho_gen <- 0.9 * rho_raw

  S11 <- pow(phiT, 2)
  S22 <- pow(phiA, 2)
  S12 <- rho_gen * phiT * phiA

  detS <- S11 * S22 - pow(S12, 2)
  detS_safe <- detS + eps_det    # Approach A: add small eps

  invS11 <- S22 / detS_safe
  invS22 <- S11 / detS_safe
  invS12 <- -S12 / detS_safe

  ## =========================
  ## 2) Prior for (bx_T, bx_A): PRS-CSx style shared local shrinkage psi_j
  ## =========================
  mu2[1] <- 0
  mu2[2] <- 0

  for(j in 1:N){

    ## local shrinkage: Gamma-Gamma (SB / PRS-CS family)
    psi[j] ~ dgamma(1, delta[j])
    delta[j] ~ dgamma(1, 1)

    ## negative-control: force near-zero via tiny psi_nc
    psi_eff[j] <- (1 - g[j]) * psi[j] + g[j] * psi_nc

    Tau_pair[j,1,1] <- invS11 / psi_eff[j]
    Tau_pair[j,1,2] <- invS12 / psi_eff[j]
    Tau_pair[j,2,1] <- invS12 / psi_eff[j]
    Tau_pair[j,2,2] <- invS22 / psi_eff[j]

    bx_pair[j,1:2] ~ dmnorm(mu2[], Tau_pair[j,,])

    bx_T[j] <- bx_pair[j,1]
    bx_A[j] <- bx_pair[j,2]
  }

  ## =========================
  ## 3) Pleiotropy alpha_T: Horseshoe (Makalic–Schmidt)
  ## =========================
  for(j in 1:N){
    prec_alpha[j] <- 1 / (pow(tau_alpha * lambda_alpha[j], 2) + 1.0E-6)
    alpha_T[j] ~ dnorm(0, prec_alpha[j])

    ## lambda_alpha[j] ~ half-Cauchy(0,1)
    a_lam_alpha[j] ~ dnorm(0,1)T(0,)
    b_lam_alpha[j] ~ dgamma(0.5,0.5)
    lambda_alpha[j] <- a_lam_alpha[j] / sqrt(b_lam_alpha[j])
  }

  ## tau_alpha ~ half-Cauchy(0, s_tau)
  a_tau ~ dnorm(0,1)T(0,)
  b_tau ~ dgamma(0.5,0.5)
  tau_alpha <- s_tau * a_tau / sqrt(b_tau)

  ## =========================
  ## 4) Hyperpriors
  ## =========================
  theta ~ dnorm(0, 1)
}
"

# te_cis_mr <- function(
#     DT, DA,
#     rho_a = 5,
#     rho_b = 5,
#     phiT = NULL,
#     phiA = NULL,
#     psi_nc = 1e-6,
#     s_tau = 0.2,
#     eps_det = 1e-10,
#     chains = 3,
#     n.adapt = 1500,
#     n.update = 3000,
#     n.iter = 6000,
#     n.thin = 1,
#     save_par = c("theta", "tau_alpha", "rho_gen")
# ){
#   stopifnot(length(DT$betaX) == length(DA$betaX))
#   N <- length(DT$betaX)
#   
#   g <- as.numeric(DT$group)
#   if (!all(g %in% c(0,1))) stop("DT$group must be 0/1.")
#   
#   ## 1) build Tau from Sigma (jitter)
#   jitter <- 1e-6
#   TauX_T <- solve(as.matrix(DT$SigmaX) + diag(jitter, N))
#   TauY_T <- solve(as.matrix(DT$SigmaY) + diag(jitter, N))
#   TauX_A <- solve(as.matrix(DA$SigmaX) + diag(jitter, N))
#   
#   ## 2) adaptive phi (recommended for conditional effects scale)
#   if (is.null(phiT)) phiT <- max(stats::sd(as.numeric(DT$betaX)), 1e-4)
#   if (is.null(phiA)) phiA <- max(stats::sd(as.numeric(DA$betaX)), 1e-4)
#   
#   ## 3) data for JAGS
#   data_j <- list(
#     N = N,
#     bx_hat_T = as.numeric(DT$betaX),
#     by_hat_T = as.numeric(DT$betaY),
#     TauX_T   = TauX_T,
#     TauY_T   = TauY_T,
#     bx_hat_A = as.numeric(DA$betaX),
#     TauX_A   = TauX_A,
#     g = g,
#     phiT = phiT,
#     phiA = phiA,
#     rho_a = rho_a,
#     rho_b = rho_b,
#     eps_det = eps_det,   
#     psi_nc = psi_nc,
#     s_tau  = s_tau
#   )
#   
#   make_inits <- function(){
#     bx_pair0 <- cbind(as.numeric(DT$betaX), as.numeric(DA$betaX))
#     list(
#       theta = 0,
#       rho_raw = 0.5,      
#       bx_pair = bx_pair0,
#       psi = rep(1, N),
#       delta = rep(1, N),
#       alpha_T = rep(0, N),
#       a_tau = 1,
#       b_tau = 1,
#       a_lam_alpha = rep(1, N),
#       b_lam_alpha = rep(1, N)
#     )
#   }
#   inits_list <- replicate(chains, make_inits(), simplify = FALSE)
#   
#   con <- textConnection(te_prscsx_hsalpha_model_string)
#   on.exit(close(con), add = TRUE)
#   
#   total_iter <- n.update + n.iter
#   
#   jfit <- R2jags::jags(
#     data = data_j,
#     inits = inits_list,
#     model.file = con,
#     parameters.to.save = save_par,
#     n.chains = chains,
#     n.adapt  = n.adapt,
#     n.burnin = n.update,
#     n.iter   = total_iter,
#     n.thin   = n.thin
#   )
#   
#   keep <- intersect(save_par, rownames(jfit$BUGSoutput$summary))
#   if (length(keep) > 0) {
#     print(jfit$BUGSoutput$summary[keep, , drop = FALSE])
#   }
#   
#   invisible(jfit)
# }


te_cis_mr <- function(
    DT, DA,
    rho_a = 5,
    rho_b = 5,
    phiT = NULL,
    phiA = NULL,
    psi_nc = 1e-6,
    s_tau = 0.2,
    eps_det = 1e-10,
    
    chains = 3,
    n.adapt = 1500,
    n.update = 3000,
    n.iter = 6000,
    n.thin = 1,
    save_par = c("theta", "tau_alpha", "rho_gen"),
    
    model_string = te_prscsx_hsalpha_model_string,
    
    # --- robust controls ---
    max_tries = 3,
    verbose = TRUE,
    target_rcond = 1e-12,
    jitter0 = 0,
    jitter_mult = 10,
    jitter_max = 1e-2,
    # add a tiny ridge directly on precision (helps JAGS numerics in tough LD)
    add_tau_ridge_schedule = c(0, 1e-12, 1e-10),
    # relax rcond across retries
    target_rcond_schedule = NULL,
    jitter_max_schedule = NULL,
    # ensure phi not too tiny (protect detS)
    phi_floor = 1e-4
){
  stopifnot(length(DT$betaX) == length(DA$betaX))
  N <- length(DT$betaX)
  
  msg <- function(...) if (isTRUE(verbose)) message(sprintf(...))
  
  g <- as.numeric(DT$group)
  if (!all(g %in% c(0,1))) stop("DT$group must be 0/1.")
  if (N < 3) stop(sprintf("too few SNPs (N=%d)", N))
  
  # ---------- robust precision builder ----------
  calc_prec_spd <- function(Sigma, name="Sigma",
                            target_rcond=1e-12, jitter0=0, jitter_mult=10, jitter_max=1e-2) {
    S <- as.matrix(Sigma)
    S <- (S + t(S))/2
    if (any(!is.finite(S))) stop(sprintf("[%s] non-finite entries", name))
    
    j <- jitter0
    repeat {
      Sj <- S + diag(j, nrow(S))
      ok <- TRUE
      R <- NULL
      tryCatch({ R <- chol(Sj) }, error=function(e) ok <<- FALSE)
      if (ok) {
        rc <- rcond(Sj)
        if (is.finite(rc) && rc >= target_rcond) {
          Tau <- chol2inv(R)
          Tau <- (Tau + t(Tau))/2
          return(list(Tau=Tau, rc=rc, ridge=j))
        }
      }
      j <- if (j == 0) 1e-12 else j * jitter_mult
      if (j > jitter_max) break
    }
    stop(sprintf("[%s] failed to build stable precision (jitter>%g)", name, jitter_max))
  }
  
  # ---------- phi defaults ----------
  phiT0 <- phiT
  phiA0 <- phiA
  if (is.null(phiT0)) phiT0 <- max(stats::sd(as.numeric(DT$betaX)), phi_floor)
  if (is.null(phiA0)) phiA0 <- max(stats::sd(as.numeric(DA$betaX)), phi_floor)
  phiT0 <- max(phiT0, phi_floor)
  phiA0 <- max(phiA0, phi_floor)
  
  # ---------- retry schedules ----------
  if (is.null(target_rcond_schedule)) {
    target_rcond_schedule <- c(target_rcond,
                               max(target_rcond/100, 1e-14),
                               max(target_rcond/1e4, 1e-16))
  }
  if (is.null(jitter_max_schedule)) {
    jitter_max_schedule <- c(jitter_max,
                             max(jitter_max, 1e-1),
                             max(jitter_max, 1))
  }
  # align schedule lengths
  L <- min(max_tries,
           length(target_rcond_schedule),
           length(jitter_max_schedule),
           length(add_tau_ridge_schedule))
  target_rcond_schedule <- target_rcond_schedule[seq_len(L)]
  jitter_max_schedule   <- jitter_max_schedule[seq_len(L)]
  add_tau_ridge_schedule <- add_tau_ridge_schedule[seq_len(L)]
  
  # ---------- inits (chain-specific) ----------
  make_inits_list <- function(phiT_use, phiA_use){
    # slope init theta0 from by~bx (target pop only), clamp
    bxT <- as.numeric(DT$betaX)
    byT <- as.numeric(DT$betaY)
    ok <- is.finite(bxT) & is.finite(byT)
    theta0 <- 0
    if (sum(ok) >= 3 && stats::var(bxT[ok]) > 0) {
      theta0 <- as.numeric(stats::cov(bxT[ok], byT[ok]) / stats::var(bxT[ok]))
      if (!is.finite(theta0)) theta0 <- 0
      theta0 <- max(min(theta0, 2), -2)
    }
    
    bx_pair0 <- cbind(bxT, as.numeric(DA$betaX))
    
    lapply(seq_len(chains), function(k){
      list(
        theta   = stats::rnorm(1, theta0, 0.1),
        rho_raw = min(max(stats::rnorm(1, 0.5, 0.05), 0.05), 0.95),
        bx_pair = bx_pair0,
        psi     = rep(1, N),
        delta   = rep(1, N),
        alpha_T = rep(0, N),
        a_tau   = abs(stats::rnorm(1, 0, 0.5)) + 0.1,
        b_tau   = stats::rgamma(1, 0.5, 0.5),
        a_lam_alpha = rep(1, N),
        b_lam_alpha = rep(1, N)
      )
    })
  }
  
  # ---------- one attempt ----------
  run_once <- function(target_rcond_i, jitter_max_i, add_tau_ridge_i, eps_det_i, phiT_use, phiA_use){
    
    pxT <- calc_prec_spd(DT$SigmaX, "SigmaX_T",
                         target_rcond=target_rcond_i, jitter0=jitter0,
                         jitter_mult=jitter_mult, jitter_max=jitter_max_i)
    pyT <- calc_prec_spd(DT$SigmaY, "SigmaY_T",
                         target_rcond=target_rcond_i, jitter0=jitter0,
                         jitter_mult=jitter_mult, jitter_max=jitter_max_i)
    pxA <- calc_prec_spd(DA$SigmaX, "SigmaX_A",
                         target_rcond=target_rcond_i, jitter0=jitter0,
                         jitter_mult=jitter_mult, jitter_max=jitter_max_i)
    
    TauX_T <- pxT$Tau; TauY_T <- pyT$Tau; TauX_A <- pxA$Tau
    if (add_tau_ridge_i > 0) {
      TauX_T <- (TauX_T + t(TauX_T))/2 + diag(add_tau_ridge_i, N)
      TauY_T <- (TauY_T + t(TauY_T))/2 + diag(add_tau_ridge_i, N)
      TauX_A <- (TauX_A + t(TauX_A))/2 + diag(add_tau_ridge_i, N)
    }
    
    data_j <- list(
      N = N,
      bx_hat_T = as.numeric(DT$betaX),
      by_hat_T = as.numeric(DT$betaY),
      TauX_T   = TauX_T,
      TauY_T   = TauY_T,
      bx_hat_A = as.numeric(DA$betaX),
      TauX_A   = TauX_A,
      g = g,
      phiT = phiT_use,
      phiA = phiA_use,
      rho_a = rho_a,
      rho_b = rho_b,
      eps_det = eps_det_i,
      psi_nc = psi_nc,
      s_tau  = s_tau
    )
    
    inits_list <- make_inits_list(phiT_use, phiA_use)
    
    con <- textConnection(model_string)
    on.exit(close(con), add = TRUE)
    
    total_iter <- n.update + n.iter
    
    jfit <- R2jags::jags(
      data = data_j,
      inits = inits_list,
      model.file = con,
      parameters.to.save = save_par,
      n.chains = chains,
      n.adapt  = n.adapt,
      n.burnin = n.update,
      n.iter   = total_iter,
      n.thin   = n.thin
    )
    
    if (isTRUE(verbose)) {
      msg("[OK] rcond: X_T=%g(ridge=%g) Y_T=%g(ridge=%g) X_A=%g(ridge=%g); TauRidge=%g; eps_det=%g; phiT=%g phiA=%g",
          pxT$rc, pxT$ridge, pyT$rc, pyT$ridge, pxA$rc, pxA$ridge,
          add_tau_ridge_i, eps_det_i, phiT_use, phiA_use)
    }
    
    keep <- intersect(save_par, rownames(jfit$BUGSoutput$summary))
    if (length(keep) > 0) print(jfit$BUGSoutput$summary[keep, , drop = FALSE])
    
    jfit
  }
  
  # ---------- main retry loop ----------
  last_err <- NULL
  
  for (t in seq_len(L)) {
    
    # escalate eps_det on later tries (protect detS)
    eps_det_i <- eps_det * (10^(t-1))
    # optionally inflate phi slightly if determinant issues suspected
    phiT_use <- phiT0
    phiA_use <- phiA0
    if (t >= 2) {  # gentle inflation to avoid tiny detS
      phiT_use <- max(phiT_use, phi_floor) * (1 + 0.05*(t-1))
      phiA_use <- max(phiA_use, phi_floor) * (1 + 0.05*(t-1))
    }
    
    msg("[try %d] target_rcond=%g jitter_max=%g TauRidge=%g eps_det=%g phiT=%g phiA=%g N=%d",
        t, target_rcond_schedule[t], jitter_max_schedule[t], add_tau_ridge_schedule[t],
        eps_det_i, phiT_use, phiA_use, N)
    
    out <- tryCatch(
      run_once(target_rcond_schedule[t], jitter_max_schedule[t], add_tau_ridge_schedule[t],
               eps_det_i, phiT_use, phiA_use),
      error = function(e) { last_err <<- e$message; NULL }
    )
    
    if (!is.null(out)) return(out)
  }
  
  stop(sprintf("te_cis_mr_robust: ALL_TRIES_FAILED; last_error=%s", last_err))
}

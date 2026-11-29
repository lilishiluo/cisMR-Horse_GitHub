library(R2jags)

cis_model_string_A <- "
model{
  
  bx_hat ~ dmnorm(bx[], TauX[,])
  by_hat ~ dmnorm(by_mean[], TauY[,])

  for(i in 1:N){
    by_mean[i] <- theta * bx[i] + alpha[i]


    bx[i] ~ dnorm(mu * (1 - g[i]), prec_bx[i])
    prec_bx[i] <- 1 / pow(sd_bx[i], 2)
    sd_bx[i]   <- s0 * (1 - g[i]) + s1 * g[i]


    alpha[i] ~ dnorm(0, prec_a[i])
    prec_a[i] <- 1 / pow(tau * lambda[i], 2)


    a_lam[i] ~ dnorm(0,1)T(0,)
    b_lam[i] ~ dgamma(0.5,0.5)
    lambda[i] <- a_lam[i] / sqrt(b_lam[i])
  }




  mu ~ dnorm(0, 1)


  theta ~ dnorm(0,1)

  c_s0 ~ dnorm(0,1)T(0,)
  d_s0 ~ dgamma(0.5,0.5)
  s0 <- 1.0 * c_s0 / sqrt(d_s0)


  kappa ~ dbeta(2,2)       
  s1 <- kappa * s0


  c_tau ~ dnorm(0,1)T(0,)
  d_tau ~ dgamma(0.5,0.5)
  tau <- s_tau * c_tau / sqrt(d_tau)
}
"

cis_mr_horse_jags <- function(
    D,
    chains   = 3,
    n.adapt  = 2000,
    n.update = 5000,
    n.iter   = 10000,
    n.thin   = 1,
    s_tau    = 1.0,
    save_par = c("theta","mu","tau","s0","kappa","s1"), 
    model_string = cis_model_string_A,
    
    
    max_tries = 3,
    verbose   = TRUE,
    
    
    target_rcond = 1e-12,
    jitter0      = 0,
    jitter_mult  = 10,
    jitter_max   = 1e-2,
    
    
    use_ld_drop  = TRUE,
    abs_r_cut    = 0.9995,
    max_drop     = 10,
    min_snps     = 3
){
  
  msg <- function(...) if (isTRUE(verbose)) message(sprintf(...))
  
  # --- stable precision from covariance ---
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
      tryCatch({ R <- chol(Sj) }, error=function(e) ok<<-FALSE)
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
  
  # --- optional: drop ultra-collinear SNPs using LD matrix ---
  drop_collinear_if_possible <- function(Din) {
    if (!isTRUE(use_ld_drop)) return(list(D=Din, did=FALSE, dropped=character(0), reason="ld_drop_off"))
    
    LD <- NULL
    if (!is.null(Din$LD)) LD <- Din$LD
    if (is.null(LD) && !is.null(Din$R)) LD <- Din$R
    if (is.null(LD)) return(list(D=Din, did=FALSE, dropped=character(0), reason="no_LD_in_D"))
    if (is.null(Din$SNP)) return(list(D=Din, did=FALSE, dropped=character(0), reason="no_SNP_in_D"))
    
    LD <- (as.matrix(LD) + t(as.matrix(LD)))/2
    n <- length(Din$betaX)
    if (nrow(LD)!=n || ncol(LD)!=n) return(list(D=Din, did=FALSE, dropped=character(0), reason="LD_dim_mismatch"))
    if (n < min_snps) return(list(D=Din, did=FALSE, dropped=character(0), reason="too_few_snps"))
    
    keep_idx <- seq_len(n)
    dropped <- character(0)
    
    for (step in seq_len(max_drop)) {
      if (length(keep_idx) < min_snps) break
      Rabs <- abs(LD[keep_idx, keep_idx, drop=FALSE]); diag(Rabs) <- 0
      mx <- suppressWarnings(max(Rabs, na.rm=TRUE))
      if (!is.finite(mx) || mx < abs_r_cut) break
      
      ij <- which(Rabs == mx, arr.ind=TRUE)[1, ]
      a <- keep_idx[ij[1]]
      b <- keep_idx[ij[2]]
      drop_idx <- b  
      dropped <- c(dropped, as.character(Din$SNP[drop_idx]))
      keep_idx <- setdiff(keep_idx, drop_idx)
    }
    
    if (length(dropped)==0) return(list(D=Din, did=FALSE, dropped=dropped, reason="no_pairs_above_cut"))
    
    idx <- sort(keep_idx)
    Dout <- Din
    Dout$betaX  <- as.numeric(Din$betaX)[idx]
    Dout$betaY  <- as.numeric(Din$betaY)[idx]
    Dout$group  <- as.numeric(Din$group)[idx]
    Dout$SNP    <- as.character(Din$SNP)[idx]
    if (!is.null(Din$SigmaX)) Dout$SigmaX <- as.matrix(Din$SigmaX)[idx, idx, drop=FALSE]
    if (!is.null(Din$SigmaY)) Dout$SigmaY <- as.matrix(Din$SigmaY)[idx, idx, drop=FALSE]
    if (!is.null(Din$LD))     Dout$LD     <- as.matrix(Din$LD)[idx, idx, drop=FALSE]
    if (!is.null(Din$R))      Dout$R      <- as.matrix(Din$R)[idx, idx, drop=FALSE]
    
    list(D=Dout, did=TRUE, dropped=dropped, reason="dropped_ultra_collinear")
  }
  
  make_inits <- function(bx_hat, by_hat, N, chains) {
    theta0 <- 0
    ok <- is.finite(bx_hat) & is.finite(by_hat)
    if (sum(ok) >= 3 && stats::var(bx_hat[ok]) > 0) {
      theta0 <- as.numeric(stats::cov(bx_hat[ok], by_hat[ok]) / stats::var(bx_hat[ok]))
      if (!is.finite(theta0)) theta0 <- 0
      theta0 <- max(min(theta0, 2), -2)
    }
   
    mu0 <- 0
    if (!is.null(D$group)) {
      g <- as.numeric(D$group)
      idx0 <- which(g == 0 & is.finite(bx_hat))
      if (length(idx0) >= 1) mu0 <- mean(bx_hat[idx0]) else mu0 <- mean(bx_hat[is.finite(bx_hat)])
      if (!is.finite(mu0)) mu0 <- 0
    }
    
    lapply(seq_len(chains), function(k) {
      list(
        theta = stats::rnorm(1, mean = theta0, sd = 0.1),
        mu    = stats::rnorm(1, mean = mu0,   sd = 0.1),
        
        c_s0  = abs(stats::rnorm(1, 0, 0.5)) + 0.1,
        d_s0  = stats::rgamma(1, 0.5, 0.5),
        kappa = stats::rbeta(1, 2, 2),
        c_tau = abs(stats::rnorm(1, 0, 0.5)) + 0.1,
        d_tau = stats::rgamma(1, 0.5, 0.5),
        a_lam = rep(1, N),
        b_lam = rep(1, N)
      )
    })
  }
  
  run_once <- function(Din, target_rcond_i, jitter_max_i, add_tau_ridge=0) {
    
    px <- calc_prec_spd(Din$SigmaX, "SigmaX",
                        target_rcond=target_rcond_i, jitter0=jitter0,
                        jitter_mult=jitter_mult, jitter_max=jitter_max_i)
    py <- calc_prec_spd(Din$SigmaY, "SigmaY",
                        target_rcond=target_rcond_i, jitter0=jitter0,
                        jitter_mult=jitter_mult, jitter_max=jitter_max_i)
    
    TauX <- px$Tau; TauY <- py$Tau
    if (add_tau_ridge > 0) {
      TauX <- (TauX + t(TauX))/2 + diag(add_tau_ridge, nrow(TauX))
      TauY <- (TauY + t(TauY))/2 + diag(add_tau_ridge, nrow(TauY))
    }
    
    g <- as.numeric(Din$group)
    if (!all(g %in% c(0,1))) stop("D$group must be 0/1.")
    N <- length(Din$betaX)
    if (N < min_snps) stop(sprintf("too few SNPs (N=%d)", N))
    
    data_j <- list(
      N      = N,
      bx_hat = as.numeric(Din$betaX),
      by_hat = as.numeric(Din$betaY),
      g      = g,
      TauX   = TauX,
      TauY   = TauY,
      s_tau  = s_tau
    )
    
    inits <- make_inits(data_j$bx_hat, data_j$by_hat, N, chains)
    con <- textConnection(model_string); on.exit(close(con), add=TRUE)
    total_iter <- n.update + (n.iter * n.thin)
    
    jfit <- R2jags::jags(
      data               = data_j,
      inits              = inits,
      model.file         = con,
      parameters.to.save = save_par,
      n.chains           = chains,
      n.adapt            = n.adapt,
      n.burnin           = n.update,
      n.iter             = total_iter,
      n.thin             = n.thin
    )
    
   
    if (isTRUE(verbose)) {
      msg("[OK] Tau rcond: SigmaX=%g (ridge=%g), SigmaY=%g (ridge=%g), extraTauRidge=%g",
          px$rc, px$ridge, py$rc, py$ridge, add_tau_ridge)
    }
    
    print(jfit$BUGSoutput$summary[intersect(save_par, rownames(jfit$BUGSoutput$summary)), ])
    invisible(jfit)
  }
  
  
  needed <- c("betaX","betaY","SigmaX","SigmaY","group")
  miss <- needed[!needed %in% names(D)]
  if (length(miss) > 0) stop(paste0("missing_fields: ", paste(miss, collapse=",")))
  
  # retry schedule
  schedule <- list(
    list(target_rcond=target_rcond,                jitter_max=jitter_max,        add_tau_ridge=0),
    list(target_rcond=max(target_rcond/100, 1e-14), jitter_max=max(jitter_max, 1e-1), add_tau_ridge=1e-12),
    list(target_rcond=max(target_rcond/1e4, 1e-16), jitter_max=max(jitter_max, 1),    add_tau_ridge=1e-10)
  )
  schedule <- schedule[seq_len(min(max_tries, length(schedule)))]
  
  last_err <- NULL
  
  for (t in seq_along(schedule)) {
    sch <- schedule[[t]]
    
    Dwork <- D
    if (t == length(schedule)) {
      res_drop <- drop_collinear_if_possible(Dwork)
      Dwork <- res_drop$D
      if (isTRUE(verbose)) {
        msg("[try %d] LD-drop: %s (dropped=%d)", t, res_drop$reason, length(res_drop$dropped))
      }
    }
    
    if (isTRUE(verbose)) {
      msg("[try %d] target_rcond=%g jitter_max=%g tau_ridge=%g N=%d",
          t, sch$target_rcond, sch$jitter_max, sch$add_tau_ridge, length(Dwork$betaX))
    }
    
    out <- tryCatch(
      run_once(Dwork, sch$target_rcond, sch$jitter_max, sch$add_tau_ridge),
      error = function(e) { last_err <<- e$message; NULL }
    )
    
    if (!is.null(out)) return(out)
  }
  
  stop(sprintf("cis_mr_horse_jags_robust: ALL_TRIES_FAILED; last_error=%s", last_err))
}

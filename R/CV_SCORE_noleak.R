CV_SCORE_noleak <- function(Y, X, N, k = 3,
                            lambdas = c(10, 1, 1e-1, 1e-2),
                            nfolds = 5, rule = "max", seed = NULL, folds=NULL) {
  
  stopifnot(nrow(X) == nrow(Y), nrow(X) == nrow(N))
  n <- nrow(X)
  if (!is.null(seed)) set.seed(seed)
  
  if (is.null(folds)) folds <- rep(1:nfolds, length.out = n)
  
  # store results
  best_lambdas <- numeric(k)
  cv_mats <- vector("list", k)
  
  # per-fold, per-component caches to avoid leakage across components
  fold_models <- lapply(seq_len(nfolds), function(...) vector("list", k))
  fold_gammas <- lapply(seq_len(nfolds), function(...) vector("list", k))
  
  # originals (we'll never mutate these)
  X0 <- X; Y0 <- Y; N0 <- N
  
  for (i in 1:k) {
    # CV table for component i
    cv_mat <- matrix(NA_real_, nrow = length(lambdas), ncol = nfolds,
                     dimnames = list(format(lambdas, digits = 3), paste0("fold", 1:nfolds)))
    
    # ----- evaluate each lambda with proper per-fold residualization
    for (li in seq_along(lambdas)) {
      lam <- lambdas[li]
      
      for (f in 1:nfolds) {
        val_idx <- which(folds == f)
        tr_idx  <- setdiff(seq_len(n), val_idx)
        
        # start from ORIGINAL data each time
        X_tr <- X0[tr_idx, , drop = FALSE]; Y_tr <- Y0[tr_idx, , drop = FALSE]; N_tr <- N0[tr_idx, , drop = FALSE]
        X_va <- X0[val_idx, , drop = FALSE]; Y_va <- Y0[val_idx, , drop = FALSE]; N_va <- N0[val_idx, , drop = FALSE]
        
        # residualize by all previously-selected components using TRAINING-ONLY fits
        if (i > 1) {
          for (j in 1:(i - 1)) {
            mod_prev <- fold_models[[f]][[j]]
            gam_prev <- fold_gammas[[f]][[j]]
            # apply training-only gamma to BOTH splits (train+val)
            X_tr <- apply_gamma(X_tr, mod_prev$beta, gam_prev)
            X_va <- apply_gamma(X_va, mod_prev$beta, gam_prev)
          }
        }
        
        # fit the i-th component on training data with candidate lambda
        mod_i <- SCORE_opt(Y_tr, X_tr, N_tr, lambda = lam)
        
        # partial out N and scale on validation using TRAIN params
        partial_va <- partialN_scaleX(Y_va, X_va, N_va, params = mod_i$params)
        u <- partial_va$X %*% mod_i$beta
        v <- partial_va$Y %*% mod_i$alpha
        
        cv_mat[li, f] <- pearson_safe(u, v)
      } # folds
    }   # lambdas
    
    # aggregate across folds
    cv_mean <- apply(cv_mat, 1, mean, na.rm = TRUE)
    cv_sd   <- apply(cv_mat, 1, sd,     na.rm = TRUE)
    cv_se   <- cv_sd / sqrt(nfolds)
    
    # pick lambda by rule
    if (rule == "max") {
      best_idx <- which.max(cv_mean)
    } else if (rule == "1-SE") {
      best_idx0 <- which.max(cv_mean)
      thresh <- cv_mean[best_idx0] - cv_se[best_idx0]
      ok <- which(cv_mean >= thresh)
      best_idx <- ok[ which.max(lambdas[ok]) ]  # largest lambda within 1-SE
    } else {
      stop("Unknown rule: use 'max' or '1-SE'")
    }
    
    best_lambdas[i] <- lambdas[best_idx]
    cv_mats[[i]] <- cv_mat
    
    # ----- FIX lambdai; now, within each fold, refit component i on TRAIN ONLY
    # and cache the TRAIN-derived gamma for leakage-free residualization later
    for (f in 1:nfolds) {
      val_idx <- which(folds == f)
      tr_idx  <- setdiff(seq_len(n), val_idx)
      
      # rebuild residualized TRAIN X for this fold using prior cached components
      X_tr <- X0[tr_idx, , drop = FALSE]; Y_tr <- Y0[tr_idx, , drop = FALSE]; N_tr <- N0[tr_idx, , drop = FALSE]
      if (i > 1) {
        for (j in 1:(i - 1)) {
          mod_prev <- fold_models[[f]][[j]]
          gam_prev <- fold_gammas[[f]][[j]]
          X_tr <- apply_gamma(X_tr, mod_prev$beta, gam_prev)
        }
      }
      
      # fit the i-th component with the chosen lambda on TRAIN ONLY
      mod_i <- SCORE_opt(Y_tr, X_tr, N_tr, lambda = best_lambdas[i])
      
      # compute TRAIN-ONLY gamma for residualizing along v = X_tr %*% beta
      gam_i <- compute_gamma(X_tr, mod_i$beta)
      
      fold_models[[f]][[i]] <- mod_i
      fold_gammas [[f]][[i]] <- gam_i
    }
    # NB: we intentionally do NOT touch the full data here; that would leak into the CV for the next component.
  } # i components
  
  # finally, fit k components on FULL DATA (once) with the selected lambdas, residualizing between components
  best_models <- vector("list", k)
  X_full <- X0; Y_full <- Y0; N_full <- N0
  for (i in 1:k) {
    mod_i_full <- SCORE_opt(Y_full, X_full, N_full, lambda = best_lambdas[i])
    # residualize full X for the *next* component using full-data gamma
    gam_full <- compute_gamma(X_full, mod_i_full$beta)
    X_full <- apply_gamma(X_full, mod_i_full$beta, gam_full)
    best_models[[i]] <- mod_i_full
  }
  
  list(best_models = best_models,
       best_lambdas = best_lambdas,
       cv_mats = cv_mats,
       folds = folds)
}

make_folds_leverage <- function(X, N = NULL, nfolds = 5,
                                standardize = TRUE, ridge = 1e-3) {
  stopifnot(is.matrix(X))
  Z <- if (is.null(N)) X else X = lm.fit(cbind(N,1),X)$residuals
  
  # Optional column standardization (recommended)
  if (standardize) Z <- scale(Z)
  
  # Guard against non-finite values
  Z[!is.finite(Z)] <- 0
  
  n <- nrow(Z); p <- ncol(Z)
  
  # Leverage: diag( Z (Z'Z + λI)^{-1} Z' ) computed efficiently as rowSums((Z A) * Z)
  XtX <- crossprod(Z)
  A <- chol2inv(chol(XtX + ridge * diag(p)))   # stable inverse of (Z'Z + λI)
  ZA <- Z %*% A
  lev <- rowSums(ZA * Z)                        # length-n
  lev <- as.numeric(pmin(1, pmax(0, lev)))      # clip to [0,1] for sanity
  
  # Target fold sizes (balanced exactly)
  target <- rep(floor(n / nfolds), nfolds)
  if (sum(target) < n) target[seq_len(n %% nfolds)] <- target[seq_len(n %% nfolds)] + 1
  
  folds <- integer(n)
  sizes <- integer(nfolds)
  loads <- numeric(nfolds)
  
  # Assign rows in decreasing leverage to the fold with smallest current load,
  # restricted to folds that still need rows (size < target)
  ord <- order(lev, decreasing = TRUE)
  for (idx in ord) {
    eligible <- which(sizes < target)
    f <- eligible[ which.min(loads[eligible]) ]
    folds[idx] <- f
    sizes[f] <- sizes[f] + 1
    loads[f] <- loads[f] + lev[idx]
  }
  
  return(folds)
}

# --- helper: correlation with safeguards
pearson_safe <- function(u, v, eps = sqrt(.Machine$double.eps)) {
  u <- drop(u); v <- drop(v)
  if (sd(u) < eps || sd(v) < eps) return(0)
  cor(u, v)
}

# --- helper: compute columnwise regression of X on the score v = X %*% beta
# returns length-p vector gamma so that X_resid = X - v %o% gamma
compute_gamma <- function(X, beta, eps=1e-12) {
  v <- drop(X %*% beta)                    # n-vector
  denom <- sum(v * v)
  if (denom < eps) return(rep(0, ncol(X)))
  as.numeric(crossprod(v, X) / denom)      # 1-by-p
}

# --- helper: apply a cached gamma (from training) to any new X with same beta
apply_gamma <- function(X, beta, gamma) {
  v <- drop(X %*% beta)                    # n-vector
  X - outer(v, gamma)                      # n-by-p
}

SCORE_opt <- function(Y, X, N, lambda, k = 100, tol = 1e-4) {
  # blockwise coordinate ascent
  
  require(MASS)
  
  partial = partialN_scaleX(Y,X,N); Y = partial$Y; X = partial$X
  
  # Dimensions
  q <- ncol(Y)  
  n <- nrow(X)  
  
  # Initial guess for alpha: uniform weights
  alpha <- rep(1, q)/q
  
  beta = rep(1,ncol(X))
  for (iter in 1:k) {
    alpha_old = alpha
    
    for (j in 1:10){
      beta_old = beta
      
      beta <- chol2inv(chol(t(X) %*% X + lambda*diag(1/(c(beta_old)^2 + 1E-10)))) %*% t(X) %*% (Y %*% alpha) # linear regression
      
      if ( sum(abs(beta - beta_old)) < tol) {
        break
      }
    }
    
    vj = X %*% beta
    
    nvj <- sqrt(sum(vj^2)/(n-1) + 1e-10)      # FIX: explicit l2 norm
    beta <- beta / nvj
    vj <- vj / nvj
    
    normY = norm(Y %*% alpha, "2") + 1E-10 
    gradf = (t(Y)%*% vj)/normY - 
      c((t(Y %*% alpha) %*% vj)/normY^3) * t(Y) %*% Y %*% alpha # gradient step of alpha
    
    # print(gradf)
    eta = backtracking(Y,X,alpha,beta,gradf,lambda,beta_old) # backtracking line search
    
    
    alpha = alpha + eta*gradf # gradient step (ascent)
    alpha = pmax(alpha,0) # project back onto non-negative weights
    alpha = alpha/sum(alpha)
    
    # Check convergence of alpha
    if ( sum(abs(alpha - alpha_old), abs(beta - beta_old)) < tol) {
      break
    }
    
    if (iter == k) {
      warning("Maximum iterations reached without convergence")
    }
  }
  beta[abs(beta)<1e-3] = 0
  
  return(list(alpha = alpha, beta = beta, cor = cor(X %*% beta,Y %*% alpha), params = partial$params))
}


backtracking <- function(Y,X,alpha,beta,gradf,lambda,beta_old,eta=1){
  # backtracking line search
  
  for (i in 1:100){
    if (my_obj(alpha + eta*gradf,Y,X,beta,lambda,beta_old) < (my_obj(alpha,Y,X,beta,lambda,beta_old) + 1E-10*eta*norm(gradf,"2")^2)){ # Armijo condition
      eta = 0.5*eta
    } else{ 
      break
    }
  }
  
  return(eta)
  
  
}

my_obj <- function(alpha,Y,X,beta,lambda,beta_old){
  # correlation objective for line search
  alpha = pmax(alpha,0)
  alpha = alpha/sum(alpha)
  
  u <- X %*% beta
  v <- Y %*% alpha
  
  cor = as.numeric( crossprod(u, v) / ( sqrt(crossprod(u)*crossprod(v) +1e-10) )) - lambda*sum(beta / (beta_old^2+1e-10) * beta)
  
  return(cor)
}
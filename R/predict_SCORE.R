predict_SCORE <- function(score_mod, X, Y, N, train_idx, test_idx) {
  # basic checks
  if (length(test_idx) == 0) {
    return(list(u = list(), v = list(), cor = numeric(0),
                table = data.frame(component = integer(0), lambda = numeric(0), cor = numeric(0))))
  }

  k_fit <- length(score_mod$best_models)
  
  # stage copies that will be residualized across components (mirror training flow)
  X_tr_stage <- X[train_idx, , drop = FALSE]
  Y_tr_stage <- Y[train_idx, , drop = FALSE]  # not modified, but kept for parity
  N_tr_stage <- N[train_idx, , drop = FALSE]
  
  X_te_stage <- X[test_idx,  , drop = FALSE]
  Y_te_stage <- Y[test_idx,  , drop = FALSE]   # needed to compute v on TEST
  N_te_stage <- N[test_idx,  , drop = FALSE]
  
  u_test_list <- vector("list", k_fit)
  v_test_list <- vector("list", k_fit)
  cor_test    <- numeric(k_fit)
  
  for (i in seq_len(k_fit)) {
    mod_i <- score_mod$best_models[[i]]  # expects $alpha, $beta, $params (TRAIN-only)
    
    # 1) Apply TRAIN-derived partialing/scaling to TEST at this stage
    partial_te <- partialN_scaleX(
      Y = Y_te_stage, X = X_te_stage, N = N_te_stage,
      params = mod_i$params
    )
    
    # 2) Compute u = X beta and v = Y alpha on TEST; evaluate correlation
    u_i <- drop(partial_te$X %*% mod_i$beta)
    v_i <- drop(partial_te$Y %*% mod_i$alpha)
    cor_test[i] <- pearson_safe(u_i, v_i)
    
    u_test_list[[i]] <- u_i
    v_test_list[[i]] <- v_i
    
    # 3) Prepare for next component: residualize X on TRAIN & TEST
    #    gamma must be computed from TRAIN at the current stage (no leakage)
    gam_i <- compute_gamma(X_tr_stage, mod_i$beta)
    X_tr_stage <- apply_gamma(X_tr_stage, mod_i$beta, gam_i)
    X_te_stage <- apply_gamma(X_te_stage, mod_i$beta, gam_i)
    # (Y is not residualized between components in this SCORE implementation)
  }
  
  out_table <- data.frame(
    component = seq_len(k_fit),
    lambda    = if (!is.null(score_mod$best_lambdas)) score_mod$best_lambdas else NA_real_,
    cor       = cor_test
  )
  
  list(u = u_test_list, v = v_test_list, cor = cor_test, table = out_table)
}
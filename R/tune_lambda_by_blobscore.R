tune_lambda_by_blobscore <- function(W, theta, L,
                                     lambda1_grid = c(1e-3, 1e-2, 1e-1, 1),
                                     lambda2_grid = c(1e-3, 1e-2, 1e-1, 1),
                                     gamma = 1.0,
                                     verbose = TRUE) {

  n1 <- length(lambda1_grid); n2 <- length(lambda2_grid)
  score_grid <- matrix(NA_real_, nrow = n1, ncol = n2,
                       dimnames = list(paste0("l1=", lambda1_grid),
                                       paste0("l2=", lambda2_grid)))
  
  best <- list(score = -Inf, l1 = NA_real_, l2 = NA_real_, Z = NULL)
  
  for (i in seq_len(n1)) {
    l1 <- lambda1_grid[i]
    for (j in seq_len(n2)) {
      l2 <- lambda2_grid[j]
      if (verbose) cat(sprintf("λ1=%.3g, λ2=%.3g ... ", l1, l2))
      
      
      fit <- solve_zeta_closed_form_L1(W, theta, L,
                                           lambda1 = l1, lambda2 = l2,
                                           verbose = FALSE)

      Z <- fit$Z
      sc   <- fit$blob_score
      
      score_grid[i, j] <- sc
      if (verbose) cat(sprintf("blob score = %.6f\n", sc))
      
      if (sc > best$score) {
        best$score   <- sc
        best$l1      <- l1
        best$l2      <- l2
        best$Z       <- Z
      }
    }
  }
  
  list(
    best_lambda1 = best$l1,
    best_lambda2 = best$l2,
    best_score   = best$score,
    best_Z       = best$Z,
    score_grid   = score_grid
  )
}


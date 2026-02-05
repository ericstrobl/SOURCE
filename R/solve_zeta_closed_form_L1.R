solve_zeta_closed_form_L1 <- function(W, theta, L,
                                   lambda1 = 1.0, lambda2 = 1e-2,
                                   bar_max_iter = 15,
                                   bar_eps = 1e-6,        # eps for node L1 weights
                                   bar_eps_lap = 1e-6,    # eps for edge L1 weights
                                   bar_tol = 1e-4,        # relative tol on surrogate
                                   wmax_node = 1e6,       # optional caps
                                   wmax_edge = 1e6,
                                   jitter = 1e-10,        # SPD jitter if needed
                                   verbose = TRUE) {
  stopifnot(inherits(L, "dsCMatrix") || inherits(L, "dgCMatrix"))
  stopifnot(is.matrix(W), is.matrix(theta), all(dim(W) == dim(theta)))
  K <- nrow(W); p <- ncol(W)
  
  B <- W * theta
  if (!inherits(L, "dsCMatrix")) L <- forceSymmetric(L)
  stopifnot(isSymmetric(L))
  
  I_p <- Diagonal(p)
  
  # --- Build base adjacency from input Laplacian L ---
  # L = D - W_base  =>  off-diagonal(L) = -W_base  (non-positive)
  L_off <- -drop0(L); diag(L_off) <- 0
  S <- summary(L_off)
  keep_ut <- S$i < S$j
  ei <- S$i[keep_ut]; ej <- S$j[keep_ut]
  w_base <- S$x[keep_ut]   # >= 0
  E <- length(w_base); if (E == 0) stop("Laplacian has no edges.")
  
  # Reweighted Laplacian for TV-L1: xi_ij = 1/(|Δz| + eps)
  build_L1_laplacian <- function(z, lambda1) {
    diff_e <- z[ei] - z[ej]
    xi <- 1 / (abs(diff_e) + bar_eps_lap)
    if (!is.null(wmax_edge)) xi <- pmin(xi, wmax_edge)
    w_ut <- w_base * xi
    W_rw <- sparseMatrix(i = ei, j = ej, x = w_ut,
                         dims = c(p, p), symmetric = TRUE)
    deg <- Matrix::rowSums(W_rw)
    L_rw <- Diagonal(x = as.numeric(deg)) - W_rw
    lambda1 * L_rw
  }
  
  # robust sparse Cholesky
  safe_chol <- function(A) {
    ch <- try(Cholesky(A, LDL = FALSE, Imult = 0), silent = TRUE)
    if (inherits(ch, "try-error")) {
      ch <- Cholesky(A + Diagonal(ncol(A), x = jitter), LDL = FALSE, Imult = 0)
    }
    ch
  }
  
  Z <- matrix(0, nrow = K, ncol = p)
  
  # --- Initialization: quadratic surrogate with un-reweighted penalties ---
  # Start from a standard Tikhonov: I + λ1*L + λ2*I
  chol_init <- safe_chol(I_p + lambda1 * L + lambda2 * I_p)
  
  for (j in seq_len(K)) {
    if (verbose) cat("\nIRLS-L1: field", j, "of", K, "\n")
    bj <- B[j, ]
    
    # initial solution
    z <- as.numeric(solve(chol_init, bj, system = "A"))
    
    # initial L1 weights (nodes and edges)
    w_node <- 1 / (abs(z) + bar_eps)
    if (!is.null(wmax_node)) w_node <- pmin(w_node, wmax_node)
    L_rw <- build_L1_laplacian(z, lambda1 = lambda1)
    
    obj_prev <- Inf
    
    for (it in seq_len(bar_max_iter)) {
      # ---- MM step with FROZEN weights (w_node, L_rw) ----
      A_bar <- I_p + L_rw + Diagonal(x = lambda2 * w_node)
      cholA <- safe_chol(A_bar)
      z_new <- as.numeric(solve(cholA, bj, system = "A"))
      
      # surrogate objective with the SAME frozen weights
      res   <- bj - z_new
      quad1 <- sum(res * res)
      quad2 <- as.numeric(crossprod(z_new, as.numeric(L_rw %*% z_new)))  # λ1 folded into L_rw
      quad3 <- lambda2 * sum(w_node * (z_new^2))
      obj   <- quad1 + quad2 + quad3
      
      if (verbose) cat(sprintf("  iter %02d: obj=%.6e\n", it, obj))
      
      # convergence check
      if (abs(obj_prev - obj) < bar_tol * (1 + abs(obj_prev))) {
        z <- z_new
        # one last weight refresh (not used further if breaking)
        w_node <- 1 / (abs(z) + bar_eps); if (!is.null(wmax_node)) w_node <- pmin(w_node, wmax_node)
        L_rw   <- build_L1_laplacian(z, lambda1 = lambda1)
        break
      }
      
      # prepare next iteration: refresh both sets of weights from z_new
      z      <- z_new
      w_node <- 1 / (abs(z) + bar_eps); if (!is.null(wmax_node)) w_node <- pmin(w_node, wmax_node)
      L_rw   <- build_L1_laplacian(z, lambda1 = lambda1)
      obj_prev <- obj
    }
    
    Z[j, ] <- z
  }
  
  if (verbose) cat("\nIRLS-L1 finished.\n")
  list(Z = Z, blob_score = blob_score_L2(Z,L))
}


blob_score_L2 <- function(Z, L, eps = 1e-12) {
  # Z is number of fields by number of voxels
  # L: symmetric Laplacian (unnormalized or L_sym), p x p
  
  L_for_eigs <- if (inherits(L, "dsCMatrix")) as(as(L, "generalMatrix"), "CsparseMatrix") else L
  eig_max <- RSpectra::eigs_sym(L_for_eigs, k = 1, which = "LM")$values[1]
  
  p = nrow(L)
  scores = rep(0, nrow(Z))
  for (i in 1:nrow(Z)){
    w   <- as.matrix(abs(scale(Z[i,])))
    s1  <- sum(w)
    s2  <- sum(w * w)
    
    # smoothness
    tv = t(w) %*% L %*% w 
    smooth <- 1 - tv / (eig_max*s2 + eps)
    
    # compactness
    se    <- (s1 * s1) / (s2*p + eps)              # effective support size
    comp <- 1 - se
    
    scores[i] = smooth * comp  
  }
  return(mean(scores))
}
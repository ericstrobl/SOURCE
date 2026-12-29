## ============================================================
## Group Broken Adaptive Ridge
## ============================================================

group_BAR <- function(
    G, H, B0, lambda,
    maxit=300L,
    tol=1e-7,
    threshold=1e-6) {
  
  if (is.infinite(lambda))
    return(0 * B0)
  
  B <- B0
  
  for (iter in seq_len(maxit)) {
    
    # Group-specific coefficient norms
    d <- sqrt(rowSums(B^2))
    
    d[d < threshold] <- 0
    
    # Numerically stable adaptive ridge update
    L <- chol(
      G * tcrossprod(d) +
        diag(lambda, nrow(G))
    )
    
    B1 <- d * backsolve(
      L,
      forwardsolve(t(L), d * H)
    )
    
    B1[rowSums(B1^2) < threshold^2, ] <- 0
    
    if (max(abs(B1 - B)) < tol)
      return(B1)
    
    B <- B1
  }
  
  # Exclude nonconverged fits
  NULL
}


## ============================================================
## Joint group BAR nuisance regression
##
## Z: other source features
## S: target source feature
## Y: multivariate outcome
## N: unpenalized nuisance covariates
## ============================================================

bar_pair_oof <- function(
    Z, S, Y, N,
    foldid,
    lambdas) {
  
  p <- ncol(Z)
  ii <- seq_len(p)
  
  Q <- cbind(1, N)
  
  # Joint response matrix
  A <- cbind(S, Y)
  
  jj <- p + seq_len(ncol(A))
  
  M <- cbind(Z, A)
  
  folds <- sort(unique(foldid))
  
  pred <- matrix(
    NA_real_,
    nrow(A),
    ncol(A)
  )
  
  active <- matrix(
    FALSE,
    p,
    length(folds),
    dimnames=list(
      colnames(Z),
      paste0("fold", folds)
    )
  )
  
  best <- setNames(
    numeric(length(folds)),
    colnames(active)
  )
  
  ## ----------------------------------------------------------
  ## Fit regularization path
  ## ----------------------------------------------------------
  
  fit_path <- function(tr, te, grid) {
    
    # Partial out unpenalized QC using training subjects
    C <- qr.coef(
      qr(Q[tr,,drop=FALSE]),
      M[tr,,drop=FALSE]
    )
    
    # Handle rank-deficient QC designs
    C[is.na(C)] <- 0
    
    baseline <- Q %*% C
    
    V <- M - baseline
    
    # Training-fold standardization
    sc <- apply(
      V[tr,,drop=FALSE],
      2,
      sd
    )
    
    sc[!is.finite(sc) | sc < 1e-10] <- 1
    
    V <- sweep(V, 2, sc, "/")
    
    Ztr <- V[tr,ii,drop=FALSE]
    
    G <- crossprod(Ztr) / length(tr)
    
    H <- crossprod(
      Ztr,
      V[tr,jj,drop=FALSE]
    ) / length(tr)
    
    # Initialization for group BAR
    B0 <- solve(
      G + diag(0.1, p),
      H
    )
    
    lapply(grid, function(lam) {
      
      B <- group_BAR(G, H, B0, lam)
      
      if (is.null(B) || any(!is.finite(B)))
        return(NULL)
      
      # Transform predictions back to original scales
      fit <- baseline[te,jj,drop=FALSE] +
        sweep(
          V[te,ii,drop=FALSE] %*% B,
          2,
          sc[jj],
          "*"
        )
      
      list(
        pred=fit,
        active=rowSums(B^2) > 0
      )
    })
  }
  
  ## ----------------------------------------------------------
  ## Outer cross-fitting and inner lambda selection
  ## ----------------------------------------------------------
  
  for (f in folds) {
    
    tr <- which(foldid != f)
    te <- which(foldid == f)
    
    loss <- numeric(length(lambdas))
    
    for (g in setdiff(folds, f)) {
      
      train <- tr[foldid[tr] != g]
      valid <- which(foldid == g)
      
      fits <- fit_path(
        train,
        valid,
        lambdas
      )
      
      loss <- loss + vapply(
        fits,
        function(m) {
          
          if (is.null(m))
            return(Inf)
          
          sum(
            (A[valid,,drop=FALSE] - m$pred)^2
          )
        },
        numeric(1)
      )
    }
    
    # Refit using the best converged lambda
    for (h in order(loss)) {
      
      if (!is.finite(loss[h]))
        next
      
      fit <- fit_path(
        tr,
        te,
        lambdas[h]
      )[[1L]]
      
      if (is.null(fit))
        next
      
      pred[te,] <- fit$pred
      
      active[,f] <- fit$active
      
      best[f] <- lambdas[h]
      
      break
    }
    
    if (any(!is.finite(pred[te,,drop=FALSE]))) {
      stop(
        "No valid BAR fit for ",
        colnames(S)[1],
        " in fold ",
        f
      )
    }
  }
  
  list(
    S=pred[,1,drop=FALSE],
    Y=pred[,-1,drop=FALSE],
    selected=active,
    tuning=best
  )
}


## ============================================================
## Westfall-Young step-down minP
## ============================================================

stepdown_minP <- function(Tobs, Tperm) {
  
  stopifnot(
    ncol(Tperm) == length(Tobs),
    all(is.finite(Tobs)),
    all(is.finite(Tperm))
  )
  
  L <- nrow(Tperm) + 1L
  
  # Observed permutation ranks
  hits <- vapply(
    seq_along(Tobs),
    function(j) {
      1 + sum(Tperm[,j] >= Tobs[j])
    },
    numeric(1)
  )
  
  ord <- order(hits)
  
  best <- rep(L, L)
  
  adj <- numeric(length(Tobs))
  
  # Reverse cumulative minimum permutation ranks
  for (j in rev(ord)) {
    
    r <- rank(
      -c(Tobs[j], Tperm[,j]),
      ties.method="max"
    )
    
    best <- pmin(best, r)
    
    adj[j] <- mean(best <= hits[j])
  }
  
  # Enforce step-down monotonicity
  adj[ord] <- cummax(adj[ord])
  
  setNames(adj, names(Tobs))
}


## ============================================================
## Group BAR + DML + 1D CCA + step-down minP
## ============================================================

run_DML_BAR <- function(
    S, Y, N=NULL,
    nperm=100000L,
    seed=1L,
    lambdas=c(10^seq(-3,0,length.out=16), Inf),
    folds=5L) {
  
  set.seed(seed)
  
  S <- as.matrix(S)
  Y <- as.matrix(Y)
  
  N <- if (is.null(N)) {
    matrix(0, nrow(S), 0)
  } else {
    as.matrix(N)
  }
  
  stopifnot(
    nrow(S) == nrow(Y),
    nrow(S) == nrow(N),
    nperm >= 1L,
    ncol(S) >= 2L,
    folds >= 3L,
    length(lambdas) > 0L,
    all(lambdas > 0)
  )
  
  ## ----------------------------------------------------------
  ## Complete observations
  ## ----------------------------------------------------------
  
  ok <- complete.cases(S, Y, N)
  
  S <- S[ok,,drop=FALSE]
  Y <- Y[ok,,drop=FALSE]
  N <- N[ok,,drop=FALSE]
  
  n <- nrow(S)
  K <- ncol(S)
  q <- ncol(Y)
  
  stopifnot(
    n >= folds,
    all(is.finite(S)),
    all(is.finite(Y)),
    all(is.finite(N))
  )
  
  if (is.null(colnames(S)))
    colnames(S) <- paste0("IC", seq_len(K))
  
  if (is.null(colnames(Y)))
    colnames(Y) <- paste0("Y", seq_len(q))
  
  ids <- colnames(S)
  
  stopifnot(!anyDuplicated(ids))
  
  # Identical outer folds across sources
  foldid <- sample(
    rep(seq_len(folds), length.out=n)
  )
  
  R <- matrix(
    NA_real_, n, K,
    dimnames=list(rownames(S), ids)
  )
  
  alpha <- marginal_cor <- matrix(
    NA_real_, K, q,
    dimnames=list(ids, colnames(Y))
  )
  
  U <- Gi <- selected <- tuning <-
    setNames(vector("list", K), ids)
  
  rho2 <- numeric(K)
  
  ## ----------------------------------------------------------
  ## Cross-fitted group BAR residuals and observed CCA
  ## ----------------------------------------------------------
  
  for (j in seq_len(K)) {
    
    cat("\rSource", j, "of", K)
    
    rr <- bar_pair_oof(
      Z=S[,-j,drop=FALSE],
      S=S[,j,drop=FALSE],
      Y=Y,
      N=N,
      foldid=foldid,
      lambdas=lambdas
    )
    
    # Target source residual
    r <- S[,j] - rr$S[,1]
    
    sr <- sd(r)
    
    if (!is.finite(sr) || sr == 0)
      stop("Invalid residual variance for ", ids[j])
    
    r <- (r - mean(r)) / sr
    
    # Outcome residuals
    u <- scale(
      Y - rr$Y,
      center=TRUE,
      scale=FALSE
    )
    
    R[,j] <- r
    U[[j]] <- u
    
    # One-dimensional CCA
    Gi[[j]] <- MASS::ginv(
      crossprod(u)/(n-1)
    )
    
    cj <- drop(
      crossprod(u,r)/(n-1)
    )
    
    alpha[j,] <- drop(
      Gi[[j]] %*% cj
    )
    
    rho2[j] <- sum(
      cj * alpha[j,]
    ) / var(r)
    
    # Symptom-specific residual correlations
    marginal_cor[j,] <- cor(r,u)
    
    # Group BAR diagnostics
    selected[[j]] <- rr$selected
    tuning[[j]] <- rr$tuning
  }
  
  cat("\n")
  
  rho2 <- setNames(
    pmax(0, pmin(1, rho2)),
    ids
  )
  
  ## ----------------------------------------------------------
  ## Synchronized within-fold permutations
  ##
  ## Process in batches to reduce memory consumption.
  ## ----------------------------------------------------------
  
  Tperm <- matrix(
    0,
    nperm,
    K,
    dimnames=list(NULL,ids)
  )
  
  groups <- split(seq_len(n), foldid)
  
  vr <- apply(R, 2, var)
  
  for (start in seq.int(1L, nperm, by=1000L)) {
    
    b <- start:min(nperm, start+999L)
    
    idx <- matrix(
      0L,
      n,
      length(b)
    )
    
    # Same permutation for every source
    for (h in seq_along(b)) {
      
      for (ii in groups) {
        idx[ii,h] <- ii[sample.int(length(ii))]
      }
    }
    
    for (j in seq_len(K)) {
      
      Rp <- matrix(
        R[,j][idx],
        nrow=n
      )
      
      C <- crossprod(
        U[[j]],
        Rp
      ) / (n-1)
      
      Tperm[b,j] <- colSums(
        C * (Gi[[j]] %*% C)
      ) / vr[j]
    }
  }
  
  Tperm[] <- pmax(0, pmin(1, Tperm))
  
  ## ----------------------------------------------------------
  ## Raw permutation p-values and step-down minP
  ## ----------------------------------------------------------
  
  p <- vapply(
    seq_len(K),
    function(j) {
      (1 + sum(Tperm[,j] >= rho2[j])) /
        (nperm + 1)
    },
    numeric(1)
  )
  
  p_FWER <- stepdown_minP(
    rho2,
    Tperm
  )
  
  names(p) <- names(p_FWER) <- ids
  
  ## ----------------------------------------------------------
  ## Return fitted quantities
  ## ----------------------------------------------------------
  
  list(
    alpha=alpha,
    
    marginal_cor=marginal_cor,
    raw_cor=cor(S,Y),
    
    rho=sqrt(rho2),
    rho2=rho2,
    
    p=p,
    p_FWER=p_FWER,
    
    R=R,
    foldid=foldid,
    Tperm=Tperm,
    keep=ok,
    
    selected=selected,
    tuning=tuning,
    lambdas=lambdas
  )
}


## ============================================================
## Compatibility with existing comparator algorithms
## ============================================================

DML_CCA <- function(
    S, Y, N=NULL,
    folds=5L,
    nperm=100000L,
    seed=1L) {
  
  run_DML_BAR(
    S=S,
    Y=Y,
    N=N,
    folds=folds,
    nperm=nperm,
    seed=seed
  )
}
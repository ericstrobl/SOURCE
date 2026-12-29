## ============================================================
## Automatic Local_Graph_C1 thresholding
##
## M: source-by-voxel root-proximity maps
## A: symmetric binary six-neighbor adjacency
## ============================================================

local_graph_c1 <- function(M, A, e=summary(A)) {
  
  p <- ncol(M)
  
  stopifnot(
    nrow(A) == p,
    ncol(A) == p,
    all(is.finite(M)),
    all(M >= 0)
  )
  
  # Store each undirected edge once
  i <- e$i[e$i < e$j]
  j <- e$j[e$i < e$j]
  
  d <- as.numeric(Matrix::rowSums(A))
  D <- sum(d)
  
  k <- as.numeric(seq_len(p))
  
  stopifnot(
    D > 0,
    D == 2*length(i)
  )
  
  out <- M
  
  cut <- pct <- score <- setNames(
    numeric(nrow(M)),
    rownames(M)
  )
  
  for (a in seq_len(nrow(M))) {
    
    z <- M[a,]
    
    ## --------------------------------------------------------
    ## Local spatial evidence
    ## --------------------------------------------------------
    
    s <- z * as.numeric(A %*% z) /
      pmax(d,1)
    
    o <- order(s, decreasing=TRUE)
    r <- order(o)
    
    ## --------------------------------------------------------
    ## Internal edges and graph boundary
    ## --------------------------------------------------------
    
    inside <- cumsum(
      tabulate(
        pmax(r[i],r[j]),
        nbins=p
      )
    )
    
    v <- cumsum(d[o])
    
    boundary <- v - 2*inside
    
    ## --------------------------------------------------------
    ## Explained variance
    ## --------------------------------------------------------
    
    y <- z - mean(z)
    
    h <- cumsum(y[o])
    
    B <- p*h^2 /
      (k*(p-k)*sum(y^2))
    
    ## --------------------------------------------------------
    ## Spatial coherence
    ## --------------------------------------------------------
    
    G <- 1 - boundary * (
      D/(v*(D-v))
    )
    
    ## --------------------------------------------------------
    ## Joint objective
    ## --------------------------------------------------------
    
    J <- B * pmax(G,0)
    
    # Evaluate distinct attainable thresholds
    valid <- !duplicated(
      s[o],
      fromLast=TRUE
    ) &
      s[o] > 0 &
      k < p &
      h > 0
    
    J[!valid | !is.finite(J)] <- 0
    
    b <- which.max(J)
    
    score[a] <- J[b]
    
    cut[a] <- if (J[b] > 0)
      s[o[b]] else Inf
    
    pct[a] <- if (J[b] > 0)
      mean(s < cut[a]) else NA_real_
    
    ## --------------------------------------------------------
    ## C1: remove isolated voxels
    ## --------------------------------------------------------
    
    keep <- s >= cut[a]
    
    keep <- keep &
      as.numeric(A %*% as.numeric(keep)) > 0
    
    # Preserve original SOURCE magnitudes
    out[a,] <- z * keep
  }
  
  list(
    maps=out,
    thresholds=cut,
    percentiles=pct,
    scores=score
  )
}
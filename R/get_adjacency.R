library(Matrix)

## ------------------------------------------------------------------
## Weighted 26-neighbor Laplacian (sigma = 1 in voxel units)
## Gray-matter mask aware; returns L (unnormalized),
## L_sym (symmetric normalized), and L_rw (random-walk normalized).
## ------------------------------------------------------------------

get_adjacency <- function(dims,voxel_idx){
  # Dimensions
  X <- dims[1]; Y <- dims[2]; Z <- dims[3]
  n_vox <- X * Y * Z
  
  # (Optional) gray-matter mask: logical vector of length n_vox (TRUE = keep)
  # If you already have a mask, assign it to gm_mask before running.
  gm_mask <- rep(FALSE, n_vox)
  gm_mask[voxel_idx] = TRUE
  
  
  # --- sanity checks
  stopifnot(is.logical(gm_mask), length(gm_mask) == n_vox)
  
  # Grid and index mapping
  to_idx <- function(x, y, z) {
    (x - 1) + (y - 1) * X + (z - 1) * X * Y + 1L
  }
  grid <- expand.grid(x = 1:X, y = 1:Y, z = 1:Z)
  grid$idx <- to_idx(grid$x, grid$y, grid$z)
  
  # Keep only masked voxels; compact index mapping
  keep_vox_idx <- which(gm_mask)
  n_keep <- length(keep_vox_idx)
  old2new <- integer(n_vox); old2new[keep_vox_idx] <- seq_len(n_keep)
  
  # All neighbor offsets in 3x3x3 (exclude center)
  offsets <- as.matrix(expand.grid(dx = -1:1, dy = -1:1, dz = -1:1))
  offsets <- offsets[rowSums(abs(offsets)) != 0, , drop = FALSE]  # 26 rows
  
  # Weights with sigma = 1 (voxel units): w = exp(-d^2 / 2)
  d_sq <- rowSums(offsets^2)
  w_off <- exp(-d_sq / 2)
  
  # Storage for edges (masked index space; keep only upper triangle)
  edges_i <- integer(0)
  edges_j <- integer(0)
  edges_w <- numeric(0)
  
  # Build weighted edges, honoring bounds and mask
  for (o in seq_len(nrow(offsets))) {
    dx <- offsets[o, 1]; dy <- offsets[o, 2]; dz <- offsets[o, 3]
    nx <- grid$x + dx; ny <- grid$y + dy; nz <- grid$z + dz
    
    inb <- (nx >= 1L & nx <= X) & (ny >= 1L & ny <= Y) & (nz >= 1L & nz <= Z)
    if (!any(inb)) next
    
    src_idx_old <- grid$idx[inb]
    dst_idx_old <- to_idx(nx[inb], ny[inb], nz[inb])
    
    # both endpoints must be inside the mask
    mkeep <- gm_mask[src_idx_old] & gm_mask[dst_idx_old]
    if (!any(mkeep)) next
    
    src_new <- old2new[src_idx_old[mkeep]]
    dst_new <- old2new[dst_idx_old[mkeep]]
    
    # avoid duplicates; store only upper triangle
    keep_pair <- src_new < dst_new
    if (!any(keep_pair)) next
    
    edges_i <- c(edges_i, src_new[keep_pair])
    edges_j <- c(edges_j, dst_new[keep_pair])
    edges_w <- c(edges_w, rep.int(w_off[o], sum(keep_pair)))
  }
  
  # Symmetric weighted adjacency: pass only upper triangle once
  W <- sparseMatrix(
    i = edges_i,
    j = edges_j,
    x = edges_w,
    dims = c(n_keep, n_keep),
    symmetric = TRUE
  )
  
  # Degree vector and diagonal
  deg_vec <- Matrix::rowSums(W)
  D <- Diagonal(x = as.numeric(deg_vec))
  
  # Unnormalized Laplacian
  L <- D - W
  
  # --- Normalized Laplacians ---
  
  # Symmetric normalized: L_sym = I - D^{-1/2} W D^{-1/2}
  deg_sqrt_inv <- 1 / sqrt(pmax(deg_vec, .Machine$double.eps))
  D_mhalf <- Diagonal(x = as.numeric(deg_sqrt_inv))
  L_sym <- Diagonal(n_keep) - (D_mhalf %*% W %*% D_mhalf)
  
  return(list(L=L,L_sym = L_sym))
}
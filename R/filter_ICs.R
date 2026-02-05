require(data.table)

# --- 1) GM-edge from a binary GM mask volume (same grid as ICA) ---
gm_edge_from_mask <- function(gm_vol) {
  dims <- dim(gm_vol)
  pad <- array(FALSE, dims + 2L)
  pad[2:(dims[1]+1), 2:(dims[2]+1), 2:(dims[3]+1)] <- gm_vol
  cnt <- array(0L, dims)
  for (s in list(c(1,0,0), c(-1,0,0), c(0,1,0), c(0,-1,0), c(0,0,1), c(0,0,-1))) {
    cnt <- cnt + pad[(2+s[1]):(dims[1]+1+s[1]),
                     (2+s[2]):(dims[2]+1+s[2]),
                     (2+s[3]):(dims[3]+1+s[3])]
  }
  interior <- gm_vol & (cnt == 6)
  gm_vol & !interior  # edge band
}

# --- 2) Temporal helpers ---
hf_frac <- function(x, TR, cutoff = 0.10) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  n <- length(x); if (n < 8 || !is.finite(TR) || TR <= 0) return(NA_real_)
  x <- x - mean(x)
  
  # Optional: taper to reduce leakage (comment out if you prefer raw)
  # w <- 0.5 - 0.5*cos(2*pi*(0:(n-1))/(n-1))  # Hann window
  # x <- x * w
  
  X  <- fft(x)
  P2 <- (Mod(X)^2) / n             # two-sided power
  fs <- 1/TR
  m  <- floor(n/2)                  # index of Nyquist bin for one-sided
  
  # Unique positive frequencies up to Nyquist (exclude DC bin 0)
  freqs <- (1:m) * (fs / n)
  if (n %% 2 == 0) {
    # even n: Nyquist bin is unique; double the others
    P1 <- c(2*P2[2:m], P2[m+1])
  } else {
    # odd n: no Nyquist bin; double all positive bins
    P1 <- 2*P2[2:(m+1)]
  }
  
  num <- sum(P1[freqs > cutoff], na.rm = TRUE)
  den <- sum(P1, na.rm = TRUE)
  if (!is.finite(den) || den <= 0) return(NA_real_)
  num / den
}

# --- 3) Main scorer ---
score_ics_gm_edge_temporal <- function(S, gm_edge_flat,
                                       TC_list = NULL, FD_list = NULL, TR = NULL,
                                       top_pct = 0.10) {
  stopifnot(is.matrix(S), is.logical(gm_edge_flat))
  p <- nrow(S); K <- ncol(S); 
  stopifnot(length(gm_edge_flat) == p)
  # z-score maps so top-|z| is comparable
  S <- scale(S, center = TRUE, scale = apply(S, 2, sd) + 1e-8)
  kkeep <- max(1L, floor(top_pct * p))
  
  gm_edge_frac <- numeric(K)
  for (k in 1:K) {
    idx <- order(abs(S[, k]), decreasing = TRUE)[seq_len(kkeep)]
    gm_edge_frac[k] <- mean(gm_edge_flat[idx])
  }
  
  hf_med <- fd_med <- rep(NA_real_, K)
  if (!is.null(TC_list)) {
    nsub <- length(TC_list)
    if (is.null(TR)) stop("Provide TR when using TC_list")
    if (length(TR) == 1L) TR <- rep(TR, nsub)
    use_fd <- !is.null(FD_list) && length(FD_list) == nsub
    
    for (k in 1:K) {
      hf_vals <- fd_vals <- c()
      for (i in 1:nsub) {
        tc <- TC_list[[i]]
        if (is.null(tc) || !is.matrix(tc) || ncol(tc) < k) next
        v <- tc[, k]
        hf_vals <- c(hf_vals, hf_frac(v, TR[i]))
        if (use_fd && !is.null(FD_list[[i]])) {
          fd <- FD_list[[i]]
          n <- min(length(v), length(fd))
          if (n > 5) fd_vals <- c(fd_vals, abs(suppressWarnings(cor(v[1:n], fd[1:n], use="pairwise"))))
        }
      }
      hf_med[k] <- if (length(hf_vals)) median(hf_vals, na.rm = TRUE) else NA_real_
      fd_med[k] <- if (length(fd_vals)) median(fd_vals, na.rm = TRUE) else NA_real_
    }
  }
  
  data.frame(comp = 1:K,
             gm_edge_frac = gm_edge_frac,
             hf_med = hf_med,
             fd_med = fd_med,
             stringsAsFactors = FALSE)
}

top_frac_in_mask <- function(S, mask_flat, top_pct = 0.10) {
  # S: p x K spatial maps
  # mask_flat: logical length p
  stopifnot(is.matrix(S), is.logical(mask_flat), length(mask_flat) == nrow(S))
  p <- nrow(S); K <- ncol(S)
  S <- scale(S, center = TRUE, scale = apply(S, 2, sd) + 1e-8)
  kkeep <- max(1L, floor(top_pct * p))
  out <- numeric(K)
  for (k in 1:K) {
    idx <- order(abs(S[, k]), decreasing = TRUE)[seq_len(kkeep)]
    out[k] <- mean(mask_flat[idx])
  }
  out
}
  
filter_ICs <- function(raw_sources, subs, n_t, base_dir,
                       gm_group, voxel_idx,
                       X_smoothed,
                       csf_group = NULL, csf_voxel_idx = NULL, csf_max_frac = 0.30,
                       mixing_matrix = NULL, train_rows = 1:nrow(X_smoothed)) {

  # GM edge (existing)
  gm_edge_flat <- as.vector(gm_edge_from_mask(gm_group))[voxel_idx]

  n_rows <- 1L
  TC_list <- list(); FD_list <- list()
  for (i in seq_along(subs)) {
    s <- subs[i]
    rows <- n_rows:(n_rows + n_t[i] - 1L)
    TC_list[[i]] <- raw_sources[rows, , drop = FALSE]

    tsv_glob  <- file.path(base_dir, s, "func", sprintf("%s_*desc-confounds_timeseries.tsv", s))
    tsv_files <- Sys.glob(tsv_glob)
    cf <- fread(tsv_files[1], sep = "\t", data.table = FALSE,
                na.strings = c("n/a","NA","NaN",""))
    FD <- as.numeric(cf$framewise_displacement)
    FD[is.na(FD)] <- 0
    FD_list[[i]] <- FD

    n_rows <- n_rows + n_t[i]
  }

  K <- ncol(raw_sources)
  mixing_matrix <- solve(crossprod(raw_sources) + diag(1e-8, K)) %*%
    t(big_cprodMat(X_smoothed, raw_sources, ind.row = train_rows))

  # spatial maps (p x K) on GM voxel order
  S_maps <- t(mixing_matrix)  # p x K

  scores <- score_ics_gm_edge_temporal(S_maps, gm_edge_flat, TC_list, FD_list, TR = 2, top_pct = 0.10)

  # --- NEW: CSF-overlap score (minimal) ---
  scores$csf_frac <- NA_real_
  if (!is.null(csf_group) && !is.null(csf_voxel_idx)) {
    csf_flat <- (voxel_idx %in% csf_voxel_idx)   # logical, length = length(voxel_idx)
    scores$csf_frac <- top_frac_in_mask(S_maps, csf_flat, top_pct = 0.10)
  }

  # edge enrichment (existing)
  edge_base <- mean(gm_edge_flat)
  scores$gm_edge_enrich <- scores$gm_edge_frac / max(edge_base, 1e-8)

  # --- UPDATED keep rule: add CSF constraint ---
  keep_idx <- with(scores, which(
    (gm_edge_enrich <= 1.20) &
      (is.na(hf_med) | hf_med <= 0.50) &
      (is.na(fd_med) | fd_med <= 0.20) &
      (is.na(csf_frac) | csf_frac <= csf_max_frac)
  ))
  drop_idx <- setdiff(seq_len(nrow(scores)), keep_idx)

  return(list(keep_idx = keep_idx, drop_idx = drop_idx, scores = scores))
}

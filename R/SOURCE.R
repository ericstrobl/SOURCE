SOURCE <- function(proc, 
                   ques_mat,
                   num_nuis,
                   bold_path,
                   k = 100,
                   ncor = 1,
                   band = c(0.01, 0.10),
                   TR = 2) {
  # ---------------------------------------------------------------------------
  # SOURCE: train/test run
  # Inputs:
  #   proc: output list from preprocess1_BSNIP2_CSF() plus train_idx/test_idx
  #   ques_mat: matrix whose rows correspond to patients and whose columns, in order, contain subject IDs, between-subject nuisance variables, and item-level questionnaire responses
  #   num_nuis: number of between-subject nuisance variables in quest_mat
  #   k: number of independent sources (default = 100)
  #   ncor: number of severity scores to extract (default = 1)
  #   band: ALFF frequency band (default = 0.01 - 0.1 Hz)
  #   TR: repetition time (default = 2 seconds)
  # ---------------------------------------------------------------------------
  
  time <- proc.time()
  
  X_smoothed <- proc$X_smoothed
  n_t <- proc$n_t
  subs <- proc$subs
  voxel_idx <- proc$voxel_idx
  X <- proc$X
  base_dir <- proc$base_dir
  bold_path <- proc$bold_path
  gmmask_path <- proc$gmmask_path
  csfmask_path <- proc$csfmask_path
  dims <- proc$dims
  fwhm <- proc$fwhm
  voxel_size <- proc$voxel_size
  
  gm_group <- readNIfTI("group_GMmask_3mm.nii", reorient = FALSE) > 0
  voxel_idx <- readRDS("group_GMmask_voxel_idx.rds")  # linear indices into gm_group array
  
  train_idx <- proc$train_idx
  test_idx  <- proc$test_idx
  
  # Map subjects -> row ranges in concatenated X_smoothed
  row_start <- 1L
  rows_by_sub <- vector("list", length(subs))
  
  for (i in seq_along(subs)) {
    rows_by_sub[[i]] <- row_start:(row_start + n_t[i] - 1L)
    row_start <- row_start + n_t[i]
  }
  
  train_rows <- unlist(rows_by_sub[train_idx])
  test_rows  <- unlist(rows_by_sub[test_idx])
  
  # ---------------------------------------------------------------------------
  # Stage 1: Recover latent sources (SVD -> whitening -> ICA)
  # ---------------------------------------------------------------------------
  print("Running SVD")
  
  SVD <- big_randomSVD(
    X_smoothed,
    fun.scaling = big_scale(center = FALSE, scale = FALSE),
    k = 2*k,
    ind.row = train_rows,
    verbose = FALSE
  )
  save(file = "SVD_centered_GM_detrended.RData", SVD)
  
  print("Running ICA, then filtering")
  
  whitener <- sweep(SVD$v, 2, sqrt(length(train_rows) - 1) / SVD$d, FUN = "*")
  
  Z      <- big_prodMat(X_smoothed, whitener, ind.row = train_rows)
  Z_test <- big_prodMat(X_smoothed, whitener, ind.row = test_rows)
  
  ICA <- icaimax(Z[, 1:k], nc = k, maxit = 10000, fun = "ext", signswitch = TRUE)
  
  save(SVD, Z, ICA, voxel_idx, file = "SVD_ICA_GM_detrended.RData")
  
  # ---- Project each original row exactly once (bootstrap-safe stitching) ----
  sources <- matrix(NA_real_, nrow = nrow(X_smoothed), ncol = k)
  
  tr_u   <- sort(unique(train_rows))
  te_u   <- sort(unique(test_rows))
  rest_u <- setdiff(seq_len(nrow(X_smoothed)), union(tr_u, te_u))
  
  if (length(tr_u) > 0) {
    Z_u <- big_prodMat(X_smoothed, whitener, ind.row = tr_u)
    sources[tr_u, ] <- Z_u[, 1:k, drop = FALSE] %*% t(ICA$W)
  }
  if (length(te_u) > 0) {
    Z_u <- big_prodMat(X_smoothed, whitener, ind.row = te_u)
    sources[te_u, ] <- Z_u[, 1:k, drop = FALSE] %*% t(ICA$W)
  }
  if (length(rest_u) > 0) {
    Z_u <- big_prodMat(X_smoothed, whitener, ind.row = rest_u)
    sources[rest_u, ] <- Z_u[, 1:k, drop = FALSE] %*% t(ICA$W)
  }
  
  # Filter ICA components
  csf_group     <- readNIfTI("group_CSFmask_3mm.nii", reorient = FALSE) > 0
  csf_voxel_idx <- readRDS("group_CSFmask_voxel_idx.rds")
  
  filtered <- filter_ICs(
    sources[train_rows, ], subs[train_idx], n_t[train_idx], base_dir,
    gm_group, voxel_idx,
    X_smoothed, train_rows = train_rows,
    csf_group = csf_group, csf_voxel_idx = csf_voxel_idx, csf_max_frac = 0.30
  )
  
  sources <- sources[, filtered$keep_idx, drop = FALSE]
  
  # ---------------------------------------------------------------------------
  # Stage 2: Compute source-to-voxel associations
  #   - Unconditional correlations: W
  #   - Conditional correlations given neighborhood proxy: theta
  # ---------------------------------------------------------------------------
  print("computing unconditional correlations")
  
  W <- matrix(0, ncol(sources), ncol(X_smoothed))
  for (i in 1:ncol(X_smoothed)) {
    W[, i] <- cor(sources[train_rows, , drop = FALSE], X_smoothed[train_rows, i])
  }
  save(W, file = "W_GM_presmoothed_keepidx_detrended_SOURCE.RData")
  
  time_Direct <- proc.time()
  print("computing conditional correlations")
  
  # Approximate local confounding using center-excluded Gaussian neighborhood
  sigma <- fwhm_to_sigma(fwhm = fwhm, voxel_size = voxel_size)  # must match smoothing call above
  
  vol <- as.cimg(array(0, dims), x = dims[1], y = dims[2], z = dims[3], cc = 1)
  cx <- floor(dims[1] / 2) + 1
  cy <- floor(dims[2] / 2) + 1
  cz <- floor(dims[3] / 2) + 1
  vol[cx, cy, cz, 1] <- 1
  
  blur <- isoblur(vol, sigma)
  w0 <- as.numeric(blur[cx, cy, cz, 1])
  
  theta <- matrix(0, ncol(sources), ncol(X_smoothed))
  n <- nrow(sources)
  
  for (i in 1:ncol(X_smoothed)) {
    
    # N_i(t) = (X~_i(t) - w0*X_i(t)) / (1 - w0)  -- center-excluded neighborhood proxy
    neigh_i <- as.matrix((X_smoothed[train_rows, i] - w0 * X[train_rows, i]) / (1 - w0))
    
    # Residualize sources and voxel on neighborhood proxy
    Ft <- lm.fit(neigh_i, sources[train_rows, , drop = FALSE])$residuals
    y  <- lm.fit(neigh_i, X_smoothed[train_rows, i])$residuals
    
    theta[, i] <- cor(Ft, y)
  }
  
  save(file = "theta_smoothFirst_GM_cov_keepidx_detrended_SOURCE.RData", theta)
  
  # ---------------------------------------------------------------------------
  # Stage 2b: Combine W and theta with spatial regularization (IRLS / blobscore tuning)
  # ---------------------------------------------------------------------------
  print("perform unconditional and conditional correlation-based regression")
  
  L_sym <- get_adjacency(dims, voxel_idx)$L_sym
  reg_mod <- tune_lambda_by_blobscore(W, theta, L_sym)
  
  save(file = "mod_Lsym_keepidx_detrended_SOURCE.RData", reg_mod)
  
  time_Direct <- (proc.time() - time_Direct)[3]
  
  # ---------------------------------------------------------------------------
  # Stage 3: Create subject-level source summaries + run SCORE (symptom axis learning)
  # ---------------------------------------------------------------------------
  print("Creating subject-specific features from sources")
  
  QC <- matrix(0, length(subs), num_nuis+3)
  Ys <- matrix(0, length(subs), ncol(ques_mat)-(num_nuis+1))
  ALFF_hat <- matrix(0, length(subs), ncol(sources))
  
  row_start <- 1L
  for (i in seq_along(subs)) {
    
    # For tSNR and other QC, reload masked voxel matrix (time x vox)
    M <- get_flattened_masked(bold_path(subs[i]), voxel_idx)
    nr <- nrow(M)
    
    nt <- n_t[i]
    rows <- row_start:(row_start + nt - 1)
    
    # Subject-level driver summary from sources (ALFF of each IC time course)
    ALFF_hat[i, ] <- log(compute_alff(sources[rows, ], TR = TR, band = band))
    
    # --- QC covariates (dataset-specific assumptions about PANSS file) ---
    ip <- which(ques_mat[, 1] == as.numeric(substr(subs[i], start = 5, nchar(subs[i]))))
    
    QC[i, 1:num_nuis] <- ques_mat[ip,2:(num_nuis+1)]              # age
    
    # Motion/outlier summaries from TSV
    tsv_glob <- file.path(base_dir, subs[i], "func",
                          sprintf("%s_*desc-confounds_timeseries.tsv", subs[i]))
    tsv_file <- Sys.glob(tsv_glob)
    
    QC[i, (num_nuis+1):(num_nuis+2)] <- qc_min(tsv_file)  # mean FD, percent motion outliers
    
    # tSNR
    QC[i, num_nuis+3] <- tsnr_median(M)
    
    # Item-level outcomes
    Ys[i, ] <- ques_mat[ip,(num_nuis+2):ncol(ques_mat)]
    
    row_start <- row_start + nt
  }
  
  save(Ys, QC, ALFF_hat, file = "Y_QC_m_detrended_SOURCE.RData")
  
  # ---------------------------------------------------------------------------
  # SCORE fitting (train only) + leakage-free test prediction
  # ---------------------------------------------------------------------------
  time_SCORE <- proc.time()
  print("Running SCORE")
  
  X_train <- ALFF_hat[train_idx, , drop = FALSE]
  N_train <- QC[train_idx, , drop = FALSE]
  Y_train <- Ys[train_idx, , drop = FALSE]
  
  score_mod <- CV_SCORE_noleak(
    Y = Y_train,
    X = X_train,
    N = N_train,
    k = ncor,
    rule = "max",
    lambdas = c(1, 1/2, 1/4, 1/8, 1/16),
    folds = make_folds_leverage(X_train)
  )
  
  test_eval <- predict_SCORE(
    score_mod = score_mod,
    X = ALFF_hat, Y = Ys, N = QC,
    train_idx = train_idx,
    test_idx  = test_idx
  )
  
  time_SCORE <- (proc.time() - time_SCORE)[3]
  
  
  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  return(list(
    score_mod = score_mod,
    sources = sources,
    test_cors = test_eval$cor,
    time_Direct = time_Direct,
    time_SCORE = time_SCORE,
    reg_mod = reg_mod
  ))
}

SOURCE <- function(proc, k = 100, ncor = 1) {
  # ---------------------------------------------------------------------------
  # SOURCE: train/test run
  # Inputs:
  #   proc: output list from preprocess1_BSNIP2_CSF() plus train_idx/test_idx
  #   k: number of independent sources
  #   ncor: number of severity scores to extract
  # ---------------------------------------------------------------------------

  time <- proc.time()

  X_smoothed <- proc$X_smoothed
  n_t <- proc$n_t
  subs <- proc$subs
  voxel_idx <- proc$voxel_idx
  X <- proc$X
  base_dir <- proc$base_dir

  # ---------------------------------------------------------------------------
  # Dataset-specific artifacts (BSNIP2)
  # ---------------------------------------------------------------------------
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
  save(file = "SVD_BSNIP2_centered_GM_detrended.RData", SVD)

  print("Running ICA, then filtering")

  whitener <- sweep(SVD$v, 2, sqrt(length(train_rows) - 1) / SVD$d, FUN = "*")

  Z      <- big_prodMat(X_smoothed, whitener, ind.row = train_rows)
  Z_test <- big_prodMat(X_smoothed, whitener, ind.row = test_rows)

  ICA <- icaimax(Z[, 1:k], nc = k, maxit = 10000, fun = "ext", signswitch = TRUE)

  save(SVD, Z, ICA, voxel_idx, file = "BSNIP2_SVD_ICA_GM_detrended.RData")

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

  # Filter ICA components (user-defined helper)
  filtered <- filter_ICs(
    sources[train_rows, ],
    subs[train_idx],
    n_t[train_idx],
    base_dir,
    gm_group,
    voxel_idx,
    X_smoothed,
    train_rows = train_rows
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
  save(W, file = "BSNIP2_W_GM_presmoothed_keepidx_detrended_SOURCE.RData")

  time_Direct <- proc.time()
  print("computing conditional correlations")

  # Approximate local confounding using center-excluded Gaussian neighborhood
  sigma <- fwhm_to_sigma(fwhm = 6, voxel_size = 3)  # must match smoothing call above

  dims <- c(60, 72, 60)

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

  save(file = "BSNIP2_theta_smoothFirst_GM_cov_keepidx_detrended_SOURCE.RData", theta)

  # ---------------------------------------------------------------------------
  # Stage 2b: Combine W and theta with spatial regularization (IRLS / blobscore tuning)
  # ---------------------------------------------------------------------------
  print("perform unconditional and conditional correlation-based regression")

  L_sym <- get_adjacency(c(60, 72, 60), voxel_idx)$L_sym
  reg_mod <- tune_lambda_by_blobscore(W, theta, L_sym)

  save(file = "mod_Lsym_keepidx_detrended_SOURCE.RData", reg_mod)

  time_Direct <- (proc.time() - time_Direct)[3]

  # ---------------------------------------------------------------------------
  # Stage 3: Create subject-level source summaries + run SCORE (symptom axis learning)
  # ---------------------------------------------------------------------------
  print("Creating subject-specific features from sources")

  PANSS <- read.csv("PANSS_imaging.csv")

  QC <- matrix(0, length(subs), 9)
  Ys <- matrix(0, length(subs), 30)
  ALFF_hat <- matrix(0, length(subs), ncol(sources))

  band <- c(0.01, 0.10)
  TR <- 2

  row_start <- 1L
  bold_path <- function(s) sprintf(
    "C:/Users/EVS98/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold_3mm.nii.gz",
    s, s
  )

  for (i in seq_along(subs)) {

    # For tSNR and other QC, reload masked voxel matrix (time x vox)
    M <- get_flattened_masked(bold_path(subs[i]), voxel_idx)
    nr <- nrow(M)

    nt <- n_t[i]
    rows <- row_start:(row_start + nt - 1)

    # Subject-level driver summary from sources (ALFF of each IC time course)
    ALFF_hat[i, ] <- log(compute_alff(sources[rows, ], TR = TR, band = band))

    # --- QC covariates (dataset-specific assumptions about PANSS file) ---
    ip <- which(PANSS[, 1] == as.numeric(substr(subs[i], start = 5, nchar(subs[i]))))

    QC[i, 1] <- PANSS[ip, 2]              # age
    QC[i, 2] <- (PANSS[ip, 4] == "M") + 0 # sex

    # Site indicators (BSNIP2-specific)
    QC[i, 3] <- (PANSS[ip, 5] == "dallas") + 0
    QC[i, 4] <- (PANSS[ip, 5] == "boston") + 0
    QC[i, 5] <- (PANSS[ip, 5] == "hartford") + 0
    QC[i, 6] <- (PANSS[ip, 5] == "georgia") + 0

    # Motion/outlier summaries from TSV
    tsv_glob <- file.path(base_dir, subs[i], "func",
                          sprintf("%s_*desc-confounds_timeseries.tsv", subs[i]))
    tsv_file <- Sys.glob(tsv_glob)

    QC[i, 7:8] <- qc_min(tsv_file)  # mean FD, percent motion outliers

    # tSNR
    QC[i, 9] <- tsnr_median(M)

    # Item-level outcomes (30 PANSS items)
    Ys[i, ] <- as.matrix(PANSS[ip, 6:35])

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

  score_mod$weights <- c()
  for (i in 1:length(score_mod$best_lambdas)) {
    score_mod$weights <- rbind(score_mod$weights, score_mod$best_models[[i]]$beta)
  }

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

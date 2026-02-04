preprocess1_BSNIP2_CSF <- function() {

  # ---------------------------------------------------------------------------
  # 0) Inputs / subject list
  # ---------------------------------------------------------------------------
  subs <- read.csv("subject_list_GM.csv", header = FALSE)$V1

  # Helper functions for expected file layout (dataset-specific)
  bold_path <- function(s) sprintf(
    "C:/Users/EVS98/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold_3mm.nii.gz",
    s, s
  )
  gmmask_path <- function(s) sprintf(
    "C:/Users/EVS98/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_GMmask_in_bold3mm_thr030.nii.gz",
    s, s
  )

  # ---------------------------------------------------------------------------
  # 1) Build group gray matter (GM) mask
  #    - keep voxels present in >= keep_prop of subjects
  # ---------------------------------------------------------------------------
  print("Constructing group gray matter mask")

  ref_img <- readNIfTI(bold_path(subs[1]), reorient = TRUE)
  dims <- dim(ref_img)[1:3]

  count_mask <- array(0L, dim = dims)

  for (s in subs) {
    m <- readNIfTI(gmmask_path(s), reorient = TRUE)
    stopifnot(all(dim(m)[1:3] == dims))
    count_mask <- count_mask + (m > 0)
  }

  keep_prop <- 0.8
  group_mask <- count_mask >= ceiling(keep_prop * length(subs))

  voxel_idx <- which(group_mask)   # linear indices in dims-space
  n_vox <- length(voxel_idx)

  group_mask_img <- nifti(array(0L, dim = dims))
  group_mask_img[voxel_idx] <- 1L

  writeNIfTI(group_mask_img, filename = "group_GMmask_3mm")
  saveRDS(voxel_idx, file = "group_GMmask_voxel_idx.rds")
  voxel_idx <- readRDS("group_GMmask_voxel_idx.rds")

  # ---------------------------------------------------------------------------
  # 2) Build group CSF mask (same pattern as GM mask)
  # ---------------------------------------------------------------------------
  csfmask_path <- function(s) sprintf(
    "C:/Users/EVS98/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_CSFmask_in_bold3mm_thr070.nii.gz",
    s, s
  )

  print("Constructing group CSF mask")

  count_mask_csf <- array(0L, dim = dims)

  for (s in subs) {
    m <- readNIfTI(csfmask_path(s), reorient = TRUE)
    stopifnot(all(dim(m)[1:3] == dims))
    count_mask_csf <- count_mask_csf + (m > 0)
  }

  group_csf_mask <- count_mask_csf >= ceiling(keep_prop * length(subs))
  csf_voxel_idx <- which(group_csf_mask)

  cat("Group CSF mask voxels:", length(csf_voxel_idx), "\n")

  group_csf_mask_img <- nifti(array(0L, dim = dims))
  group_csf_mask_img[csf_voxel_idx] <- 1L

  writeNIfTI(group_csf_mask_img, filename = "group_CSFmask_3mm")
  saveRDS(csf_voxel_idx, file = "group_CSFmask_voxel_idx.rds")
  csf_voxel_idx <- readRDS("group_CSFmask_voxel_idx.rds")

  # ---------------------------------------------------------------------------
  # 3) Count timepoints per subject (to map subject -> row ranges in concatenated X)
  # ---------------------------------------------------------------------------
  print("Counting number of time points per subject")

  n_rows <- 0L
  n_t <- integer(length(subs))

  for (i in seq_along(subs)) {
    ni <- readNIfTI(bold_path(subs[i]), reorient = TRUE)
    n_t[i] <- dim(ni)[4]
    n_rows <- n_rows + n_t[i]
  }

  save(n_t, n_rows, file = "W_counts.RData")

  # ---------------------------------------------------------------------------
  # 4) Flatten GM-masked BOLD time series across subjects into a file-backed matrix
  #    Then nuisance regress + detrend + scale within-subject
  # ---------------------------------------------------------------------------
  print("Extracting raw brain data, and removing within-subject nuisance variables and scaling within-subject")

  # NOTE: This assumes the file-backed matrix already exists.
  # (You had creation code commented out; leaving as-is.)
  # X <- FBM(n_rows, n_vox, backingfile = "BSNIP2_all3mm_GM")$save()
  X <- big_attach("BSNIP2_all3mm_GM.rds")

  # Extract masked voxels (time x n_voxels) from a 4D NIfTI
  get_flattened_masked <- function(fname, mask_idx) {
    img <- readNIfTI(fname, reorient = TRUE)
    stopifnot(length(dim(img)) == 4)

    nt <- dim(img)[4]
    out <- matrix(0, nrow = nt, ncol = length(mask_idx))

    for (t in seq_len(nt)) {
      out[t, ] <- img[,,,t][mask_idx]
    }
    out
  }

  # Mean time series inside a mask (e.g., CSF mean regressor)
  get_mean_ts_mask <- function(bold_4d, mask_idx) {
    nt <- dim(bold_4d)[4]
    out <- numeric(nt)

    for (t in 1:nt) {
      out[t] <- mean(bold_4d[,,,t][mask_idx], na.rm = TRUE)
    }
    out
  }

  require(data.table)

  row_start <- 1L
  base_dir <- "C:/Users/EVS98/Documents/BSNIP2_preprocessed_FSL"

  for (s in subs) {

    # Read subject 4D image (needed for CSF mean extraction)
    img4d <- readNIfTI(bold_path(s), reorient = TRUE)

    # GM-masked voxel matrix: time x n_vox
    M <- get_flattened_masked(bold_path(s), voxel_idx)
    nr <- nrow(M)

    # --- Load confounds (expects a *desc-confounds_timeseries.tsv)
    tsv_glob <- file.path(base_dir, s, "func",
                          sprintf("%s_*desc-confounds_timeseries.tsv", s))
    tsv_file <- Sys.glob(tsv_glob)
    cf <- suppressWarnings(fread(tsv_file, sep = "\t", data.table = FALSE))

    # Build nuisance matrix (user-defined helper)
    C <- build_confounds_matrix(cf)

    # --- CSF nuisance regressors (mean + first difference) ---
    csf_mean <- scale(get_mean_ts_mask(img4d, csf_voxel_idx))
    csf_d1   <- scale(c(0, diff(as.numeric(csf_mean))))   # optional derivative

    C2 <- cbind(C, csf_mean = csf_mean, csf_d1 = csf_d1)

    # --- Regress nuisance + detrend (linear/quadratic) ---
    M <- regress_out(M, cbind(C2, scale(1:nr), scale((1:nr)^2)))
    M <- scale(M)
    M[is.nan(M)] <- 0

    # Write into file-backed X
    X[row_start:(row_start + nr - 1), ] <- M
    row_start <- row_start + nr

    rm(M, img4d); gc()
  }

  # ---------------------------------------------------------------------------
  # 5) Spatial smoothing (performed in subject-wise blocks)
  # ---------------------------------------------------------------------------
  print("Smoothing the brain")

  # X_smoothed <- FBM(nrow(X), ncol(X), backingfile = "BSNIP2_all3mm_X_smoothed_GM")$save()
  X_smoothed <- big_attach("BSNIP2_all3mm_X_smoothed_GM.rds")

  require(imager)

  row_start <- 1L
  dims <- c(60, 72, 60)  # dataset/grid-specific; used by smooth_flattened_masked()

  for (i in seq_along(subs)) {
    s <- subs[i]
    nt <- n_t[i]
    rows <- row_start:(row_start + nt - 1)

    block <- X[rows, ]  # time x n_vox
    block_sm <- smooth_flattened_masked(
      block, dims, voxel_idx,
      fwhm = 6,
      voxel_size = 3
    )

    X_smoothed[rows, ] <- block_sm
    row_start <- row_start + nt

    rm(block, block_sm); gc()
  }

  # Return everything needed downstream
  return(list(
    X_smoothed = X_smoothed,
    X = X,
    subs = subs,
    n_t = n_t,
    voxel_idx = voxel_idx,
    group_mask_img = group_mask_img,
    base_dir = base_dir
  ))
}

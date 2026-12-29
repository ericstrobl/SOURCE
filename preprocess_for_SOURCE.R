# Inputs are preprocessed, registered images and thresholded masks on one grid.
preprocess_for_SOURCE <- function(subs, base_dir, bold_path, gmmask_path,
                                  csfmask_path, fwhm = 6, voxel_size = 3,
                                  TR = 2, confound_path = NULL) {
  subs <- as.character(subs)
  if (length(TR) == 1L) TR <- rep(TR, length(subs))
  stopifnot(length(subs) > 0L, !anyNA(subs), all(nzchar(subs)),
            !anyDuplicated(subs), length(TR) == length(subs),
            all(is.finite(TR) & TR > 0),
            length(fwhm) == 1L, is.finite(fwhm), fwhm > 0,
            length(voxel_size) == 1L, is.finite(voxel_size), voxel_size > 0)
  if (is.null(confound_path)) {
    confound_path <- function(s) {
      pattern <- file.path(base_dir, s, "func", paste0(s, "_*desc-confounds_timeseries.tsv"))
      paths <- Sys.glob(pattern)
      if (length(paths) != 1L) stop("Expected one confounds TSV for ", s)
      paths
    }
  }
  bold_paths <- vapply(subs, bold_path, character(1), USE.NAMES=FALSE)
  confound_paths <- vapply(subs, confound_path, character(1), USE.NAMES=FALSE)
  if (!all(file.exists(c(bold_paths, confound_paths))))
    stop("Check the BOLD and confound file paths.")

  # Retain voxels in at least 80% of the individual masks.
  dims <- dim(readNIfTI(gmmask_path(subs[1]), reorient=TRUE))[1:3]
  mask_indices <- function(path) {
    count <- array(0L, dim=dims)
    for (s in subs) {
      m <- readNIfTI(path(s), reorient=TRUE)
      if (!all(dim(m)[1:3] == dims) || length(m) != prod(dims))
        stop("Mask dimensions do not match for ", s)
      count <- count + array(as.numeric(m) > 0, dim=dims)
    }
    which(count >= ceiling(0.8 * length(subs)))
  }
  voxel_idx <- mask_indices(gmmask_path)
  csf_voxel_idx <- mask_indices(csfmask_path)
  if (!length(voxel_idx) || !length(csf_voxel_idx))
    stop("The group gray matter or CSF mask is empty.")
  # Save the group masks on the input grid and preserve the reference geometry.
  group_mask_img <- readNIfTI(gmmask_path(subs[1]), reorient=TRUE)
  group_mask_img[] <- 0L
  group_mask_img[voxel_idx] <- 1L
  group_csf_mask_img <- group_mask_img
  group_csf_mask_img[] <- 0L
  group_csf_mask_img[csf_voxel_idx] <- 1L
  writeNIfTI(group_mask_img, filename=paste0("group_GMmask_",voxel_size,"mm"))
  writeNIfTI(group_csf_mask_img, filename=paste0("group_CSFmask_",voxel_size,"mm"))
  saveRDS(voxel_idx, file="group_GMmask_voxel_idx.rds")
  saveRDS(csf_voxel_idx, file="group_CSFmask_voxel_idx.rds")

  n_t <- vapply(bold_paths, function(path) {
    shape <- dim(readNIfTI(path, reorient=TRUE))
    if (length(shape) != 4L || !all(shape[1:3] == dims) || shape[4] < 8L)
      stop("Check the BOLD grid and scan length for ", path)
    as.integer(shape[4])
  }, integer(1), USE.NAMES=FALSE)

  n_rows <- sum(n_t)
  save(n_t,n_rows,file="W_counts.RData")
  prefix <- paste0("all",voxel_size,"mm_")
  X <- FBM(n_rows,length(voxel_idx),backingfile=paste0(prefix,"GM"))$save()
  X_smoothed <- FBM(n_rows,length(voxel_idx),backingfile=paste0(prefix,"X_smoothed_GM"))$save()

  row_start <- 1L
  for (i in seq_along(subs)) {
    nr <- n_t[i]
    rows <- row_start:(row_start+nr-1L)
    M <- get_flattened_masked(bold_paths[i], voxel_idx)
    cf <- fread(confound_paths[i], sep="\t", data.table=FALSE,
                na.strings=c("n/a","NA","NaN",""))
    if (nrow(cf) != nr || !"framewise_displacement" %in% names(cf))
      stop("Check the confound rows and framewise_displacement for ", subs[i])

    # Regress out the within-scan confounds before voxel standardization.
    C <- build_confounds_matrix(cf)
    csf_mean <- scale(rowMeans(get_flattened_masked(bold_paths[i], csf_voxel_idx)))
    csf_d1 <- scale(c(0, diff(as.numeric(csf_mean))))
    C2 <- cbind(C, csf_mean, csf_d1, scale(seq_len(nr)), scale(seq_len(nr)^2))
    if (!all(is.finite(C2)) || !all(is.finite(M)) || nrow(C2) != nr)
      stop("Check the BOLD, CSF and nuisance values for ", subs[i])
    M <- scale(regress_out(M, C2))
    M[is.nan(M)] <- 0
    X[rows, ] <- M
    X_smoothed[rows, ] <- smooth_flattened_masked(
      M, c(dims,1L), voxel_idx, fwhm=fwhm, voxel_size=voxel_size
    )
    row_start <- row_start + nr
  }

  list(X_smoothed=X_smoothed, X=X, subs=subs, n_t=n_t, TR=TR,
       voxel_idx=voxel_idx, group_mask_img=group_mask_img, dims=dims,
       base_dir=base_dir, bold_paths=bold_paths, confound_paths=confound_paths,
       bold_path=bold_path, gmmask_path=gmmask_path, csfmask_path=csfmask_path,
       fwhm=fwhm, voxel_size=voxel_size)
}

# --- Helpers
fwhm_to_sigma <- function(fwhm, voxel_size = 3) {
  (fwhm / (2 * sqrt(2 * log(2)))) / voxel_size
}

# Smooth an n_time × n_maskvox block by unmask→blur→remask
smooth_flattened_masked <- function(flat_mat, dims, mask_idx, fwhm = 6, voxel_size = 3) {
  stopifnot(ncol(flat_mat) == length(mask_idx))
  n_time <- nrow(flat_mat)
  sigma <- fwhm_to_sigma(fwhm, voxel_size)
  out <- matrix(0, nrow = n_time, ncol = length(mask_idx))
  for (t in seq_len(n_time)) {
    vol_full <- array(0, dim = dims)
    vol_full[mask_idx] <- flat_mat[t, ]
    cim <- as.cimg(vol_full, x = dims[1], y = dims[2], z = dims[3], cc = 1)
    cim_blur <- isoblur(cim, sigma)
    vol_blur <- as.array(cim_blur)
    out[t, ] <- vol_blur[mask_idx]
  }
  cat("\n")
  out
}

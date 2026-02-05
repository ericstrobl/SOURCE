get_flattened_masked <- function(fname, mask_idx) {
  img <- readNIfTI(fname, reorient = TRUE)
  stopifnot(length(dim(img)) == 4)
  nt <- dim(img)[4]
  out <- matrix(0, nrow = nt, ncol = length(mask_idx))
  # extract masked voxels for every timepoint
  for (t in seq_len(nt)) out[t, ] <- img[,,,t][mask_idx]
  out
}
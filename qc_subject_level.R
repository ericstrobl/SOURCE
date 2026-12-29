qc_min <- function(tsv_file) {
  cf <- fread(tsv_file, sep = "\t", data.table = FALSE,
              na.strings = c("n/a","NA","NaN",""))
  meanFD <- mean(cf$framewise_displacement, na.rm = TRUE)
  
  mout_cols <- grep("^motion_outlier", names(cf), value = TRUE)
  if (length(mout_cols)) {
    flagged <- rowSums(cf[, mout_cols, drop = FALSE] != 0) > 0
    pct_outliers <- mean(flagged, na.rm = TRUE)
  } else {
    pct_outliers <- 0
  }
  return(c(meanFD, pct_outliers))
}

# ---- median tSNR from time x voxel matrix (UNSCALED BOLD) ----
tsnr_median <- function(M) {
  mu  <- colMeans(M, na.rm = TRUE)
  sdv <- apply(M, 2, sd, na.rm = TRUE)
  median(mu / (sdv + 1e-12), na.rm = TRUE)
}
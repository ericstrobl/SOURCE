compute_alff <- function(X, TR, band = c(0.01, 0.10), eps = 1e-12) {
  # X: T x K (time x ICs)
  stopifnot(is.matrix(X), length(TR) == 1, TR > 0)
  Tlen <- nrow(X); K <- ncol(X)
  if (Tlen < 8) return(rep(NA_real_, K))
  Fs <- 1/TR; nyq <- Fs/2
  lo <- max(band[1], 0); hi <- min(band[2], nyq * 0.999)
  if (!(lo < hi)) stop("Invalid band: check TR and 'band' (Hz).")
  
  # demean each IC time course
  X <- sweep(X, 2, colMeans(X), FUN = "-")
  
  # column-wise FFT; one-sided amplitude spectrum
  FX  <- mvfft(X)                             # T x K complex
  P2  <- (Mod(FX)^2) / Tlen                   # two-sided power
  A2  <- sqrt(P2)                             # amplitude = sqrt(power)
  
  m   <- floor(Tlen/2)
  freqs <- (0:m) * (Fs / Tlen)
  
  # positive freqs (exclude DC); double except Nyquist (if even length)
  Apos <- A2[2:(m+1), , drop = FALSE]
  mult <- rep(2, m); if (Tlen %% 2 == 0) mult[m] <- 1
  A1   <- sweep(Apos, 1, mult, `*`)
  fpos <- freqs[2:(m+1)]
  
  idx  <- which(fpos >= lo & fpos <= hi)
  if (length(idx) == 0) return(rep(NA_real_, K))
  
  colMeans(A1[idx, , drop = FALSE]) + eps     # ALFF per IC (add eps for log safety)
}

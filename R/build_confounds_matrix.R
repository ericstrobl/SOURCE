build_confounds_matrix <- function(cf,
                                   n_acomp = 5,
                                   include_cosines = TRUE,
                                   use_gsr = FALSE,
                                   use_motion_outliers = FALSE) {
  stopifnot(is.data.frame(cf))
  
  # Fill NAs in derivative/power2 at the first TR (standard practice)
  fix_cols <- grep("(derivative1|power2)$", names(cf), value = TRUE)
  for (nm in fix_cols) {
    v <- cf[[nm]]
    # treat string "n/a" (and blanks) as NA, then coerce to numeric
    if (is.character(v)) v[v %in% c("n/a", "NA", "NaN", "", "nan")] <- NA
    v <- suppressWarnings(as.numeric(v))
    v[is.na(v)] <- 0
    cf[[nm]] <- v
  }
  
  # Column groups (present columns only)
  # hmp_cols   <- grep("^(trans|rot)_(x|y|z)($|_derivative1$|_power2$|_derivative1_power2$)", names(cf), value = TRUE)
  hmp_cols   <- grep("^(trans|rot)_(x|y|z)($)", names(cf), value = TRUE)
  acomp_cols <- {
    a <- grep("^a_comp_cor_\\d+$", names(cf), value = TRUE)
    if (length(a)) a[order(as.integer(sub("^a_comp_cor_", "", a)))][seq_len(min(length(a), n_acomp))] else character(0)
  }
  spike_cols <- grep("^(motion_outlier|non_steady_state_outlier)", names(cf), value = TRUE)
  cos_cols   <- if (include_cosines) grep("^cosine\\d+$", names(cf), value = TRUE) else character(0)
  gs_col     <- if (use_gsr && "global_signal" %in% names(cf)) "global_signal" else character(0)
  
  pick <- function(cols) if (length(cols)) as.matrix(cf[, cols, drop = FALSE]) else NULL
  X_cont  <- do.call(cbind, Filter(Negate(is.null), list(pick(hmp_cols), pick(acomp_cols), pick(gs_col))))
  X_spike <- pick(spike_cols)
  X_cos   <- pick(cos_cols)
  
  # Drop zero-variance columns (continuous, spikes, cosines)
  drop_zerovar <- function(M, tol = 1e-12) {
    if (is.null(M) || !ncol(M)) return(NULL)
    s <- apply(M, 2, sd, na.rm = TRUE)
    if (!any(s > tol, na.rm = TRUE)) return(NULL)
    M[, s > tol, drop = FALSE]
  }
  X_cont  <- drop_zerovar(X_cont)
  X_spike <- drop_zerovar(X_spike)  # removes all-zero spike cols
  X_cos   <- drop_zerovar(X_cos)
  
  # Standardize continuous nuisances per run; leave spikes/cosines as-is
  if (!is.null(X_cont)) {
    s <- apply(X_cont, 2, sd, na.rm = TRUE)
    X_cont <- scale(X_cont, center = TRUE, scale = s)
  }
  
  if (!use_motion_outliers){
    X_spike = NULL
  }
  
  C <- cbind(
    Intercept = 1,
    if (!is.null(X_cont))  X_cont,
    if (!is.null(X_spike)) X_spike,
    if (!is.null(X_cos))   X_cos
  )
  
  return(as.matrix(C))
}

regress_out <- function(Y, C, ridge_eps = 1e-6) {
  Y <- as.matrix(Y)
  C <- as.matrix(C)
  # Solve (C'C + eps I) B = C'Y
  XtX <- crossprod(C)
  diag(XtX) <- diag(XtX) + ridge_eps
  Bt <- solve(XtX, crossprod(C, Y))  # (q x k)
  resid <- Y - C %*% Bt
  resid
}
SOURCE_trte <- function(proc){

  X_smoothed <- proc$X_smoothed; n_t <- proc$n_t; subs <- proc$subs
  voxel_idx <- proc$voxel_idx; X <- proc$X
  info <- proc$sample_info; TR <- proc$TR
  bold_paths <- proc$bold_paths; confound_paths <- proc$confound_paths

  dims <- proc$dims
  if(is.null(dims)) dims <- dim(proc$group_mask_img)[1:3]
  if(length(TR)==1L) TR <- rep(TR,length(subs))
  stopifnot(length(TR)==length(subs), all(is.finite(TR) & TR>0),
            length(n_t)==length(subs), sum(n_t)==nrow(X),
            length(dims)==3L, length(voxel_idx)==ncol(X),
            all(dim(X)==dim(X_smoothed)))

  Ys <- proc$Ys
  QC <- proc$QC
  nperm <- if(is.null(proc$nperm)) 100000L else proc$nperm
  stopifnot(length(nperm)==1L, is.finite(nperm), nperm>=0, nperm==floor(nperm))
  if(nperm>0 && is.null(Ys)) stop("Supply proc$Ys or set proc$nperm to 0 for imaging only.")
  for(m in list(Ys,proc$covariates,QC)){
    if(!is.null(m)) stopifnot(is.matrix(m), is.numeric(m), nrow(m)==length(subs),
      is.null(rownames(m)) || identical(rownames(m),as.character(subs)))
  }

  all_rows <- seq_len(nrow(X_smoothed))

  ### SVD ###
  print("Running SVD")
  k <- if(is.null(proc$k)) 100L else proc$k
  stopifnot(k>=2, k==floor(k), 2*k<min(dim(X_smoothed)))
  time_SVD <- proc.time()
  SVD <- big_randomSVD(X_smoothed, fun.scaling=big_scale(center=FALSE,scale=FALSE), k=2*k, ind.row=all_rows, verbose=FALSE)
  time_SVD <- (proc.time()-time_SVD)[3]
  save(SVD,time_SVD,file="SVD_centered_GM_detrended.RData")

  ### ICA ###
  print("Running ICA")
  whitener <- sweep(SVD$v,2,sqrt(length(all_rows)-1)/SVD$d,FUN="*")
  Z <- big_prodMat(X_smoothed,whitener)
  ICA <- icaimax(Z[,1:k],nc=k,maxit=10000,fun="ext",signswitch=TRUE)
  sources <- Z[,1:k,drop=FALSE] %*% t(ICA$W)

  source_ids <- seq_len(k)
  source_names <- paste0("IC", source_ids)
  colnames(sources) <- source_names
  save(SVD,Z,ICA,voxel_idx,source_ids,file="SVD_ICA_GM_detrended.RData")

  ### Unconditional source-voxel correlations ###
  print("Computing unsmoothed unconditional correlations")
  t_W <- proc.time()
  W <- matrix(0,ncol(sources),ncol(X))
  for(i in seq_len(ncol(X))) W[,i] <- cor(sources,X[,i])
  rownames(W) <- source_names
  time_W <- (proc.time()-t_W)[3]
  save(W,file="W_GM_unsmoothed_keepidx_detrended_SOURCE.RData")

  ### Local conditional correlations ###
  print("Computing two-hop conditional correlations")

  t_graph <- proc.time()
  A <- make_mask_adjacency(voxel_idx, dims)
  ae <- summary(A)
  neighbors <- split(ae$j, ae$i)
  time_graph <- (proc.time()-t_graph)[3]
  time_Direct <- proc.time()

  theta <- matrix(0,ncol(sources),ncol(X))

  for(i in seq_len(ncol(X))){

    # One-hop neighbors
    nb1 <- neighbors[[as.character(i)]]

    # All neighbors within two hops, excluding the target voxel
    nb2 <- setdiff(unique(c(
      nb1,
      unlist(neighbors[as.character(nb1)], use.names=FALSE)
    )), i)

    # Construct adjustment matrix with intercept
    neigh_i <- if(length(nb2)){
      cbind(1, X[,nb2,drop=FALSE])
    } else {
      matrix(1,nrow(X),1)
    }

    # Reuse the same QR decomposition for residualization
    qr_neigh <- qr(neigh_i)
    Ft <- qr.resid(qr_neigh,sources)
    y <- qr.resid(qr_neigh,X[,i])

    theta[,i] <- cor(Ft,y)
  }

  rownames(theta) <- source_names
  save(theta,file="theta_smoothFirst_GM_cov_keepidx_detrended_SOURCE.RData")

  time_Direct <- (proc.time()-time_Direct)[3]

  ### Subject-level source features ###
  print("Creating subject-specific features from sources")
  ALFF_hat <- matrix(0,length(subs),ncol(sources))
  colnames(ALFF_hat) <- source_names

  # Use existing scan QC when available, otherwise obtain it from the scan files.
  scan_qc <- is.null(QC) && !is.null(bold_paths) && !is.null(confound_paths)
  if(scan_qc) QC <- matrix(0,length(subs),3,dimnames=list(NULL,c("meanFD","pctMotion","tSNR")))

  band <- c(0.01,0.10)
  row_start <- 1L

  for(i in seq_along(subs)){

    nt <- n_t[i]
    rows <- row_start:(row_start+nt-1)

    ALFF_hat[i,] <- log(
      compute_alff(sources[rows,,drop=FALSE],TR=TR[i],band=band)
    )

    if(scan_qc){
      M <- get_flattened_masked(bold_paths[i],voxel_idx)
      QC[i,] <- c(qc_min(confound_paths[i]),tsnr_median(M))
    }

    row_start <- row_start+nt
  }

  if(any(!is.finite(ALFF_hat))) stop("Check scan lengths and TR for the ALFF band.")
  QC <- cbind(proc$covariates,QC)
  site <- info$site
  batch <- info$batch
  save(Ys,QC,ALFF_hat,info,site,batch,subs,source_ids,file="Y_QC_m_detrended_SOURCE.RData")

  ### Source-specific root-proximity maps ###
  maps_direct <- abs(W * theta)
  maps_noDirect <- abs(W)
  maps_noMarginal <- abs(theta)
  maps_squared <- W^2

  rownames(maps_direct) <- rownames(maps_noDirect) <-
    rownames(maps_noMarginal) <-
    rownames(maps_squared) <- source_names

  ### Source-specific display thresholds ###
  print("Selecting source-specific spatial thresholds")
  display <- local_graph_c1(maps_direct,A,ae)
  thresholds <- display$thresholds
  threshold_percentiles <- display$percentiles
  threshold_scores <- display$scores
  maps_direct_thresholded <- display$maps

  ### Source-specific DML phenotypes ###
  # Set nperm to zero to review the maps and test the saved features later.
  source_results <- alphas <- rhos <- pvals <- pvals_FWER <- sig_sources <- NULL
  marginal_cor <- time_DML <- NULL
  if(nperm>0){
    print("Running DML source-phenotype analysis")
    time_DML <- proc.time()
    dml_mod <- DML_CCA(S=ALFF_hat,Y=Ys,N=QC,folds=5,nperm=nperm,seed=1)
    time_DML <- (proc.time()-time_DML)[3]

    alphas <- dml_mod$alpha
    rhos <- dml_mod$rho
    pvals <- dml_mod$p
    pvals_FWER <- dml_mod$p_FWER
    sig_sources <- which(pvals_FWER<0.05)
    marginal_cor <- dml_mod$marginal_cor

    source_results <- data.frame(
      source=source_names, ICA_component=source_ids, rho=rhos, p=pvals, p_FWER=pvals_FWER,
      significant=pvals_FWER<0.05, threshold=thresholds,
      threshold_percentile=threshold_percentiles, threshold_score=threshold_scores
    )
  }

  return(list(
    source_results=source_results, alpha=alphas,
    rho=rhos, p=pvals, p_FWER=pvals_FWER,
    sig_sources=sig_sources,
    sig_source_ids=source_ids[sig_sources],
    maps_direct=maps_direct,
    maps_direct_thresholded=maps_direct_thresholded,
    maps_noDirect=maps_noDirect,
    maps_noMarginal=maps_noMarginal,
    maps_squared=maps_squared,
    thresholds=thresholds,
    threshold_percentiles=threshold_percentiles,
    threshold_scores=threshold_scores,
    source_ids=source_ids, sources=sources,
    ALFF_hat=ALFF_hat,
    W=W, theta=theta,
    time_SVD=time_SVD,
    time_Direct=time_Direct,
    time_W=time_W,
    time_graph=time_graph,
    time_DML=time_DML,
    marginal_cor=marginal_cor
  ))
}

# Original GitHub input format: ID, participant covariates, symptom items.
SOURCE <- function(proc, ques_mat=NULL, num_nuis=0L){
  if(!is.null(ques_mat)){
    stopifnot(num_nuis>=0, num_nuis==floor(num_nuis), ncol(ques_mat)>num_nuis+1)
    ids <- as.character(ques_mat[,1])
    i <- match(as.character(proc$subs),ids)
    if(anyNA(i)) i <- match(sub("^sub-","",as.character(proc$subs)),ids)
    if(anyNA(i) || anyDuplicated(i) || anyDuplicated(ids)) stop("Check participant IDs in ques_mat.")
    data <- as.matrix(ques_mat[i,-1,drop=FALSE])
    missing <- is.na(data)
    suppressWarnings(storage.mode(data) <- "double")
    if(any(is.na(data) & !missing)) stop("Encode covariates and symptoms numerically.")
    rownames(data) <- as.character(proc$subs)
    proc$covariates <- data[,seq_len(num_nuis),drop=FALSE]
    proc$Ys <- data[,(num_nuis+1):ncol(data),drop=FALSE]
  }
  SOURCE_trte(proc)
}

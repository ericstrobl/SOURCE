library(SOURCE)

# Four components on a small, non-cubic grid. Use a distinct copy for ICA.
set.seed(235)
ids <- sprintf("s%02d", 1:32)
nt <- rep(c(32L,40L), 16L)
grid <- c(3L,4L,3L)
p <- prod(grid)
n <- sum(nt)
U <- matrix(rexp(n*4)-1, n)
x <- U %*% matrix(rnorm(4*p),4) + matrix(rnorm(n*p), n)
X <- bigstatsr::FBM(n,p)
X[,] <- x
Xs <- bigstatsr::FBM(n,p)
Xs[,] <- x + matrix(rnorm(n*p, sd=0.2), n)
proc <- list(X=X, X_smoothed=Xs, voxel_idx=seq_len(p), dims=grid,
             n_t=nt, subs=ids, TR=rep(c(1.5,2),16))
work <- tempfile()
dir.create(work)
old <- setwd(work)
proc$k <- 4L
proc$nperm <- 99L
proc$Ys <- matrix(rnorm(32*3),32,dimnames=list(ids,c("a","b","c")))
proc$covariates <- matrix(rnorm(32),32,dimnames=list(ids,"age"))
fit <- SOURCE_trte(proc)
stopifnot(isTRUE(all.equal(fit$W,cor(fit$sources,x))),
          identical(fit$maps_direct,abs(fit$W*fit$theta)),
          all(fit$maps_direct_thresholded == 0 | fit$maps_direct_thresholded == fit$maps_direct))

# The neighbors of the first corner are exactly the other voxels at
# Manhattan distance 1 or 2 in this complete grid.
distance <- rowSums(arrayInd(seq_len(p),grid) - 1L)
q <- qr(cbind(1,x[,distance %in% 1:2]))
partial <- cor(qr.resid(q,fit$sources), qr.resid(q,x[,1]))
stopifnot(max(abs(partial - fit$theta[,1])) < 1e-10)

saved <- new.env()
for (f in c("SVD_centered_GM_detrended.RData", "SVD_ICA_GM_detrended.RData",
            "W_GM_unsmoothed_keepidx_detrended_SOURCE.RData",
            "theta_smoothFirst_GM_cov_keepidx_detrended_SOURCE.RData",
            "Y_QC_m_detrended_SOURCE.RData")) load(f,envir=saved)
stopifnot(identical(saved$W,fit$W),identical(saved$theta,fit$theta),
          identical(saved$Ys,proc$Ys),identical(saved$ALFF_hat,fit$ALFF_hat),
          identical(saved$source_ids,fit$source_ids),
          isTRUE(all.equal(unname(fit$sources),saved$Z[,1:4] %*% t(saved$ICA$W))))
res <- DML_CCA(saved$ALFF_hat[,c(1,3,4)],saved$Ys,saved$QC,nperm=99L)
stopifnot(identical(rownames(res$alpha),c("IC1","IC3","IC4")),
          identical(rownames(res$selected$IC4),c("IC1","IC3")),
          all(res$p_FWER >= res$p), all(res$p_FWER <= 1),
          all(res$p >= 0.01), all(res$rho >= 0 & res$rho <= 1))
setwd(old)

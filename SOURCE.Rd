\name{SOURCE}
\alias{SOURCE}
\alias{SOURCE_trte}
\alias{DML_CCA}
\title{Localize resting-state fMRI sources and test their symptom associations}
\description{
Estimate source time courses and root-proximity maps, then learn and test
a symptom composite for each source. Run the tests separately after manual
review using the saved source summaries.
}
\usage{
SOURCE_trte(proc)

SOURCE(proc, ques_mat = NULL, num_nuis = 0L)

DML_CCA(S, Y, N = NULL, folds = 5L, nperm = 100000L, seed = 1L)
}
\arguments{
  \item{proc}{The list from \code{\link{preprocess_for_SOURCE}} with a numeric
  symptom matrix \code{Ys} and optional numeric matrix \code{covariates}
  in the order of \code{proc$subs}. Optional fields \code{k} and \code{nperm}
  default to 100 components and 100000 permutations.}
  \item{ques_mat}{Optional data frame or matrix with participant IDs first,
  followed by numeric covariates and then numeric symptom items. Rows are
  matched to scan IDs. This replaces the Ys and covariates entries of proc.}
  \item{num_nuis}{Number of covariate columns in \code{ques_mat}, excluding ID.}
  \item{S}{Numeric matrix of participant log ALFF for the retained components.}
  \item{Y}{Numeric symptom matrix with one row per participant.}
  \item{N}{Optional numeric covariate matrix with rows in the same order as S.}
  \item{folds}{Number of cross-fitting folds shared across sources.}
  \item{nperm}{Number of synchronized permutations within folds.}
  \item{seed}{Seed for fold assignment and permutations.}
}
\details{
A pre-existing proc must contain \code{X}, \code{X_smoothed}, \code{n_t},
\code{subs}, \code{TR}, \code{voxel_idx}, and \code{dims} or \code{group_mask_img}.
The smoothed matrix is a bigstatsr file-backed matrix. Scan quality covariates
come from \code{bold_paths} and \code{confound_paths}, or from \code{proc$QC}
if supplied. Supply additional participant covariates in \code{proc$covariates}.
Use a separate working directory for each analysis. Intermediate saves use fixed
names. Set \code{proc$nperm} to zero to stop before testing. For manual review,
load \code{Y_QC_m_detrended_SOURCE.RData} and call \code{DML_CCA} on the retained
columns of \code{ALFF_hat} with \code{Ys} and \code{QC}. Keep at least two sources.
}
\value{
\code{SOURCE_trte} and \code{SOURCE} return the same list of time courses,
log ALFF, marginal and partial correlations, continuous and thresholded maps,
timings, composite weights, canonical correlations and permutation results.
Testing fields are empty if testing is skipped.
\code{DML_CCA} returns composite weights, item correlations, canonical
correlations, raw and family-wise adjusted p-values and cross-fitting diagnostics.
}

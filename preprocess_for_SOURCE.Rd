\name{preprocess_for_SOURCE}
\alias{preprocess_for_SOURCE}
\title{Prepare aligned resting-state fMRI scans for SOURCE}
\description{
Form group masks, regress within-scan nuisance variables, standardize each
voxel time course and create a smoothed copy for source estimation.
}
\usage{
preprocess_for_SOURCE(subs, base_dir, bold_path, gmmask_path,
                      csfmask_path, fwhm = 6, voxel_size = 3,
                      TR = 2, confound_path = NULL)
}
\arguments{
  \item{subs}{Unique participant IDs in scan order.}
  \item{base_dir}{Directory used to locate confounds when \code{confound_path} is omitted.}
  \item{bold_path}{Function mapping a participant ID to a preprocessed four-dimensional NIfTI path.}
  \item{gmmask_path}{Function mapping an ID to a thresholded gray matter mask path.}
  \item{csfmask_path}{Function mapping an ID to a thresholded cerebrospinal fluid mask path.}
  \item{fwhm}{Full width at half maximum of the Gaussian kernel in mm.}
  \item{voxel_size}{Isotropic voxel size in mm.}
  \item{TR}{Repetition time in seconds, one value or one per participant.}
  \item{confound_path}{Optional function mapping an ID to a confounds TSV path.
  The default looks for a single \code{ID_*desc-confounds_timeseries.tsv}
  under \code{base_dir/ID/func}.}
}
\details{
Use one scan per participant with images and masks in the same orientation
on the same grid. Include motion parameters, aCompCor regressors and
framewise displacement in the confounds TSV. Each row corresponds to one volume.
The group gray matter and CSF masks use an 80 percent inclusion rule.
}
\value{
A list suitable for \code{\link{SOURCE}}, including two file-backed
matrices, mask indices, scan lengths, participant IDs, repetition times
and the paths to the BOLD and confounds files. Group masks, indices,
scan lengths and file-backed matrices are saved in the working directory.
Use a fresh directory for each preprocessing run.
}

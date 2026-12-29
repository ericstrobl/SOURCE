# SOURCE

SOURCE (Symptom-Oriented Uncovering of Root-Causal Elements) estimates where intrinsic brain activity originates and which combination of symptoms is most strongly associated with each source after adjustment. Under the model assumptions, sites of origin on causal paths to a symptom composite are *root-causal regions*.

## Installation

```r
# install.packages("remotes")
remotes::install_github("ericstrobl/SOURCE")
library(SOURCE)
```

## Example

Use a fresh working directory for each analysis. Preprocessing creates the group masks, voxel indices, scan counts and two file-backed matrices here. SOURCE writes intermediate results with fixed filenames. Keep this directory private because the saved files can include participant identifiers, brain data and symptom ratings.

Start with one preprocessed resting-state BOLD image per participant. The scans and thresholded gray matter and CSF masks must share a grid and orientation. Each confounds TSV should contain one row per volume, motion parameters, aCompCor regressors and framewise displacement.

```r
subs <- readLines("participant_ids.txt")
base_dir <- "preprocessed"

bold_path <- function(s) file.path(base_dir, s, "func", paste0(s, "_bold.nii.gz"))
gmmask_path <- function(s) file.path(base_dir, s, "func", paste0(s, "_GMmask.nii.gz"))
csfmask_path <- function(s) file.path(base_dir, s, "func", paste0(s, "_CSFmask.nii.gz"))

proc <- preprocess_for_SOURCE(subs, base_dir, bold_path, gmmask_path, csfmask_path,
                              TR = 2, voxel_size = 3, fwhm = 6)
```

Adapt the paths to your data. The default confounds pattern is `<base_dir>/<ID>/func/<ID>_*desc-confounds_timeseries.tsv`. To use another layout, pass a `confound_path` function. Supply TR in seconds, either one value or one per participant, and isotropic voxel size and smoothing FWHM in millimeters.

The questionnaire file contains participant IDs in the first column (named `ID` here), followed by numeric covariates and then numeric symptom items. For example, if the first two columns after ID are age and sex, use `num_nuis = 2`. Use indicator columns for categorical covariates. SOURCE adds mean framewise displacement, the fraction of motion-flagged volumes and median temporal signal-to-noise ratio.

```r
ques_mat <- read.csv("ques_mat.csv", check.names = FALSE, colClasses = c(ID = "character"))
num_nuis <- 2
mod <- SOURCE(proc, ques_mat, num_nuis)
mod$source_results
```

If your symptom and covariate matrices already follow `proc$subs` order, the equivalent call is

```r
proc$Ys <- Ys
proc$covariates <- covariates
mod <- SOURCE_trte(proc)
```

The defaults are 100 components, five-fold cross-fitting and 100,000 permutations. Set `proc$k` and `proc$nperm` to change the component and permutation counts.

## Manual component review

To review imaging artifacts before testing, use this workflow in place of the full run above.

```r
proc$nperm <- 0
mod <- SOURCE(proc, ques_mat, num_nuis)

# Review the components in this fit. Enter the excluded IC numbers below.
excluded <- integer(0)
load("Y_QC_m_detrended_SOURCE.RData")
keep <- setdiff(source_ids, excluded)
res <- DML_CCA(S = ALFF_hat[, keep, drop = FALSE], Y = Ys, N = QC)
res$p_FWER
```

Keep at least two components. Only retained sources enter the adjustment models and the family of tests. The column names preserve the original IC numbers. Use the saved summaries from the reviewed fit because a new ICA run can change component order.

## Outputs

- `sources` contains estimated source time courses. `ALFF_hat` contains each participant's log ALFF from 0.01 to 0.10 Hz.
- `W` and `theta` contain marginal and two-hop partial correlations with unsmoothed voxel signals. `maps_direct` contains their absolute product. Columns follow `proc$voxel_idx`.
- `maps_direct_thresholded` contains the original scores in regions selected for display. Thresholding has no effect on symptom testing.
- `source_results` summarizes the full analysis. `alpha` contains the composite weights and `marginal_cor` contains residual item correlations. `rho`, `p` and `p_FWER` give canonical correlations, permutation p-values and Westfall–Young adjusted p-values. After manual review, read these quantities from `res`.

The five intermediate saves contain the SVD, the whitened data and ICA fit, the marginal correlations, the partial correlations, and the participant-level matrices used for testing.

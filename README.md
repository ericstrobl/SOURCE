# SOURCE

SOURCE (Symptom-Oriented Uncovering of Root-Causal Elements) uses resting-state fMRI to perform **root-causal mapping** by estimating where intrinsic brain activity originates and identifying the combination of symptoms most strongly associated with each source.

## Installation

```r
devtools::install_github("ericstrobl/SOURCE")
library(SOURCE)
```

## Requirements

For each participant, provide a preprocessed resting-state BOLD scan, gray matter and CSF masks, and a confounds file. All scans and masks must share the same voxel grid.

This example uses the following files in `preprocessed/<ID>/func/`.

- `<ID>_bold.nii.gz`
- `<ID>_GMmask.nii.gz`
- `<ID>_CSFmask.nii.gz`
- `<ID>_*desc-confounds_timeseries.tsv`

## Example run

Load the participant data. This example uses one row per participant with columns `ID`, `age`, `sex`, `cohort`, `site` and three symptom items.

```r
dat <- read.csv("ques_mat.csv", row.names = "ID", colClasses = c(ID = "character"))
subs <- rownames(dat)
```

Specify the image paths and prepare the scans. Use a separate working directory for each run because SOURCE saves intermediate files there.

```r
base_dir <- "preprocessed"
bold_path <- function(s) file.path(base_dir, s, "func", paste0(s, "_bold.nii.gz"))
gmmask_path <- function(s) file.path(base_dir, s, "func", paste0(s, "_GMmask.nii.gz"))
csfmask_path <- function(s) file.path(base_dir, s, "func", paste0(s, "_CSFmask.nii.gz"))

proc <- preprocess_for_SOURCE(subs, base_dir, bold_path, gmmask_path, csfmask_path,
                              TR = 2, voxel_size = 3)
```

Specify the symptom items and covariates. Here we adjust for age, sex and site within cohort. SOURCE automatically adds motion and scan quality measures.

```r
proc$Ys <- as.matrix(dat[, c("item1", "item2", "item3")])

batch <- interaction(dat$cohort, dat$site, drop = TRUE)
proc$covariates <- model.matrix(~ age + sex + batch, data = dat)[, -1, drop = FALSE]
```

Run SOURCE.

```r
mod <- SOURCE_trte(proc)
mod$source_results
```

## Outputs

- `sources` contains the estimated source time courses.
- `maps_direct` contains the root-proximity scores for each source.
- `maps_direct_thresholded` contains the maps for display.
- `alpha` contains the symptom weights for each source.
- `source_results` reports the canonical correlation, raw p-value and family-wise adjusted p-value for each source.

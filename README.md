# SOURCE 

SOURCE (Symptom-Oriented Uncovering of Root-Causal Elements) is an algorithm that uses a bilevel structural causal model to connect symptom dimensions to resting-state fMRI via independent latent sources that have localized, direct effects on BOLD activity. It aims to recover a small, anatomically specific set of localized root-causal maps that plausibly initiate pathological cascades and are selectively linked to interpretable symptom axes.

All code was tested in R version 4.4.1.

# Installation

> library(devtools)

> install_github("ericstrobl/SOURCE")

> library(SOURCE)

# Requirements

* Standard FSL/fMRI preprocessing outputs already generated

  For each subject s, these files exist:

  * Preprocessed resting BOLD in MNI space. For example, we use:
  `.../<s>/func/<s>_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold_3mm.nii.gz`

  * Gray-matter mask in the same BOLD grid (thresholded). For example, we use:
  `.../<s>/func/<s>_GMmask_in_bold3mm_thr030.nii.gz`

  * CSF mask in the same 3mm BOLD grid (thresholded). For example, we use:
  `.../<s>/func/<s>_CSFmask_in_bold3mm_thr070.nii.gz`

  * Confounds TSV (pattern must match). The code uses:
  `.../<s>/func/<s>_*desc-confounds_timeseries.tsv`

* Consistent image geometry across subjects

* All BOLD volumes and masks share the same 3D dimensions and voxel grid.

# Example run

Obtain subject IDs:

> subs <- read.csv("subject_list.csv", header = FALSE)$V1

Specify the base directory containing FSL preprocessed files:

> base_dir = "C:/Users/UserName/Documents/preprocessed_FSL"

Specify the paths to the BOLD image, gray matter mask, and CSF mask for each subject ID s:

>  bold_path <- function(s) sprintf("C:/Users/UserName/Documents/preprocessed_FSL/%s/func/%s_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold_3mm.nii.gz", s, s)

>  gmmask_path <- function(s) sprintf("C:/Users/UserName/Documents/preprocessed_FSL/%s/func/%s_GMmask_in_bold3mm_thr030.nii.gz", s, s)

> csfmask_path <- function(s) sprintf("C:/Users/UserName/Documents/preprocessed_FSL/%s/func/%s_CSFmask_in_bold3mm_thr070.nii.gz", s, s)

Prepare the files for the SOURCE algorithm:

> preprocess_for_SOURCE <- function(subs,
                                  base_dir,
                                  bold_path,
                                  gmmask_path,
                                  csfmask_path)

Specify training and test splits:

> proc$train_idx = sample(1:length(subs),round(0.75*length(subs)),replace=F)

> proc$test_idx = setdiff(1:length(subs), proc$train_idx)

Load subject-level data---a matrix whose rows correspond to patients and whose columns, in order, contain subject IDs, between-subject nuisance variables, and item-level questionnaire responses:

> ques_mat <- as.matrix(read.csv("ques_mat.csv"))

Specify number of nuisance variables in the subject-level data:

> num_nuis = 6

Run SOURCE:

> mod = SOURCE(proc,ques_mat,num_nuis)

# Outputs of SOURCE

A list with:

* `score_mod`: model(s) obtained from maximizing the correlation
  
* `sources`: sources obtained from ICA

* `test_cor`: correlation evaluated on the test set

* `reg_mod`: iteratively-reweighted least squares model


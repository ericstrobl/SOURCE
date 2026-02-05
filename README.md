# SOURCE 

SOURCE (Symptom-Oriented Uncovering of Root-Causal Elements) is an algorithm that uses a bilevel structural causal model to connect symptom dimensions to resting-state fMRI via independent latent sources that have localized, direct effects on BOLD activity. It aims to recover a small, anatomically specific set of localized root-causal maps that plausibly initiate pathological cascades and are selectively linked to interpretable symptom axes.

# Installation

> library(devtools)

> install_github("ericstrobl/Mendelianization")

> library(Mendelianization)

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

# Preprocessing function (preprocess_for_SOURCE)

Inputs:

* subject list

  subject_list.csv (one subject ID per row, no header), where IDs exactly match folder names under your base_dir.

* A specific on-disk directory layout. The code uses:

  C:/Users/EVS98/Documents/BSNIP2_preprocessed_FSL/<sub>/func/…

Outputs:

* proc

  A list of attributes needed for the SOURCE algorithms

# Example run

> subs <- read.csv("subject_list.csv", header = FALSE)$V1

>  base_dir = "C:/Users/UserName/Documents/BSNIP2_preprocessed_FSL"

>  bold_path <- function(s) sprintf("C:/Users/UserName/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold_3mm.nii.gz", s, s)

>  gmmask_path <- function(s) sprintf("C:/Users/UserName/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_GMmask_in_bold3mm_thr030.nii.gz", s, s)

> csfmask_path <- function(s) sprintf("C:/Users/UserName/Documents/BSNIP2_preprocessed_FSL/%s/func/%s_CSFmask_in_bold3mm_thr070.nii.gz", s, s)

> preprocess_for_SOURCE <- function(subs,
                                  base_dir,
                                  bold_path,
                                  gmmask_path,
                                  csfmask_path)
  
> proc$train_idx = 1:length(subs)

> proc$test_idx = 1:length(subs)

> ques_mat <- as.matrix(read.csv("ques_mat.csv"))

> num_nuis = 6

> mod = SOURCE(proc,ques_mat,num_nuis)


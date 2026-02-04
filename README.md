# SOURCE 

SOURCE (Symptom-Oriented Uncovering of Root-Causal Elements) is an algorithm that uses a bilevel structural causal model to connect symptom dimensions to resting-state fMRI via independent latent sources that have localized, direct effects on BOLD activity. It aims to recover a small, anatomically specific set of localized root-causal maps that plausibly initiate pathological cascades and are selectively linked to interpretable symptom axes.

# Installation

> library(devtools)

> install_github("ericstrobl/Mendelianization")

> library(Mendelianization)

# Requirements

* Standard FSL/fMRI preprocessing outputs already generated

  For each subject s, these files exist:

  * Preprocessed resting BOLD in MNI space. The code uses:
  `.../<s>/func/<s>_task-rest_space-MNI152NLin2009cAsym_desc-preproc_bold_3mm.nii.gz`

  * Gray-matter mask in the same BOLD grid (thresholded). The code uses:
  .../<s>/func/<s>_GMmask_in_bold3mm_thr030.nii.gz

  * CSF mask in the same 3mm BOLD grid (thresholded). The code uses:
  .../<s>/func/<s>_CSFmask_in_bold3mm_thr070.nii.gz

  * Confounds TSV (pattern must match). The code uses:
  .../<s>/func/<s>_*desc-confounds_timeseries.tsv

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

# Main function (SOURCE)



#!/bin/bash

# =============================================================================
# dti_alps.sh
# =============================================================================
#
# Purpose:
#   This script performs DTI-based ALPS (Analysis Along the Perivascular Space)
#   calculations for one subject and one session.
#
#   The script is called by the Python script:
#       calculate_DTI_ALPS.py
#
#   For the specified subject/session, it:
#     1. Locates the preprocessed DWI data: corrected for eddy currents.
#     2. Runs FSL DTIFIT to estimate the diffusion tensor and generate the FA map.
#     3. Extracts the diagonal tensor components:
#          - Dxx
#          - Dyy
#          - Dzz
#     4. Registers the subject FA image to the JHU-ICBM FA 1 mm atlas.
#     5. Applies the same registration transformation to Dxx, Dyy and Dzz.
#     6. Extracts the diffusion values within the predefined ALPS ROIs.
#     7. Calculates ALPS indices separately for:
#          - right anterior region
#          - left anterior region
#          - right medial region
#          - left medial region
#          - right hemisphere (anterior + medial)
#          - left hemisphere (anterior + medial)
#          - bilateral anterior region
#          - bilateral medial region
#     8. Saves all calculated ALPS indices and intermediate mean diffusion
#        measures in a CSV file.
#
# Input arguments:
#   -i  Subject ID
#       Example: sub-01
#
#   -s  Session
#       Example: V0
#
#   -d  Input BIDS directory
#       Root directory containing the derivatives/xtract directory.
#
#   -o  Output directory
#       Root directory where subject/session-specific ALPS results are saved.
#
# Example:
#   bash dti_alps.sh \
#       -i sub-01 \
#       -s V0 \
#       -d /path/to/BIDS \
#       -o /path/to/ALPS_results
#
# Input DWI data:
#   The script expects dwi data corrected for eddy currents, under:
#
#       <input_bids_dir>/derivatives/xtract/<subject_id>/ses-<session>/dwi/fsl.dwi/
#
#       data.nii.gz
#       bvals
#       bvecs
#       nodif_brain_mask.nii.gz
#
# Atlas / ROI files:
#   The JHU atlas and ALPS ROI masks are expected to be located in the same
#   directory as this script. The directory is determined automatically using
#   the location of dti_alps.sh, so the script does not depend on the current
#   working directory from which it is executed.
#
# Output:
#   Results are saved under:
#
#       <output_dir>/<subject_id>/ses-<session>/
#
#   The main results file is:
#
#       <subject_id>_alps_index_results.csv
#
#   Intermediate files, including the fitted tensor, FA image, registered
#   Dxx/Dyy/Dzz images, and ROI-extracted images, are also saved in the same
#   subject/session output directory.
#
# Notes:
#   calculate_DTI_ALPS.py is responsible for calling this shell script for
#   the desired subjects and sessions. This script performs the actual
#   subject-level DTI processing, ROI extraction, and ALPS calculations.
#
# =============================================================================
# Default values
subject_id=""
sub_session=""
input_bids_dir=""
xtract_dir="derivatives/xtract"
# Directory where this script is located
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
atlas_roi_dir="$script_dir"

# Parse command-line options
while getopts "i:s:d:o:" opt; do
  case ${opt} in
    i) subject_id="$OPTARG" ;;   # -i flag sets subject ID
    s) sub_session="$OPTARG" ;;  # -s flag sets session
    d) input_bids_dir="$OPTARG" ;;  # -d flag sets directory
    o) output_dir="$OPTARG" ;;
    
    \?) echo "Usage: $0 -i subjectID -s session -d directory -o outputdir" >&2; exit 1 ;;
  esac
done

# Check if all required arguments are provided
if [[ -z "$subject_id" || -z "$sub_session" || -z "$input_bids_dir" || -z "$output_dir" ]]; then
    echo "Error: Missing required arguments."
    echo "Usage: $0 -i subjectID -s session -d directory -o outputdir"
    exit 1
fi

# Check if xtract_dir exists under input_bids_dir
if [ ! -d "${input_bids_dir}/${xtract_dir}" ]; then
    echo "Error: Directory ${input_bids_dir}/${xtract_dir} does not exist."
    exit 1
fi

# Define file paths based on parameters
data_dir="${input_bids_dir}/${xtract_dir}/${subject_id}/ses-${sub_session}/dwi/fsl.dwi"
subject_output_dir="${output_dir}/${subject_id}/ses-${sub_session}"
# Define the output subfolder
mkdir -p "$subject_output_dir"
# Clean directory from previous output files
rm $subject_output_dir/*alps*


# Execute DTIFIT saving the tensor
echo "Executing DTIFIT on data in $data_dir"
dtifit -k "$data_dir/data.nii.gz" -b "$data_dir/bvals" -r "$data_dir/bvecs" -o "$subject_output_dir/alps_dtifit" --save_tensor -m "$data_dir/nodif_brain_mask.nii.gz"


# Extract the tensor components in different images
#D0000: Dxx
#D0003: Dyy
#D0005: Dzz
echo "Extracting the tensor components Dxx, Dyy and Dzz in separate images"
fslsplit "$subject_output_dir/alps_dtifit_tensor.nii.gz" "$subject_output_dir/alps_dtifit_D"

# Register FA image to JHU and save the transformation matrix
echo "Registering FA to JHU atlas and saving the transformation matrix"
flirt -in "$subject_output_dir/alps_dtifit_FA.nii.gz" -ref "$atlas_roi_dir/JHU-ICBM-FA-1mm.nii.gz" -omat "$subject_output_dir/alps_fa2jhu.mat" -out "$subject_output_dir/alps_dtifit_FA_reg_JHU_1mm"

# Register Dxx image to JHU using the transformation matrix
echo "Registering Dxx to JHU atlas"
flirt -applyxfm -init "$subject_output_dir/alps_fa2jhu.mat" -in "$subject_output_dir/alps_dtifit_D0000.nii.gz" -out "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm" -ref "$FSLDIR/data/atlases/JHU/JHU-ICBM-FA-1mm.nii.gz"

# Register Dyy image to JHU using the transformation matrix
echo "Registering Dyy to JHU atlas"
flirt -applyxfm -init "$subject_output_dir/alps_fa2jhu.mat" -in "$subject_output_dir/alps_dtifit_D0003.nii.gz" -out "$subject_output_dir/alps_dtifit_Dyy_reg_JHU_1mm" -ref "$FSLDIR/data/atlases/JHU/JHU-ICBM-FA-1mm.nii.gz"

# Register Dzz image to JHU using the transformation matrix
echo "Registering Dzz to JHU atlas"
flirt -applyxfm -init "$subject_output_dir/alps_fa2jhu.mat" -in "$subject_output_dir/alps_dtifit_D0005.nii.gz" -out "$subject_output_dir/alps_dtifit_Dzz_reg_JHU_1mm" -ref "$FSLDIR/data/atlases/JHU/JHU-ICBM-FA-1mm.nii.gz"



# MEDIAL AREA --------------------------------------------------------------------------------------------------------------------------------------------
# Get Dxx in the right association ROI
echo "Get Dxx in the right association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_medial_right.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_assoc_medial_right.nii.gz"

# Get Dxx in the right projection ROI
echo "Get Dxx in the right projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_medial_right.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_proj_medial_right.nii.gz"

# Get Dyy in the right projection ROI
echo "Get Dyy in the right projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dyy_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_medial_right.nii.gz" "$subject_output_dir/alps_dtifit_Dyy_proj_medial_right.nii.gz"

# Get Dzz in the right association ROI
echo "Get Dzz in the right association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dzz_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_medial_right.nii.gz" "$subject_output_dir/alps_dtifit_Dzz_assoc_medial_right.nii.gz"

# Get Dxx in the left association ROI
echo "Get Dxx in the left association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_medial_left.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_assoc_medial_left.nii.gz"

# Get Dxx in the left projection ROI
echo "Get Dxx in the left projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_medial_left.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_proj_medial_left.nii.gz"

# Get Dyy in the left projection ROI
echo "Get Dyy in the left projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dyy_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_medial_left.nii.gz" "$subject_output_dir/alps_dtifit_Dyy_proj_medial_left.nii.gz"

# Get Dzz in the left association ROI
echo "Get Dzz in the left association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dzz_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_medial_left.nii.gz" "$subject_output_dir/alps_dtifit_Dzz_assoc_medial_left.nii.gz"
# --------------------------------------------------------------------------------------------------------------------------------------------


# ANTERIOR AREA --------------------------------------------------------------------------------------------------------------------------------------------

# Get Dxx in the right association ROI
echo "Get Dxx in the right association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_anterior_right.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_assoc_anterior_right.nii.gz"

# Get Dxx in the right projection ROI
echo "Get Dxx in the right projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_anterior_right.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_proj_anterior_right.nii.gz"

# Get Dyy in the right projection ROI
echo "Get Dyy in the right projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dyy_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_anterior_right.nii.gz" "$subject_output_dir/alps_dtifit_Dyy_proj_anterior_right.nii.gz"

# Get Dzz in the right association ROI
echo "Get Dzz in the right association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dzz_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_anterior_right.nii.gz" "$subject_output_dir/alps_dtifit_Dzz_assoc_anterior_right.nii.gz"

# Get Dxx in the left association ROI
echo "Get Dxx in the left association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_anterior_left.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_assoc_anterior_left.nii.gz"

# Get Dxx in the left projection ROI
echo "Get Dxx in the left projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dxx_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_anterior_left.nii.gz" "$subject_output_dir/alps_dtifit_Dxx_proj_anterior_left.nii.gz"

# Get Dyy in the left projection ROI
echo "Get Dyy in the left projection ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dyy_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_proj_anterior_left.nii.gz" "$subject_output_dir/alps_dtifit_Dyy_proj_anterior_left.nii.gz"

# Get Dzz in the left association ROI
echo "Get Dzz in the left association ROI"
fslmaths "$subject_output_dir/alps_dtifit_Dzz_reg_JHU_1mm.nii.gz" -mul "$atlas_roi_dir/JHU-ICBM-FA-1mm_mask_ALPS_assoc_anterior_left.nii.gz" "$subject_output_dir/alps_dtifit_Dzz_assoc_anterior_left.nii.gz"
# --------------------------------------------------------------------------------------------------------------------------------------------


# MEDIAL RIGHT ALPS INDEX --------------------------------------------------------------------------------------------------------------------------------------------
mean_medial_right_Dxx_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_medial_right.nii.gz -M)" | bc)
echo "mean_medial_right_Dxx_assoc: $mean_medial_right_Dxx_assoc"

mean_medial_right_Dxx_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_medial_right.nii.gz -M)" | bc)
echo "mean_medial_right_Dxx_proj: $mean_medial_right_Dxx_proj"

mean_medial_right_Dxx=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_medial_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_medial_right.nii.gz -M))*0.5)" | bc)
echo "mean_medial_right_Dxx: $mean_medial_right_Dxx"

mean_medial_right_Dyy_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_medial_right.nii.gz -M)" | bc)
echo "mean_medial_right_Dyy_proj: $mean_medial_right_Dyy_proj"

mean_medial_right_Dzz_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_medial_right.nii.gz -M)" | bc)
echo "mean_medial_right_Dzz_assoc: $mean_medial_right_Dzz_assoc"

mean_medial_right_Dyyproj_Dzzassoc=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_medial_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_medial_right.nii.gz -M))*0.5)" | bc)
echo "mean_medial_right_Dyyproj_Dzzassoc: $mean_medial_right_Dyyproj_Dzzassoc"

ALPS_index_medial_right=$(echo "scale = 6; (($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_medial_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_medial_right.nii.gz -M))*0.5)/(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_medial_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_medial_right.nii.gz -M))*0.5)" | bc)
echo "ALPS_index_medial_right: $ALPS_index_medial_right"
# --------------------------------------------------------------------------------------------------------------------------------------------


# MEDIAL LEFT ALPS INDEX --------------------------------------------------------------------------------------------------------------------------------------------
mean_medial_left_Dxx_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_medial_left.nii.gz -M)" | bc)
echo "mean_medial_left_Dxx_assoc: $mean_medial_left_Dxx_assoc"

mean_medial_left_Dxx_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_medial_left.nii.gz -M)" | bc)
echo "mean_medial_left_Dxx_proj: $mean_medial_left_Dxx_proj"

mean_medial_left_Dxx=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_medial_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_medial_left.nii.gz -M))*0.5)" | bc)
echo "mean_medial_left_Dxx: $mean_medial_left_Dxx"

mean_medial_left_Dyy_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_medial_left.nii.gz -M)" | bc)
echo "mean_medial_left_Dyy_proj: $mean_medial_left_Dyy_proj"

mean_medial_left_Dzz_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_medial_left.nii.gz -M)" | bc)
echo "mean_medial_left_Dzz_assoc: $mean_medial_left_Dzz_assoc"

mean_medial_left_Dyyproj_Dzzassoc=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_medial_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_medial_left.nii.gz -M))*0.5)" | bc)
echo "mean_medial_left_Dyyproj_Dzzassoc: $mean_medial_left_Dyyproj_Dzzassoc"

ALPS_index_medial_left=$(echo "scale = 6; (($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_medial_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_medial_left.nii.gz -M))*0.5)/(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_medial_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_medial_left.nii.gz -M))*0.5)" | bc)
echo "ALPS_index_medial_left: $ALPS_index_medial_left"
# --------------------------------------------------------------------------------------------------------------------------------------------

# MEDIAL ALPS INDEX (right-left average)--------------------------------------------------------------------------------------------------------------------------------------------
ALPS_index_medial=$(echo "scale=6; ($ALPS_index_medial_left + $ALPS_index_medial_right) / 2" | bc)
echo "ALPS_index_medial: $ALPS_index_medial"
# --------------------------------------------------------------------------------------------------------------------------------------------

# ANTERIOR RIGHT ALPS INDEX
mean_anterior_right_Dxx_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_anterior_right.nii.gz -M)" | bc)
echo "mean_anterior_right_Dxx_assoc: $mean_anterior_right_Dxx_assoc"

mean_anterior_right_Dxx_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_anterior_right.nii.gz -M)" | bc)
echo "mean_anterior_right_Dxx_proj: $mean_anterior_right_Dxx_proj"

mean_anterior_right_Dxx=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_anterior_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_anterior_right.nii.gz -M))*0.5)" | bc)
echo "mean_anterior_right_Dxx: $mean_anterior_right_Dxx"

mean_anterior_right_Dyy_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_anterior_right.nii.gz -M)" | bc)
echo "mean_anterior_right_Dyy_proj: $mean_anterior_right_Dyy_proj"

mean_anterior_right_Dzz_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_anterior_right.nii.gz -M)" | bc)
echo "mean_anterior_right_Dzz_assoc: $mean_anterior_right_Dzz_assoc"

mean_anterior_right_Dyyproj_Dzzassoc=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_anterior_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_anterior_right.nii.gz -M))*0.5)" | bc)
echo "mean_anterior_right_Dyyproj_Dzzassoc: $mean_anterior_right_Dyyproj_Dzzassoc"

ALPS_index_anterior_right=$(echo "scale = 6; (($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_anterior_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_anterior_right.nii.gz -M))*0.5)/(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_anterior_right.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_anterior_right.nii.gz -M))*0.5)" | bc)
echo "ALPS_index_anterior_right: $ALPS_index_anterior_right"


# ANTERIOR LEFT ALPS INDEX
mean_anterior_left_Dxx_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_anterior_left.nii.gz -M)" | bc)
echo "mean_anterior_left_Dxx_assoc: $mean_anterior_left_Dxx_assoc"

mean_anterior_left_Dxx_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_anterior_left.nii.gz -M)" | bc)
echo "mean_anterior_left_Dxx_proj: $mean_anterior_left_Dxx_proj"

mean_anterior_left_Dxx=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_anterior_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_anterior_left.nii.gz -M))*0.5)" | bc)
echo "mean_anterior_left_Dxx: $mean_anterior_left_Dxx"

mean_anterior_left_Dyy_proj=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_anterior_left.nii.gz -M)" | bc)
echo "mean_anterior_left_Dyy_proj: $mean_anterior_left_Dyy_proj"

mean_anterior_left_Dzz_assoc=$(echo "$(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_anterior_left.nii.gz -M)" | bc)
echo "mean_anterior_left_Dzz_assoc: $mean_anterior_left_Dzz_assoc"

mean_anterior_left_Dyyproj_Dzzassoc=$(echo "(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_anterior_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_anterior_left.nii.gz -M))*0.5)" | bc)
echo "mean_anterior_left_Dyyproj_Dzzassoc: $mean_anterior_left_Dyyproj_Dzzassoc"

ALPS_index_anterior_left=$(echo "scale = 6; (($(fslstats $subject_output_dir/alps_dtifit_Dxx_proj_anterior_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dxx_assoc_anterior_left.nii.gz -M))*0.5)/(($(fslstats $subject_output_dir/alps_dtifit_Dyy_proj_anterior_left.nii.gz -M) + $(fslstats $subject_output_dir/alps_dtifit_Dzz_assoc_anterior_left.nii.gz -M))*0.5)" | bc)
echo "ALPS_index_anterior_left: $ALPS_index_anterior_left"

# ANTERIOR ALPS INDEX (right-left average)--------------------------------------------------------------------------------------------------------------------------------------------
ALPS_index_anterior=$(echo "scale=6; ($ALPS_index_anterior_left + $ALPS_index_anterior_right) / 2" | bc)
echo "ALPS_index_anterior: $ALPS_index_anterior"
# --------------------------------------------------------------------------------------------------------------------------------------------

# RIGHT ALPS INDEX (medial-anterior average)
ALPS_index_right=$(echo "scale=6; ($ALPS_index_anterior_right + $ALPS_index_medial_right) / 2" | bc)
echo "ALPS_index_right: $ALPS_index_right"

# LEFT ALPS INDEX (medial-anterior average)
ALPS_index_left=$(echo "scale=6; ($ALPS_index_anterior_left + $ALPS_index_medial_left) / 2" | bc)
echo "ALPS_index_left: $ALPS_index_left"

# Create the output results csv file with header
echo "ALPS_index_right,ALPS_index_left,ALPS_index_anterior,ALPS_index_medial,meanDxx_anterior_assoc_right,meanDxx_anterior_proj_right,meanDxx_anterior_right,meanDyy_anterior_proj_right,meanDzz_anterior_assoc_right,meanDyy_Dzz_anterior_right,ALPS_index_anterior_right,meanDxx_anterior_assoc_left,meanDxx_anterior_proj_left,meanDxx_anterior_left,meanDyy_anterior_proj_left,meanDzz_anterior_assoc_left,meanDyy_Dzz_anterior_left,ALPS_index_anterior_left,meanDxx_medial_assoc_right,meanDxx_medial_proj_right,meanDxx_medial_right,meanDyy_medial_proj_right,meanDzz_medial_assoc_right,meanDyy_Dzz_medial_right,ALPS_index_medial_right,meanDxx_medial_assoc_left,meanDxx_medial_proj_left,meanDxx_medial_left,meanDyy_medial_proj_left,meanDzz_medial_assoc_left,meanDyy_Dzz_medial_left,ALPS_index_medial_left" >> $subject_output_dir/${subject_id}_alps_index_results.csv


# Save the results in the csv file
echo "$ALPS_index_right,$ALPS_index_left,$ALPS_index_anterior,$ALPS_index_medial,$mean_anterior_right_Dxx_assoc,$mean_anterior_right_Dxx_proj,$mean_anterior_right_Dxx,$mean_anterior_right_Dyy_proj,$mean_anterior_right_Dzz_assoc,$mean_anterior_right_Dyyproj_Dzzassoc,$ALPS_index_anterior_right,$mean_anterior_left_Dxx_assoc,$mean_anterior_left_Dxx_proj,$mean_anterior_left_Dxx,$mean_anterior_left_Dyy_proj,$mean_anterior_left_Dzz_assoc,$mean_anterior_left_Dyyproj_Dzzassoc,$ALPS_index_anterior_left,$mean_medial_right_Dxx_assoc,$mean_medial_right_Dxx_proj,$mean_medial_right_Dxx,$mean_medial_right_Dyy_proj,$mean_medial_right_Dzz_assoc,$mean_medial_right_Dyyproj_Dzzassoc,$ALPS_index_medial_right,$mean_medial_left_Dxx_assoc,$mean_medial_left_Dxx_proj,$mean_medial_left_Dxx,$mean_medial_left_Dyy_proj,$mean_medial_left_Dzz_assoc,$mean_medial_left_Dyyproj_Dzzassoc,$ALPS_index_medial_left" >> $subject_output_dir/${subject_id}_alps_index_results.csv

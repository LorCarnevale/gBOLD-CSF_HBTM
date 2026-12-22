import subprocess
import os
import nibabel as nib
import numpy as np
import pandas as pd


def run(cmd):
    """Prints and executes a shell command"""
    print("\n>>> Running:")
    print(cmd)
    subprocess.run(cmd, shell=True, check=True)

def mask_is_not_empty(mask_path):
    # Run fslstats to get the number of non-zero voxels
    result = subprocess.run(
        ["fslstats", mask_path, "-V"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True  # raises exception if fslstats fails
    )

    # Extract the count from the output
    count = int(result.stdout.strip().split()[0])
    return count > 0

def get_last_timepoint(nifti_path):
    """Returns the last timepoint index (dim4 - 1)"""
    cmd = f"fslval {nifti_path} dim4"
    result = subprocess.check_output(cmd, shell=True).decode().strip()
    print(f"Image has {result} timepoints. Using indices 0 to {int(result)-1}.")
    return int(result) - 1

def get_z_dim(nifti_path):
    """Returns the number of slices in Z dimension (dim3)"""
    cmd = f"fslval {nifti_path} dim3"
    result = subprocess.check_output(cmd, shell=True).decode().strip()
    print(f"Z-dimension (number of slices) = {result}")
    return int(result)

def dilate_mask_direction(input_path, output_path, shift=1, axis=2):
    """
    Dilate a binary mask by shifting it along a given axis and combining
    with the original mask.

    Parameters:
        input_path (str): Path to the input NIfTI mask.
        output_path (str): Path where the dilated mask will be saved.
        shift (int): Number of voxels to shift (positive for +axis, negative for -axis).
        axis (int): Axis index along which to shift (0=x, 1=y, 2=z).
    """
    # Load image
    img = nib.load(input_path)
    data = img.get_fdata().astype(bool)

    # Shift mask
    shifted = np.roll(data, shift=shift, axis=axis)

    # Zero out wrap-around effects
    slicer = [slice(None)] * data.ndim
    if shift > 0:
        slicer[axis] = slice(0, shift)
    else:
        slicer[axis] = slice(shift, None)
    shifted[tuple(slicer)] = False

    # Combine original and shifted masks
    dilated = np.logical_or(data, shifted).astype(np.uint8)

    # Save result
    dil_img = nib.Nifti1Image(dilated, img.affine, img.header)
    nib.save(dil_img, output_path)

def csf_mask_creation(fmriprep_dir, gbold_csf_dir, session, task, subject_id):
    """Process one subject: compute derivative ROI and CSF signal time series"""
    print(f"\n===== Processing subject: {subject_id} =====")


    subject_id = "sub-" + subject_id
    fmriprep_subj_dir = f"{fmriprep_dir}/{subject_id}"
    gbold_csf_subj_dir = f"{gbold_csf_dir}/{subject_id}"

    # Functional processed data
    gbold_csf_func_dir = f"{gbold_csf_subj_dir}/{session}/func"
    raw_bold_filename_root = f"{subject_id}_{session}{task}_bold"
    bold_st_mc = f"{gbold_csf_func_dir}/{raw_bold_filename_root}_st_mc.nii.gz"

    # List session folders starting with 'ses-' inside bids subject directory
    sessions = [d for d in os.listdir(fmriprep_subj_dir) if
                d.startswith("ses-") and os.path.isdir(os.path.join(fmriprep_subj_dir, d))]

    if len(sessions) == 1:
        # Anatomical
        anat_input_dir = f"{fmriprep_subj_dir}/{session}/anat"
        gbold_csf_anat_dir = f"{gbold_csf_subj_dir}/{session}/anat"
        t1w_filename = f"{subject_id}_{session}_desc-preproc_T1w.nii.gz"
        t1w = f"{anat_input_dir}/{t1w_filename}"
    else:
        # Anatomical
        anat_input_dir = f"{fmriprep_subj_dir}/anat"
        gbold_csf_anat_dir = f"{gbold_csf_subj_dir}/anat"
        t1w_filename = f"{subject_id}_desc-preproc_T1w.nii.gz"
        t1w = f"{anat_input_dir}/{t1w_filename}"


    
    bold_mean = f"{gbold_csf_func_dir}/{raw_bold_filename_root}_mean.nii.gz"

    # Define intermediate and output file paths
    brainstem_mask_3D_func = f"{gbold_csf_anat_dir}/{subject_id}_{session}_brainstem_mask_3D_func.nii.gz"
    brainstem_mask_3D_func_dilated = f"{gbold_csf_anat_dir}/{subject_id}_{session}_brainstem_mask_3D_func_dilated.nii.gz"
    brainstem_mask_2D_func = f"{gbold_csf_anat_dir}/{subject_id}_{session}_brainstem_mask_2D.nii.gz"
    brainstem_mask_2D_func_dilated = f"{gbold_csf_anat_dir}/{subject_id}_{session}_CSF_brainstem_mask.nii.gz"

    temp_t0      = f"{gbold_csf_func_dir}/{subject_id}_temp_t0.nii.gz"
    temp_t1      = f"{gbold_csf_func_dir}/{subject_id}_temp_t1.nii.gz"
    diff         = f"{gbold_csf_func_dir}/{subject_id}_temp_diff.nii.gz"
    diff_abs     = f"{gbold_csf_func_dir}/{subject_id}_temp_diff_abs.nii.gz"
    diff_abs_mean= f"{gbold_csf_func_dir}/{subject_id}_temp_diff_abs_Tmean.nii.gz"
    bottom_slice = f"{gbold_csf_func_dir}/{subject_id}_bottom_slice.nii.gz"
    zscore_img   = f"{gbold_csf_func_dir}/{subject_id}_bottom_slice_z.nii.gz"
    CSF_mask   = f"{gbold_csf_func_dir}/{subject_id}_CSF_mask.nii.gz"
    CSF_mask_brainstem = f"{gbold_csf_func_dir}/{subject_id}_CSF_mask_brainstem.nii.gz"
    bold_fully_processed = f"{gbold_csf_func_dir}/{raw_bold_filename_root}_st_mc_bp_z.nii.gz"
    bold_fully_processed_bottom_slice = f"{bold_fully_processed}_bottom_slice.nii.gz"

    # Steps 1 to 8 create a 2D binary mask at the bottom axial slice. The CSF signal will be extracted from this mask.
    # The mask is intended to capture CSF-dominated voxels by identifying locations
    # with large temporal signal fluctuations across the fMRI time series.

    # 1. Determine number of timepoints
    last_tp = get_last_timepoint(bold_st_mc)

    # 2. Extract volumes 0..last_tp-1 and 1..last_tp
    run(f"fslroi {bold_st_mc} {temp_t0} 0 {last_tp}")
    run(f"fslroi {bold_st_mc} {temp_t1} 1 {last_tp}")

    # 3. Compute forward temporal difference
    run(f"fslmaths {temp_t1} -sub {temp_t0} {diff}")

    # 4. Absolute value of the difference
    run(f"fslmaths {diff} -abs {diff_abs}")

    # 5. Mean across time of absolute difference
    run(f"fslmaths {diff_abs} -Tmean {diff_abs_mean}")

    # 6. Extract bottom slice (z-index 0)
    run(f"fslroi {diff_abs_mean} {bottom_slice} 0 -1 0 -1 0 1")

    # 7. Compute spatial mean and std for z-scoring the slice
    mean = float(subprocess.check_output(f"fslstats {bottom_slice} -M", shell=True).decode().strip())
    std  = float(subprocess.check_output(f"fslstats {bottom_slice} -S", shell=True).decode().strip())
    print(f"Bottom slice mean = {mean:.6f}, std = {std:.6f}")

    # 8. Z-score the bottom slice and threshold outliers (z>5)
    run(f"fslmaths {bottom_slice} -sub {mean} -div {std} {zscore_img}")
    run(f"fslmaths {zscore_img} -thr 5 -bin {CSF_mask}")
    print(f"Outlier mask (2D) created at: {CSF_mask}")

    # Steps 9–14 generate a brainstem-restricted version of the CSF outlier mask.
    # The goal is to spatially constrain the previously defined CSF-dominated voxels
    # to regions anatomically close to the brainstem, where CSF inflow/outflow effects
    # are expected to be most prominent.

    # 9. Use FIRST to segment the brainstem in the T1w
    run(f"run_first_all -i {t1w} -s BrStem -o {gbold_csf_anat_dir}/T1w_brainstem")
    print(f"FIRST Brainstem mask created at: {gbold_csf_anat_dir}/T1w_brainstem-BrStem_corr.nii.gz")

    # 10. Register the brainstem mask from T1 to functional space
    run(f"flirt -in {gbold_csf_anat_dir}/T1w_brainstem-BrStem_first.nii.gz -ref {bold_mean} -applyxfm -init {gbold_csf_func_dir}/T1_to_func.mat -interp nearestneighbour -out {brainstem_mask_3D_func}")
    print(f"Brainstem mask registered to functional space: {brainstem_mask_3D_func}")

    # 10.5 Dilate the 3D brainstem mask (3 voxels)
    run(f"fslmaths {brainstem_mask_3D_func} -dilD -dilD -dilD {brainstem_mask_3D_func_dilated}")
    print(f"Dilated 3D brainstem mask: {brainstem_mask_3D_func_dilated}")

    dilate_mask_direction(brainstem_mask_3D_func_dilated, brainstem_mask_3D_func_dilated, shift=7, axis=2)

    # 11. Extract the bottom slice from the brainstem mask
    run(f"fslroi {brainstem_mask_3D_func_dilated} {brainstem_mask_2D_func_dilated} 0 -1 0 -1 0 1")
    print(f"Extracted bottom slice of brainstem mask: {brainstem_mask_2D_func_dilated}")


    if mask_is_not_empty(brainstem_mask_2D_func_dilated):
        print(f"Brainstem mask is not empty: {brainstem_mask_2D_func_dilated}")
        # 12. Binarize the brainstem mask
        run(f"fslmaths {brainstem_mask_2D_func_dilated} -bin {brainstem_mask_2D_func_dilated}")
        print(f"Binarized brainstem mask: {brainstem_mask_2D_func_dilated}")

        # 13. Apply the dilated brainstem mask to the z>5 mask to only include the signal close to the brainstem
        run(f"fslmaths {CSF_mask} -mul {brainstem_mask_2D_func_dilated} {CSF_mask_brainstem}")
        print(f"Masked z>5 mask filtered with brainstem mask: {CSF_mask_brainstem}")
    else:
        print(f"Brainstem mask is empty: {brainstem_mask_2D_func_dilated}")
        # If the brainstem mask is empty, use the original z>5 mask


    # 15. Cleanup intermediate files
    cleanup_files = [

        temp_t0, temp_t1, diff, diff_abs, diff_abs_mean,
        bottom_slice, zscore_img, bold_fully_processed_bottom_slice
    ]
    for f in cleanup_files:
        if os.path.exists(f):
            os.remove(f)
            print(f"Deleted intermediate file: {f}")


def process_subject(gbold_csf_dir,session,task,subject_id, brain_stem_mask_correction):
    """Process one subject: compute derivative ROI and CSF signal time series"""
    print(f"\n===== Processing subject: {subject_id} =====")
    subject_id = "sub-" + subject_id

    # Check if processed BOLD file exists
    gbold_csf_func_dir = f"{gbold_csf_dir}/{subject_id}/{session}/func"
    processed_bold_filename_root = f"{subject_id}_{session}{task}_bold"
    processed_bold = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc.nii.gz"
    if not os.path.exists(processed_bold):
        raise FileNotFoundError(f"Processed BOLD file not found: {processed_bold}")

    # input files
    CSF_mask = f"{gbold_csf_func_dir}/{subject_id}_CSF_mask.nii.gz"
    CSF_mask_brainstem = f"{gbold_csf_func_dir}/{subject_id}_CSF_mask_brainstem.nii.gz"
    bold_st_mc = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc.nii.gz"
    bold_st_mc_bp = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc_bp.nii.gz"
    bold_fully_processed = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc_bp_z.nii.gz"

    # intermediary files
    bold_st_mc_bottom_slice = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc_bottom_slice.nii.gz"
    bold_st_mc_bp_bottom_slice = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc_bp_bottom_slice.nii.gz"
    bold_fully_processed_bottom_slice = f"{gbold_csf_func_dir}/{processed_bold_filename_root}_st_mc_bp_z_bottom_slice.nii.gz"

    # output files
    csf_signal_st_mc = f"{gbold_csf_func_dir}/{subject_id}_{session}{task}_csf_signal_st_mc.txt"
    csf_signal_st_mc_bp = f"{gbold_csf_func_dir}/{subject_id}_{session}{task}_csf_signal_st_mc_bp.txt"
    csf_signal = f"{gbold_csf_func_dir}/{subject_id}_{session}{task}_csf_signal.txt"

    # Extract slice 0 across all timepoints
    run(f"fslroi {bold_st_mc} {bold_st_mc_bottom_slice} 0 -1 0 -1 0 1 0 -1")
    print(f"Extracted bottom slice of st_mc bold: {bold_st_mc_bottom_slice}")
    run(f"fslroi {bold_st_mc_bp} {bold_st_mc_bp_bottom_slice} 0 -1 0 -1 0 1 0 -1")
    print(f"Extracted bottom slice of st_mc_bp bold: {bold_st_mc_bp_bottom_slice}")
    run(f"fslroi {bold_fully_processed} {bold_fully_processed_bottom_slice} 0 -1 0 -1 0 1 0 -1")
    print(f"Extracted bottom slice of fully processed bold: {bold_fully_processed_bottom_slice}")


    if brain_stem_mask_correction == 'yes' and os.path.exists(CSF_mask_brainstem):
        print("Brainstem mask correction is enabled.")
        # Calculate CSF mean timeseries using mask z>5 furtherly masked by the brainstem mask
        run(f"fslmeants -i {bold_st_mc_bottom_slice} -o {csf_signal_st_mc} -m {CSF_mask_brainstem}")
        print(f"CSF st_mc mean timeseries (only brainstem) saved to: {csf_signal_st_mc}")
        run(f"fslmeants -i {bold_st_mc_bp_bottom_slice} -o {csf_signal_st_mc_bp} -m {CSF_mask_brainstem}")
        print(f"CSF st_mc_bp mean timeseries (only brainstem) saved to: {csf_signal_st_mc_bp}")
        run(f"fslmeants -i {bold_fully_processed_bottom_slice} -o {csf_signal} -m {CSF_mask_brainstem}")
        print(f"CSF mean timeseries (only brainstem) saved to: {csf_signal}")
    else:
        # Calculate CSF mean timeseries using mask z>5 of the bottom slice as it is
        run(f"fslmeants -i {bold_st_mc_bottom_slice} -o {csf_signal_st_mc} -m {CSF_mask}")
        print(f"CSF st_mc mean timeseries saved to: {csf_signal_st_mc}")
        run(f"fslmeants -i {bold_st_mc_bp_bottom_slice} -o {csf_signal_st_mc_bp} -m {CSF_mask}")
        print(f"CSF st_mc_bp mean timeseries saved to: {csf_signal_st_mc_bp}")
        run(f"fslmeants -i {bold_fully_processed_bottom_slice} -o {csf_signal} -m {CSF_mask}")
        print(f"CSF mean timeseries saved to: {csf_signal}")

    # 17. Cleanup intermediate files
    cleanup_files = []
    for f in cleanup_files:
        if os.path.exists(f):
            os.remove(f)
            print(f"Deleted intermediate file: {f}")


if __name__ == "__main__":

    # Set the base directory where MRI data in BIDS format is stored
    base_dir = "/home/lorenzocarnevale/data_paper_NatComm/bids_data_input"
    # Set the directory where files for gbold-csf coupling calculation are stored,
    # same as the one used in gBOLD_signal_extraction.py
    gbold_csf_dir = "/home/lorenzocarnevale/data_paper_NatComm/data_output2/gbold_csf_coupling"
    #Set the session
    session = "ses-V0"

    # Excel file with list of subjects to process
    list_subjects_path = f"code_pipeline_NatComm/gbold_csf_coupling/list_subjects_{session}.xlsx"

    # Set the type of task if needed
    task = "_task-rest"

    # Read Excel with subject list
    df_subjects = pd.read_excel(list_subjects_path)

    # Extract first column as list
    subjects = df_subjects.iloc[:, 0].dropna().astype(str).tolist()

    print("Subjects to process: ", len(subjects))

    fmriprep_dir = f"{base_dir}/derivatives/fmriprep"


    # PART 1: CSF mask creation

    # Example of raw fMRI file path: base_dir/sub-XX/ses-XX/func/sub-XX_ses-XX_task-rest_bold.nii.gz
    for subj in subjects:
        try:
            csf_mask_creation(fmriprep_dir, gbold_csf_dir, session, task, subj)
        except subprocess.CalledProcessError as e:
            print(f"Error while processing subject {subj}: {e}")



    # PART 2: CSF signal extraction

    # Build dictionary: {subject: "yes"/"no"}
    brainstem_correction_flag = (
        df_subjects
        .dropna(subset=[df_subjects.columns[0]])
        .assign(
            subject=df_subjects.iloc[:, 0].astype(str),
            use_csf_mask=df_subjects["use_brainstem_corrected_csf_mask"].astype(str).str.strip().str.lower()
        )
        .set_index("subject")["use_brainstem_corrected_csf_mask"]
        .to_dict()
    )


    print("Subjects to process:", len(subjects))
    print("Number of entries in brainstem_correction_flag dictionary:", len(brainstem_correction_flag))


    for subj in subjects:
        try:
            #Use subj and the corresponding brainstem_correction_flag to process each subject
            print(f"Processing subject {subj} with brainstem correction: {brainstem_correction_flag[subj]}")
            process_subject(gbold_csf_dir,session,task,subj,brainstem_correction_flag[subj])

        except subprocess.CalledProcessError as e:
            print(f"Error while processing subject {subj}: {e}")

    with open(f"{gbold_csf_dir}/CSF_signal_calculation_specs_{session}.txt", "w") as f:

        f.write(f"input_dir = {gbold_csf_dir}\n")
        f.write(f"subjects list file = {list_subjects_path}\n")
        f.write(f"Session = {session}\n")
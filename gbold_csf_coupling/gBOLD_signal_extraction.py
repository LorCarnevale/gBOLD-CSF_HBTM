import os
import subprocess
import pandas as pd

"""
================================================================================
GBOLD-CSF COUPLING PREPROCESSING PIPELINE
================================================================================

Purpose
-------
This script preprocesses resting-state BOLD fMRI data and extracts the global
grey-matter BOLD signal required for subsequent gBOLD-CSF coupling analyses.

The preprocessing pipeline includes:

1. Slice-timing correction
   - Corrects temporal differences in image acquisition between slices.

2. Motion correction
   - Performs rigid-body motion correction using FSL MCFLIRT.

3. Temporal filtering
   - Applies band-pass filtering (0.01-0.1 Hz) to retain low-frequency BOLD
     fluctuations relevant for resting-state analyses.

4. BOLD signal normalization
   - Computes voxel-wise temporal z-scores.

5. Functional-to-anatomical registration
   - Registers the mean BOLD image to the subject's preprocessed T1-weighted
     image using affine registration.

6. Anatomical preprocessing and normalization
   - Performs skull stripping of the T1-weighted image using FreeSurfer
     mri_synthstrip.
   - Registers the skull-stripped T1 image to MNI152 2mm space.
   - Computes inverse transformations to allow propagation of MNI masks into
     native functional space.

7. Grey-matter mask transformation
   - Transforms a standard MNI grey-matter mask into subject functional space.

8. Global grey-matter BOLD signal extraction
   - Extracts:
        a) motion-corrected BOLD signal
        b) motion-corrected + band-pass filtered BOLD signal
        c) motion-corrected + band-pass filtered + z-scored BOLD signal

9. Anatomical-to-functional transformation
   - Registers the T1-weighted image into functional space for further ROI
     definition (e.g., CSF extraction).

The resulting global BOLD time series can subsequently be used together with
CSF-related signals to compute gBOLD-CSF coupling amplitude and lag metrics.


Directory organization
----------------------

Input BIDS dataset:

base_dir/
|
|-- sub-XXXX/
|   |
|   |-- ses-V0/
|       |
|       |-- func/
|       |   |
|       |   |-- sub-XXXX_ses-V0_task-rest_bold.nii.gz
|       |
|       |-- anat/
|           |
|           |-- sub-XXXX_ses-V0_desc-preproc_T1w.nii.gz
|
|-- derivatives/
    |
    |-- fmriprep/
        |
        |-- sub-XXXX/
            |
            |-- ses-V0/
                |
                |-- anat/
                |
                |-- func/


Output directory:

gbold_csf_dir/
|
|-- sub-XXXX/
    |
    |-- ses-V0/
        |
        |-- func/
        |   |
        |   |-- *_bold_st.nii.gz
        |   |       Slice-timing corrected BOLD
        |   |
        |   |-- *_bold_st_mc.nii.gz
        |   |       Slice-timing + motion corrected BOLD
        |   |
        |   |-- *_bold_st_mc_bp.nii.gz
        |   |       Band-pass filtered BOLD
        |   |
        |   |-- *_bold_st_mc_bp_z.nii.gz
        |   |       Z-scored BOLD
        |   |
        |   |-- *_gbold_signal.txt
        |           Extracted global grey-matter BOLD signal
        |
        |-- anat/
            |
            |-- *_synthstrip.nii.gz
            |       Skull-stripped T1 image
            |
            |-- *_desc-preproc_T1w_MNI_2mm.nii.gz
            |       T1 registered to MNI space
            |
            |-- MNI_to_T1.mat
                    Transformation matrix MNI -> native T1


Required software
-----------------

The script requires:

- FSL
    - slicetimer
    - mcflirt
    - fslmaths
    - flirt
    - convert_xfm
    - fslmeants

- FreeSurfer
    - mri_synthstrip


Main parameters to modify
-------------------------

session:
    BIDS session identifier (e.g., ses-V0).
    The script automatically loads the corresponding subject list from:
    list_subjects_<session>.xlsx

subjects:
    Automatically extracted from the first column of the Excel file.
    Subject IDs should be provided without the "sub-" prefix
    (e.g., RF004, RF007, ...).
    Additional columns in the Excel file are ignored.

list_subjects_<session>.xlsx:
    Excel file containing the subjects to process.
    The first column must contain the subject IDs.
    The file should be located in the same directory as the script.

TR:
    Repetition time of the BOLD acquisition in seconds.

base_dir:
    Root folder containing the BIDS dataset.

input_dir:
    fMRIPrep derivatives folder.

MNI_atlas_dir:
    Folder containing standard MNI images and masks.

gbold_csf_dir:
    Output folder where all intermediate and final files are stored.


Notes
-----
- The script assumes a BIDS-compliant dataset.
- Subject folders should follow the naming convention sub-XXXX.
- All transformations are computed using affine registration.
- Grey-matter mask propagation uses nearest-neighbour interpolation to preserve
  binary mask values.
- Existing output files are overwritten unless cleaning commands are enabled.
================================================================================
"""
# Set the base directory where MRI data in BIDS format is stored
base_dir = "/home/lorenzocarnevale/data_paper_NatComm/bids_data_input"
# Set the output directory for gbold-csf coupling
gbold_csf_dir = "/home/lorenzocarnevale/data_paper_NatComm/data_output2/gbold_csf_coupling"
os.makedirs(gbold_csf_dir, exist_ok=True)
session = "ses-V0"

# Excel file with list of subjects
list_subjects_path = f"code_pipeline_NatComm/gbold_csf_coupling/list_subjects_{session}.xlsx"
# Directory with
MNI_atlas_dir = "code_pipeline_NatComm/gbold_csf_coupling/MNI_atlases"

# Set the type of task if needed
task = "_task-rest"
# Set the repetition time (in seconds)
TR = "1.7"


input_dir = f"{base_dir}/derivatives/fmriprep"
# Read Excel
df_subjects = pd.read_excel(list_subjects_path)

# Extract first column as list
subjects = df_subjects.iloc[:, 0].dropna().astype(str).tolist()

print("Subjects to process: ", len(subjects))
# Example of raw fMRI file path: base_dir/sub-XX/ses-XX/func/sub-XX_ses-XX_task-rest_bold.nii.gz

tr = float(TR)

highpass_cutoff_filtering = 0.01
lowpass_cutoff_filtering = 0.1

# Paths to standard MNI files
mni_gm_mask = os.path.join(MNI_atlas_dir,"MNI-grey_matter_mask_2mm.nii.gz")
mni_t1 = os.path.join(MNI_atlas_dir,"MNI152_T1_2mm.nii.gz")
mni_t1_brain = os.path.join(MNI_atlas_dir,"MNI152_T1_2mm_brain.nii.gz")

with open(f"{gbold_csf_dir}/gBOLD_calculation_specs_{session}.txt", "w") as f:
    f.write(f"base_dir = {base_dir}\n")
    f.write(f"input_dir = {input_dir}\n")
    f.write(f"subjects list file = {list_subjects_path}\n")
    f.write(f"Session = {session}\n")
    f.write(f"TR = {TR}\n")
    f.write(f"Pass-band filterings (Hz) = {highpass_cutoff_filtering} - {lowpass_cutoff_filtering}\n")
    f.write(f"output_dir = {gbold_csf_dir}\n")


for sub in subjects:
    print(f"Processing {sub}...")
    #concatenate "sub-" with subject id

    sub = "sub-" + sub  # Ensure sub is in the format sub-XX
    output_func_dir = os.path.join(gbold_csf_dir, sub, session, "func")
    os.makedirs(output_func_dir, exist_ok=True)
    #clean output_func_dir
    #for f in os.listdir(output_func_dir):
    #    os.remove(os.path.join(output_func_dir, f))

    # Input raw bold file path (base_dir/sub-XX/ses-XX/func/sub-XX_ses-XX_task-rest_bold.nii.gz)
    bold_raw = os.path.join(base_dir, sub, session, "func", f"{sub}_{session}{task}_bold.nii.gz")

    # Directories for derivatives outputs
    input_sub_dir = os.path.join(input_dir, sub) #fmriprep/sub-XX
    input_func_dir = os.path.join(input_dir, sub, session, "func") #fmriprep/sub-XX/ses-XX/func/

    # List session folders starting with 'ses-' inside subject directory
    sessions = [d for d in os.listdir(input_sub_dir) if d.startswith("ses-") and os.path.isdir(os.path.join(input_sub_dir, d))]

    if len(sessions) == 1:
        # Single session: anat_dir inside that session folder
        input_anat_dir = os.path.join(input_sub_dir, sessions[0], "anat")
        output_anat_dir = os.path.join(gbold_csf_dir, sub, sessions[0], "anat")
        os.makedirs(output_anat_dir, exist_ok=True)
        t1_preproc = os.path.join(input_anat_dir, f"{sub}_{session}_desc-preproc_T1w.nii.gz")
        t1_to_MNI_img = os.path.join(input_anat_dir, f"{sub}_{session}_desc-preproc_T1w_MNI_2mm.nii.gz")
    else:
        # Multiple sessions: anat_dir at subject level (no session subfolder)
        input_anat_dir = os.path.join(input_sub_dir, "anat")
        output_anat_dir = os.path.join(gbold_csf_dir, sub, "anat")
        os.makedirs(output_anat_dir, exist_ok=True)
        t1_preproc = os.path.join(input_anat_dir, f"{sub}_desc-preproc_T1w.nii.gz")
        t1_to_MNI_img = os.path.join(input_anat_dir, f"{sub}_desc-preproc_T1w_MNI_2mm.nii.gz")

    # Clean output_anat_dir
    #for f in os.listdir(output_anat_dir):
    #    os.remove(os.path.join(output_anat_dir, f))

    print(f"{sub} sessions: {sessions}")
    print(f"Anat input directory set to: {input_anat_dir}")
    print(f"T1w directory set to: {t1_preproc}")


    # Output paths for intermediate files
    bold_st = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_st.nii.gz")
    bold_st_mc = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_st_mc.nii.gz")
    bold_st_mc_bp = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_st_mc_bp.nii.gz")
    bold_mean = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_mean.nii.gz")
    bold_std = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_std.nii.gz")
    bold_st_mc_bp_z = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_st_mc_bp_z.nii.gz")
    bold_mean_regT1 = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_mean_regT1.nii.gz")
    func_to_T1_mat = os.path.join(output_func_dir, "func_to_T1.mat")
    t1_to_MNI_mat = os.path.join(output_func_dir, "T1_to_MNI.mat")

    MNI_to_T1_mat = os.path.join(output_anat_dir, "MNI_to_T1.mat")
    T1_to_func_mat = os.path.join(output_func_dir, "T1_to_func.mat")
    MNI_to_func_mat = os.path.join(output_func_dir, "MNI_to_func.mat")
    gm_mask_reg2func = os.path.join(output_func_dir, f"{sub}_{session}{task}_MNI_gm_mask_reg2func.nii.gz")
    gbold_signal = os.path.join(output_func_dir, f"{sub}_{session}{task}_gbold_signal.txt")
    gbold_signal_st_mc = os.path.join(output_func_dir, f"{sub}_{session}{task}_gbold_signal_st_mc.txt")
    gbold_signal_st_mc_bp = os.path.join(output_func_dir, f"{sub}_{session}{task}_gbold_signal_st_mc_bp.txt")
    t1_reg2func = os.path.join(output_anat_dir, f"{sub}_{session}{task}_desc-preproc_T1w_reg2func.nii.gz")
    bold_mean_orig = os.path.join(output_func_dir, f"{sub}_{session}{task}_bold_mean.nii.gz")  # mean of original bold (for registration)

    # 1. Slice-timing correction
    cmd = [
        "slicetimer",
        "-i", bold_raw,
        "-o", bold_st,
        "-r", TR,
        "--down"
    ]
    subprocess.run(cmd, check=True)
    print("Slice-timing correction done.")

    # 2. Motion correction
    cmd = [
        "mcflirt",
        "-in", bold_st,
        "-out", bold_st_mc
    ]
    subprocess.run(cmd, check=True)
    print("Motion correction done.")
    # 3. Band-pass filtering (0.01-0.1 Hz)
    sigma_highpass = 1 / (2 * highpass_cutoff_filtering * tr)  # ≈29.41
    sigma_lowpass = 1 / (2 * lowpass_cutoff_filtering * tr) # ≈2.94
    cmd = [
        "fslmaths",
        bold_st_mc,
        "-bptf", str(sigma_highpass), str(sigma_lowpass),
        bold_st_mc_bp
    ]
    subprocess.run(cmd, check=True)
    print("Band-pass filtering done.")

    # 4. Z-score the BOLD signal
    # Calculate mean
    cmd = [
        "fslmaths",
        bold_st_mc_bp,
        "-Tmean",
        bold_mean
    ]
    subprocess.run(cmd, check=True)

    # Calculate std
    cmd = [
        "fslmaths",
        bold_st_mc_bp,
        "-Tstd",
        bold_std
    ]
    subprocess.run(cmd, check=True)

    # Subtract mean and divide by std
    cmd = [
        "fslmaths",
        bold_st_mc_bp,
        "-sub", bold_mean,
        "-div", bold_std,
        bold_st_mc_bp_z
    ]
    subprocess.run(cmd, check=True)
    print("Z-scoring done.")

    # 5. Register functional to T1 space
    # Step 1: compute mean of raw 4D functional
    cmd = [
        "fslmaths",
        bold_raw,
        "-Tmean",
        bold_mean_orig
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Mean functional image computed.")

    # Step 2: Register mean functional to T1w
    cmd = [
        "flirt",
        "-in", bold_mean_orig,
        "-ref", t1_preproc,
        "-out", bold_mean_regT1,
        "-omat", func_to_T1_mat,
        "-dof", "6",
        "-cost", "mutualinfo"
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Functional to T1 registration done.")

    # 6. Skull stripping using mri_synthstrip
    t1_synthstrip = t1_preproc.replace(".nii.gz", "_synthstrip.nii.gz")
    cmd = [
        "mri_synthstrip",
        "-i", t1_preproc,
        "-o", t1_synthstrip
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Skull stripping done.")

    # 7. Register skull-stripped T1 to MNI 2mm brain image
    cmd = [
        "flirt",
        "-in", t1_synthstrip,
        "-ref", mni_t1_brain,
        "-out", t1_to_MNI_img,
        "-omat", t1_to_MNI_mat,
        "-dof", "12",
        "-cost", "corratio"
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("T1 to MNI registration done.")

    # 7. Invert T1_to_MNI matrix
    cmd = [
        "convert_xfm",
        "-inverse",
        "-omat", MNI_to_T1_mat,
        t1_to_MNI_mat
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("T1 to MNI matrix inverted.")

    # 8. Invert func_to_T1 matrix
    cmd = [
        "convert_xfm",
        "-inverse",
        "-omat", T1_to_func_mat,
        func_to_T1_mat
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Func to T1 matrix inverted.")

    # 9. Concatenate transformations MNI->func
    cmd = [
        "convert_xfm",
        "-omat", MNI_to_func_mat,
        "-concat", T1_to_func_mat,
        MNI_to_T1_mat
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("MNI to func matrix computed.")

    # 10. Apply MNI_to_func to grey matter mask
    cmd = [
        "flirt",
        "-in", mni_gm_mask,
        "-ref", bold_st_mc,
        "-applyxfm",
        "-init", MNI_to_func_mat,
        "-interp", "nearestneighbour",
        "-out", gm_mask_reg2func
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Grey matter mask registered to functional space.")

    # Calculate global BOLD signal as mean within grey matter mask
    cmd = [
        "fslmeants",
        "-i", bold_st_mc,
        "-m", gm_mask_reg2func,
        "-o", gbold_signal_st_mc
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Global BOLD signal (slice timing and motion corrected) calculated.")

    # Calculate global BOLD signal as mean within grey matter mask
    cmd = [
        "fslmeants",
        "-i", bold_st_mc_bp,
        "-m", gm_mask_reg2func,
        "-o", gbold_signal_st_mc_bp
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Global BOLD signal (slice timing and motion corrected and bp filtered) calculated.")

    # 11. Calculate global BOLD signal as mean within grey matter mask
    cmd = [
        "fslmeants",
        "-i", bold_st_mc_bp_z,
        "-m", gm_mask_reg2func,
        "-o", gbold_signal
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("Global BOLD signal calculated.")

    # 12. CSF ROI definition: register T1 to functional space (using previously computed T1_to_func.mat)
    cmd = [
        "flirt",
        "-in", t1_preproc,
        "-ref", bold_mean_orig,
        "-applyxfm",
        "-init", T1_to_func_mat,
        "-interp", "nearestneighbour",
        "-out", t1_reg2func
    ]
    subprocess.run(cmd, check=True)
    print(cmd)
    print("T1 registered to functional space.")

    print(f"Finished processing {sub}")

print("All subjects processed.")



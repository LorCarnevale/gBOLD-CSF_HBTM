import os
import nibabel as nib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from skimage import measure
import pandas as pd

def csf_masks_overlays(subjects, session, task, main_path, z_index=0, output_dir=None):
    """
    Create QC figures comparing the final CSF mask used for analysis with the
    original automatically generated mask.

    If a manually edited mask exists, it is displayed in the left panel.
    Otherwise, the automatic mask is shown in both panels.

    The brainstem mask is displayed as a contour on the left panel to help
    verify the anatomical location of the final ROI.
    """

    for subj in subjects:
        sub_id = f"sub-{subj}"
        func_dir = os.path.join(main_path, sub_id, session, "func")

        # Paths
        fmri_file = os.path.join(func_dir, f"{sub_id}_{session}{task}_bold_st_mc.nii.gz")
        mask_file = os.path.join(func_dir, f"{sub_id}_CSF_mask.nii.gz")
        mask_orig_file = os.path.join(func_dir, f"{sub_id}_CSF_mask_ORIGINAL.nii.gz")
        brainstem_mask_file = os.path.join(func_dir, f"{sub_id}_CSF_mask_brainstem.nii.gz")

        # Check fMRI file
        if not os.path.exists(fmri_file):
            print(f"fMRI file not found for {subj}: {fmri_file}")
            continue

        # Load fMRI and extract slice
        fmri_img = nib.load(fmri_file)
        fmri_data = fmri_img.get_fdata()
        vol = fmri_data[:, :, :, 0] if fmri_data.ndim == 4 else fmri_data

        if z_index < 0 or z_index >= vol.shape[2]:
            print(f"Invalid z-index {z_index} for {subj}, skipping.")
            continue
        bg_slice = vol[:, :, z_index].T

        # Prepare figure with 2 panels (left: ORIGINAL + brainstem, right: standard mask only)
        fig, axes = plt.subplots(1, 2, figsize=(12, 6))

        # --- Left panel: fMRI + CSF ORIGINAL (if exists, else standard) + brainstem mask ---
        ax = axes[0]
        ax.imshow(bg_slice, cmap='gray', origin='lower')
        patches = []

        # CSF mask (filled, ORIGINAL preferred)
        mask_to_show = mask_orig_file if os.path.exists(mask_orig_file) else mask_file
        if os.path.exists(mask_to_show):
            mask_img = nib.load(mask_to_show)
            mask_data = mask_img.get_fdata()
            if mask_data.ndim == 3:
                mask_slice = mask_data[:, :, z_index].T
            else:
                mask_slice = mask_data.T

            ax.imshow(mask_slice, cmap=plt.cm.Reds, alpha=0.5, vmin=0, vmax=1, interpolation='none')
            label = (
                "QC-approved CSF Mask"
                if mask_to_show == mask_orig_file
                else "Automatic CSF Mask"
            )
            patches.append(mpatches.Patch(color=plt.cm.Reds(0.6), label=label))
        else:
            print(f"Warning: No CSF mask found for {subj}")

        # Brainstem mask (outline)
        if os.path.exists(brainstem_mask_file):
            brainstem_img = nib.load(brainstem_mask_file)
            brainstem_data = brainstem_img.get_fdata()
            if brainstem_data.ndim == 3:
                brainstem_slice = brainstem_data[:, :, z_index].T
            else:
                brainstem_slice = brainstem_data.T

            contours = measure.find_contours(brainstem_slice, level=0.5)
            color = plt.cm.Blues(0.8)
            for contour in contours:
                ax.plot(contour[:, 1], contour[:, 0], linewidth=2, color=color)
            patches.append(mpatches.Patch(color=color, label='Brainstem Mask'))
        else:
            print(f"Warning: Brainstem mask file not found: {brainstem_mask_file}")

        ax.axis('off')
        if patches:
            ax.legend(handles=patches, loc='lower right', frameon=False)
        if os.path.exists(mask_orig_file):
            left_title = "QC-approved CSF Mask + Brainstem"
        else:
            left_title = "Automatic CSF Mask + Brainstem\n(No manual QC yet)"

        ax.set_title(left_title)

        # --- Right panel: fMRI + standard CSF mask only ---
        ax2 = axes[1]
        ax2.imshow(bg_slice, cmap='gray', origin='lower')
        if os.path.exists(mask_file):
            mask_img = nib.load(mask_file)
            mask_data = mask_img.get_fdata()
            if mask_data.ndim == 3:
                mask_slice = mask_data[:, :, z_index].T
            else:
                mask_slice = mask_data.T

            ax2.imshow(mask_slice, cmap=plt.cm.Reds, alpha=0.5, vmin=0, vmax=1, interpolation='none')
        else:
            print(f"Warning: Standard CSF mask file not found: {mask_file}")
        ax2.axis('off')
        ax2.set_title("Original Automatic CSF Mask")

        # Save output
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
            out_path = os.path.join(output_dir, f"{sub_id}_{session}_CSF_masks.png")
        else:
            out_path = os.path.join(func_dir, f"{sub_id}_{session}_CSF_masks.png")

        fig.savefig(out_path, bbox_inches='tight', pad_inches=0)
        plt.close(fig)
        print(f"Saved overlay for {subj} to {out_path}")

"""
===========================================================================
CSF mask quality-control (QC) visualization
===========================================================================

Purpose
-------
This script generates quality-control (QC) figures for the automatically
generated CSF masks used in the gBOLD–CSF coupling pipeline.

For each subject, the script loads:
    • the motion-corrected fMRI volume
    • the automatically generated CSF mask (CSF_mask.nii.gz)
    • the manually QC-approved CSF mask (CSF_mask.nii.gz), if it has been
      edited after visual inspection
    • the original automatic mask (CSF_mask_ORIGINAL.nii.gz), if available
    • the brainstem mask used during automatic mask generation

The figures allow visual comparison between the automatic and the final
QC-approved masks.

Recommended workflow
--------------------

1. Run the automatic CSF mask generation pipeline.
   This creates:

       sub-XX_CSF_mask.nii.gz

2. Run this script.

   Since no manual QC has yet been performed,
   both panels will display the same automatic mask.

3. Inspect every subject.

   If a mask requires manual correction:

       • edit CSF_mask.nii.gz in FSLeyes
       • before editing, preserve the automatically generated version by
         renaming it to

             sub-XX_CSF_mask_ORIGINAL.nii.gz

       • save the edited mask again as

             sub-XX_CSF_mask.nii.gz

4. Run this script again.

   The QC figures will then show:

       LEFT:
           Final QC-approved mask
           (edited version if manual correction was performed,
            otherwise the automatic mask)

       RIGHT:
           Original automatically generated mask

This provides a direct visual comparison between the final mask used for
analysis and the original automatic segmentation.

Output
------
One PNG image is produced for each subject.

Left panel:
    Motion-corrected fMRI slice
    + QC-approved CSF mask (filled red)
    + brainstem mask (blue contour)

Right panel:
    Motion-corrected fMRI slice
    + original automatic CSF mask (filled red)

===========================================================================
"""
if __name__ == "__main__":
    # Set the base directory where MRI data in BIDS format is stored
    base_dir = "/home/lorenzocarnevale/data_paper_NatComm/bids_data_input"

    # Set the directory where files for gbold-csf coupling calculation are stored,
    # same as the one used in gBOLD_signal_extraction.py
    gbold_csf_dir = "/home/lorenzocarnevale/data_paper_NatComm/data_output2/gbold_csf_coupling"

    # Set the session
    session = "ses-V0"
    # Set the type of task if needed
    task = "_task-rest"

    # Excel file with list of subjects to process
    list_subjects_path = f"code_pipeline_NatComm/gbold_csf_coupling/list_subjects_{session}.xlsx"

    # Read Excel
    df_subjects = pd.read_excel(list_subjects_path)

    # Extract first column as list
    subjects = df_subjects.iloc[:, 0].dropna().astype(str).tolist()

    print("Subjects to process: ", len(subjects))

    z_index = 0
    csf_masks_overlays_dir = f"{gbold_csf_dir}/mask_overlays/{session}"
    csf_masks_overlays(subjects, session, task, gbold_csf_dir, z_index=z_index, output_dir=csf_masks_overlays_dir)
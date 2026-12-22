import os
import subprocess
import sys
import time
import getopt

"""
DTI-ALPS batch processing script.

This script manages the batch processing of DTI-ALPS analyses.
It searches the derivatives/xtract directory for available subjects
and sessions, checks that the required preprocessed DWI data exist,
and runs dti_alps.sh for each valid subject/session combination.

The Python script is responsible for:
    - identifying subjects and sessions
    - optionally selecting specific subjects or a session
    - checking that the required DWI directory exists
    - calling dti_alps.sh with the appropriate arguments

The actual DTI processing, registration, ROI extraction, and ALPS
index calculation are performed by dti_alps.sh.

Options:
    -d    Input BIDS directory
    -o    Output directory
    -p    Optional comma-separated subject list
    -s    Optional session; sessions are auto-detected if omitted

Example:
    python calculate_DTI_ALPS.py -d <bids_dir> -o <output_dir>
"""

def main(argv):
    start = time.time()
    input_bids_dir = ""
    output_dir = ""
    xtract_dir = 'derivatives/xtract'
    sub_list = ""
    session_arg = ""



    # Parse command line arguments
    try:
        opts, args = getopt.getopt(argv, "d:o:p:s:", ["input_bids_dir=", "output_dir=", "slist=", "session="])
    except getopt.GetoptError:
        print('Usage: calculate_DTI_ALPS.py -d <bidsdirectory> -o <output_dir> [-slist <subjectlist>] [-ses <session>]')
        sys.exit(2)

    for opt, arg in opts:
        if opt == '-h':
            print('Usage: calculate_DTI_ALPS.py -d <bidsdirectory> -o <output_dir> [-slist <subjectlist>] [-ses <session>]')
            sys.exit()
        elif opt in ('-d', '--input_bids_dir'):
            input_bids_dir = arg
        elif opt in ('-o', '--outputdir'):
            output_dir = arg
        elif opt in ('-p', '--slist'):
            sub_list = [x.strip() for x in arg.split(",") if x.strip()]
        elif opt in ('-s', '--session'):
            session_arg = arg  # e.g., "V0" or "V1"

    print('BIDS folder is', input_bids_dir)
    print('Subject list is', sub_list)
    print('Session argument is', session_arg if session_arg else 'None (auto-detect)')


    # Check derivatives folder
    if not os.path.exists(f"{input_bids_dir}/{xtract_dir}"):
        print(f"The folder {input_bids_dir}/{xtract_dir} does not exist.")
        sys.exit(2)
    else:
        data_dir = f"{input_bids_dir}/{xtract_dir}"



    # Get subjects
    subjects = [f for f in os.listdir(data_dir) if f.startswith("sub-")]
    if sub_list:
        subjects[:] = [f for f in subjects if f in sub_list]


    # Determine sessions
    if session_arg:
        unique_sub_sessions = [session_arg]
    else:
        unique_sub_sessions = set()
        for subject_id in subjects:
            subject_path = os.path.join(data_dir, subject_id)
            if os.path.isdir(subject_path):
                sub_sessions = [
                    folder.replace("ses-", "") for folder in os.listdir(subject_path)
                    if os.path.isdir(os.path.join(subject_path, folder)) and folder.startswith("ses-")
                ]
                unique_sub_sessions.update(sub_sessions)
        unique_sub_sessions = sorted(unique_sub_sessions)

    subjects_processed = 0

    # Outer loop: subjects
    for subject_id in subjects:
        subjects_processed += 1
        print(f"\n=== Processing subject {subject_id} ({subjects_processed}/{len(subjects)}) ===")

        # Inner loop: sessions

        for sub_session in unique_sub_sessions:
            subj_data_dir = f"{data_dir}/{subject_id}/ses-{sub_session}/dwi/fsl.dwi"
            if os.path.exists(subj_data_dir):
                print(f"Processing session {sub_session}...")
                subprocess.run([
                    "bash",os.path.join(os.path.dirname(os.path.abspath(__file__)),"dti_alps.sh"),
                    "-i", subject_id,
                    "-s", sub_session,
                    "-d", input_bids_dir,
                    "-o", output_dir
                ], check=True)
            else:
                print(f"Skipping missing data directory: {subj_data_dir}")

    print(f"\nProcessing completed in {time.time() - start:.2f} seconds.")

if __name__ == "__main__":
    main(sys.argv[1:])

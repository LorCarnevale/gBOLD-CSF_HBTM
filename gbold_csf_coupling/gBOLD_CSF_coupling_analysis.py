

import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import zscore

# Set the directory where files for gbold-csf coupling calculation are stored,
# same as the one used in gBOLD_signal_extraction.py, create_CSF_influx_ROI.py and CSF_signal_extraction.py
gbold_csf_dir = "/home/lorenzocarnevale/data_paper_NatComm/data_output2/gbold_csf_coupling"
# Set the session
session = "ses-V0"
# Excel file
list_subjects_path = f"code_pipeline_NatComm/gbold_csf_coupling/list_subjects_{session}.xlsx"
# Set the type of task if needed
task = "_task-rest"
# Set the fMRI repetition time is seconds
TR = 1.7

# Read Excel
df_subjects = pd.read_excel(list_subjects_path)

# Extract first column as list
subjects = df_subjects.iloc[:, 0].dropna().astype(str).tolist()

print("Subjects to process: ", len(subjects))



# Overall results of the whole list of subjects are saved under this folder
global_output_folder = f"{gbold_csf_dir}/results/{session}"

# Ensure output directory exists
os.makedirs(global_output_folder, exist_ok=True)
with open(f"{gbold_csf_dir}/gBOLD_calculation_specs_{session}.txt", "w") as f:
    f.write(f"subjects list file = {list_subjects_path}\n")
    f.write(f"Session = {session}\n")
    f.write(f"TR = {TR}\n")
    f.write(f"output_dir = {gbold_csf_dir}\n")

# Prepare aggregate results list
results = []
all_corrs_gbold_csf = []
all_corrs_der_gbold_csf = []
max_lag_sec = 20 # Lag window goes from -20s to +20s
max_lag = int(max_lag_sec / TR)
lags = np.arange(-max_lag, max_lag + 1)
lag_seconds = lags * TR

for subject in subjects:
    idx = subjects.index(subject)
    print(f"Processing subject {subject}")
    subject = "sub-" + subject



    subj_out = os.path.join(gbold_csf_dir, subject, session, "results")
    os.makedirs(subj_out, exist_ok=True)
    # Load time series
    gbold_file = os.path.join(gbold_csf_dir, f"{subject}/{session}/func/{subject}_{session}{task}_gbold_signal.txt")
    csf_file = os.path.join(gbold_csf_dir, f"{subject}/{session}/func/{subject}_{session}{task}_csf_signal.txt")

    if not (os.path.exists(gbold_file) and os.path.exists(csf_file)):
        print(f"  Missing data for subject {subject}, skipping.")
        print(gbold_file)
        print(csf_file)
        continue

    gbold_signal = np.loadtxt(gbold_file)
    csf_signal = np.loadtxt(csf_file)


    # Find the minimum length
    min_len = min(len(gbold_signal), len(csf_signal))
    # Trim both to the same length
    gbold_signal = gbold_signal[:min_len]
    csf_signal = csf_signal[:min_len]
    # Z-score the negative derivative of bold signal
    gbold_signal_neg_deriv = - zscore(np.diff(gbold_signal))

    # Find the minimum length
    min_len = min(len(gbold_signal_neg_deriv), len(csf_signal))
    # Trim both to the same length
    gbold_signal_neg_deriv = gbold_signal_neg_deriv[:min_len]
    csf_signal = csf_signal[:min_len]
    gbold_signal = gbold_signal[:min_len]


    assert len(gbold_signal) == len(csf_signal), "Time series lengths must be equal"

    # Compute gBOLD vs CSF cross-correlation across lags
    corrs_gbold_csf = np.array([
        np.corrcoef(
            gbold_signal[:lag] if lag < 0 else (gbold_signal[lag:] if lag > 0 else gbold_signal),
            csf_signal[-lag:] if lag < 0 else (csf_signal[:-lag] if lag > 0 else csf_signal)
        )[0,1]
        for lag in lags
    ])

    all_corrs_gbold_csf.append((subject, corrs_gbold_csf))

    # Save gBOLD vs CSF cross-correlation vector
    crosscorr_gbold_csf_file = os.path.join(subj_out, f'{subject}_{session}{task}_gbold_csf_crosscorr.txt')
    np.savetxt(
        crosscorr_gbold_csf_file,
        np.column_stack((lag_seconds, corrs_gbold_csf)),
        fmt='%.5f', header='Lag_seconds Correlation', comments=''
    )

    # Compute -d(gBOLD)/dt vs CSF cross-correlation across lags
    corrs_der_gbold_csf = np.array([
        np.corrcoef(
            gbold_signal_neg_deriv[:lag] if lag < 0 else (gbold_signal_neg_deriv[lag:] if lag > 0 else gbold_signal_neg_deriv),
            csf_signal[-lag:] if lag < 0 else (csf_signal[:-lag] if lag > 0 else csf_signal)
        )[0, 1]
        for lag in lags
    ])

    all_corrs_der_gbold_csf.append((subject, corrs_der_gbold_csf))

    # Save -d(gBOLD)/dt vs CSF cross-correlation vector
    crosscorr_der_gbold_csf_file = os.path.join(subj_out, f'{subject}_{session}{task}_der_gbold_csf_crosscorr.txt')
    np.savetxt(
        crosscorr_der_gbold_csf_file,
        np.column_stack((lag_seconds, corrs_der_gbold_csf)),
        fmt='%.5f', header='Lag_seconds Correlation', comments=''
    )

    # Metrics extraction for gBOLD vs CSF cross-correlation
    # 1. First local minimum for positive lags
    min_val = np.nan
    min_lag = np.nan
    pos_idx = np.where(lag_seconds >= 0)[0]
    for idx in pos_idx[1:-1]:  # avoid boundaries
        if corrs_gbold_csf[idx] < corrs_gbold_csf[idx - 1] and corrs_gbold_csf[idx] < corrs_gbold_csf[idx + 1]:
            min_val = corrs_gbold_csf[idx]
            min_lag = lag_seconds[idx]
            break
    # fallback to global min if no local min found
    if np.isnan(min_val) and pos_idx.size > 0:
        gm_idx = pos_idx[np.argmin(corrs_gbold_csf[pos_idx])]
        min_val = corrs_gbold_csf[gm_idx]
        min_lag = lag_seconds[gm_idx]

    # 2. First local maximum for negative lags (from zero towards negative)
    max_val = np.nan
    max_lag = np.nan
    neg_idx = np.where(lag_seconds < 0)[0]
    zero_index = np.where(lags == 0)[0][0]
    for idx in range(zero_index - 1, neg_idx.min() - 1, -1):
        if corrs_gbold_csf[idx] > corrs_gbold_csf[idx - 1] and corrs_gbold_csf[idx] > corrs_gbold_csf[idx + 1]:
            max_val = corrs_gbold_csf[idx]
            max_lag = lag_seconds[idx]
            break
    # fallback to global max on negative lags
    if np.isnan(max_val) and neg_idx.size > 0:
        gm_idx = neg_idx[np.argmax(corrs_gbold_csf[neg_idx])]
        max_val = corrs_gbold_csf[gm_idx]
        max_lag = lag_seconds[gm_idx]

    # 3. Zero-lag correlation
    zero_idx = np.where(lags == 0)[0][0]
    zero_val = corrs_gbold_csf[zero_idx]

    # 4. Lag of null cross-correlation (first zero crossing)
    null_lag = np.nan
    # Identify indices where correlation changes sign
    signs = np.sign(corrs_gbold_csf)
    zero_crossings = np.where(signs[:-1] * signs[1:] < 0)[0]
    if zero_crossings.size > 0:
        i = zero_crossings[0]
        x0, x1 = lag_seconds[i], lag_seconds[i + 1]
        y0, y1 = corrs_gbold_csf[i], corrs_gbold_csf[i + 1]
        # Linear interpolation to estimate zero-crossing lag
        null_lag = x0 - y0 * (x1 - x0) / (y1 - y0)

    # Metrics extraction for -d(gBOLD)/dt vs CSF cross-correlation
    # 1. First local maximum in the range -20s to +20s, closest to lag = 0
    max_der_gbold_csf_corr_ampl = np.nan
    max_der_gbold_csf_corr_lag = np.nan

    # Define time window around 0
    window_mask = (lag_seconds >= -20) & (lag_seconds <= 20)
    window_indices = np.where(window_mask)[0]

    local_maxima = []

    # Loop through all indices in the window, excluding the edges
    for idx in window_indices:
        if 0 < idx < len(corrs_der_gbold_csf) - 1:
            if corrs_der_gbold_csf[idx] > corrs_der_gbold_csf[idx - 1] and corrs_der_gbold_csf[idx] > \
                    corrs_der_gbold_csf[idx + 1]:
                local_maxima.append((lag_seconds[idx], corrs_der_gbold_csf[idx]))

    # If any local maxima found, choose the one closest to 0 lag
    if local_maxima:
        closest_max = min(local_maxima, key=lambda x: abs(x[0]))
        max_der_gbold_csf_corr_lag = closest_max[0]
        max_der_gbold_csf_corr_ampl = closest_max[1]

    # Optional fallback to global max in the window if no local max found
    elif window_indices.size > 0:
        gm_idx = window_indices[np.argmax(corrs_der_gbold_csf[window_indices])]
        max_der_gbold_csf_corr_ampl = corrs_der_gbold_csf[gm_idx]
        max_der_gbold_csf_corr_lag = lag_seconds[gm_idx]


    # Save plots
    # gBOLD vs CSF Cross-correlation curve
    plt.figure(figsize=(8, 4))
    plt.plot(lag_seconds, corrs_gbold_csf, marker='o')
    plt.axhline(0, color='gray', linestyle='--')
    plt.axvline(0, color='gray', linestyle='--')
    plt.xlabel('Lag (seconds)')
    plt.ylabel('Pearson correlation (r)')
    plt.title(f'{subject} {session}{task}: gBOLD vs CSF cross-correlation')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join(subj_out, f'{subject}_{session}{task}_gbold_csf_crosscorr.png'))
    plt.close()

    # -d(gBOLD)/dt vs CSF Cross-correlation curve
    plt.figure(figsize=(8, 4))
    plt.plot(lag_seconds, corrs_der_gbold_csf, marker='o')
    plt.axhline(0, color='gray', linestyle='--')
    plt.axvline(0, color='gray', linestyle='--')
    plt.xlabel('Lag (seconds)')
    plt.ylabel('Pearson correlation (r)')
    plt.title(f'{subject} {session}{task}: -d(gBOLD)/dt vs CSF cross-correlation')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join(subj_out, f'{subject}_{session}{task}_der_gbold_csf_crosscorr.png'))
    plt.close()

    # gBOLD and CSF Time series plot
    plt.figure(figsize=(10, 4))
    plt.plot(gbold_signal, label='gBOLD (z-score)')
    plt.plot(csf_signal, label='CSF influx (z-score)')
    plt.xlabel('Time points')
    plt.ylabel('Signal (z-score)')
    plt.title(f'{subject} {session}{task}: gBOLD and CSF influx time series')
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join(subj_out, f'{subject}_{session}{task}_gbold_csf_timeseries.png'))
    plt.close()

    # -d(gBOLD)/dt and CSF Time series plot
    plt.figure(figsize=(10, 4))
    plt.plot(gbold_signal_neg_deriv, label='-d(gBOLD)/dt (z-score)')
    plt.plot(csf_signal, label='CSF influx (z-score)')
    plt.xlabel('Time points')
    plt.ylabel('Signal (z-score)')
    plt.title(f'{subject} {session}{task}: -d(gBOLD)/dt and CSF influx time series')
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(os.path.join(subj_out, f'{subject}_{session}{task}_der_gbold_csf_timeseries.png'))
    plt.close()

    # Compile subject results
    subj_results = {
        'subject': subject,
        'gbold_csf_coupling_ampl': -min_val,
        'gbold_csf_coupling_lag': min_lag,
        'gbold_csf_positive_corr_ampl': max_val,
        'gbold_csf_positive_corr_lag': max_lag,
        'gbold_csf_zero_lag_corr_ampl': zero_val,
        'gbold_csf_null_corr_lag': null_lag,
        'der_gbold_csf_coupling_ampl': max_der_gbold_csf_corr_ampl,
        'der_gbold_csf_coupling_lag': -max_der_gbold_csf_corr_lag
    }
    #print(f"  Subject {subject} metrics: {subj_results}")
    results.append(subj_results)

    # Save per-subject CSV
    pd.DataFrame([subj_results]).to_csv(
        os.path.join(subj_out, f'{subject}_{session}{task}_gbold_csf_crosscorr_metrics.csv'), index=False
    )

# Aggregate all subjects
aggregate_file = os.path.join(global_output_folder, f'{session}{task}_all_subjects_gbold_csf_coupling_metrics.csv')
pd.DataFrame(results).to_csv(aggregate_file, index=False)

# Plot all subject gBOLD vs CSF cross-correlation curves together
plt.figure(figsize=(10, 6))
all_gbold_csf_corr_matrix = []
for subject, corrs in all_corrs_gbold_csf:

    # Choose color based on subject prefix
    #if subject.startswith("CASO"):
    #    color = 'red'
    #elif subject.startswith("CONTROLLO"):
    #    color = 'blue'
    plt.plot(lag_seconds, corrs, label=subject, alpha=0.5)
    all_gbold_csf_corr_matrix.append(corrs)
plt.axhline(0, color='gray', linestyle='--')
plt.axvline(0, color='gray', linestyle='--')
all_gbold_csf_corr_matrix = np.array(all_gbold_csf_corr_matrix)
mean_gbold_csf_corrs = np.mean(all_gbold_csf_corr_matrix, axis=0)
plt.plot(lag_seconds, mean_gbold_csf_corrs, color='black', linewidth=2.5, label='Average')
plt.xlabel('Lag (seconds)')
plt.ylabel('Pearson correlation (r)')
plt.title(f'gBOLD vs CSF cross-correlation curves: all subjects {session}{task}')
plt.grid(True)
plt.tight_layout()

plt.savefig(os.path.join(global_output_folder, f'{session}{task}_gBOLD_CSF_crosscorr_plot.png'))
plt.close()


# Plot gBOLD vs CSF cross-correlation mean ± SD
plt.figure(figsize=(10, 6))
gbold_csf_crosscorr_df = pd.DataFrame(all_gbold_csf_corr_matrix, columns=lag_seconds)
gbold_csf_crosscorr_df = gbold_csf_crosscorr_df.melt(var_name='Lag (s)', value_name='Correlation')
sns.lineplot(data=gbold_csf_crosscorr_df, x='Lag (s)', y='Correlation', color='blue', linewidth=3)
plt.axhline(0, color='gray', linestyle='--')
plt.axvline(0, color='gray', linestyle='--')
plt.xlabel('Lag (seconds)')
plt.ylabel('Pearson correlation (r)')
plt.title(f'gBOLD vs CSF cross-correlation (mean ± SD) {session}{task}')
plt.grid(True)
plt.tight_layout()

plt.savefig(os.path.join(global_output_folder, f'{session}{task}_gBOLD_CSF_crosscorr_average_plot.png'))
plt.close()

# Plot all subject -d(gBOLD)/dt vs CSF cross-correlation curves together
plt.figure(figsize=(10, 6))
all_der_gbold_csf_corr_matrix = []
for subject, corrs in all_corrs_der_gbold_csf:

    # Choose color based on subject prefix
    #if subject.startswith("CASO"):
    #    color = 'red'
    #elif subject.startswith("CONTROLLO"):
    #    color = 'blue'
    plt.plot(lag_seconds, corrs, label=subject, alpha=0.5)
    all_der_gbold_csf_corr_matrix.append(corrs)
plt.axhline(0, color='gray', linestyle='--')
plt.axvline(0, color='gray', linestyle='--')
all_der_gbold_csf_corr_matrix = np.array(all_der_gbold_csf_corr_matrix)
mean_der_gbold_csf_corrs = np.mean(all_der_gbold_csf_corr_matrix, axis=0)
plt.plot(lag_seconds, mean_der_gbold_csf_corrs, color='black', linewidth=2.5, label='Average')
plt.xlabel('Lag (seconds)')
plt.ylabel('Pearson correlation (r)')
plt.title(f'-d(gBOLD)/dt vs CSF cross-correlation curves: all subjects {session}{task}')
plt.grid(True)
plt.tight_layout()

plt.savefig(os.path.join(global_output_folder, f'{session}{task}_der_gBOLD_CSF_crosscorr_plot.png'))
plt.close()

# Plot gBOLD vs CSF cross-correlation mean ± SD
plt.figure(figsize=(10, 6))
der_gbold_csf_crosscorr_df = pd.DataFrame(all_der_gbold_csf_corr_matrix, columns=lag_seconds)
der_gbold_csf_crosscorr_df = der_gbold_csf_crosscorr_df.melt(var_name='Lag (s)', value_name='Correlation')
sns.lineplot(data=der_gbold_csf_crosscorr_df, x='Lag (s)', y='Correlation', color='blue', linewidth=3)
plt.axhline(0, color='gray', linestyle='--')
plt.axvline(0, color='gray', linestyle='--')
plt.xlabel('Lag (seconds)')
plt.ylabel('Pearson correlation (r)')
plt.title(f'-d(gBOLD)/dt vs CSF cross-correlation (mean ± SD) {session}{task}')
plt.grid(True)
plt.tight_layout()

plt.savefig(os.path.join(global_output_folder, f'{session}{task}_der_gBOLD_CSF_crosscorr_average_plot.png'))
plt.close()


print(f"Analysis complete. Aggregate results saved to {aggregate_file}")

with open(f"{gbold_csf_dir}/gBOLD-CSF_coupling_calculation_specs_{session}.txt", "w") as f:
    f.write(f"input_dir = {gbold_csf_dir}\n")
    f.write(f"subjects list file = {list_subjects_path}\n")
    f.write(f"Session = {session}\n")
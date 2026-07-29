import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import physics_engine as pe
import os

# 1. Load empirical TCAD extractions from experiment_output.csv
base_dir = "/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon"
csv_path = os.path.join(base_dir, "experiment_output.csv")

df_tcad = pd.read_csv(csv_path, header=2)
cols = ['Mesa_width', 'Trench_depth', 'nEpi_t', 'nEpi_doping', 'pWell_doping', 'ox_time', 'Cgd', 'Vth', 'Ron', 'BV', 'Vf', 'FoM']
df_tcad = df_tcad[cols].copy()
for c in ['Cgd', 'Vth', 'Ron', 'BV', 'Vf', 'FoM']:
    df_tcad[c] = pd.to_numeric(df_tcad[c], errors='coerce')

# 2. Filter out non-converged nodes (missing BV/FoM)
valid_tcad = df_tcad.dropna(subset=['BV', 'FoM']).copy()

# 3. Compute Analytical FOM for each valid split using physics_engine.py
ana_fom_list = []
for idx, row in valid_tcad.iterrows():
    m = pe.calculate_all_metrics(
        Mesa_width=row['Mesa_width'],
        Trench_depth=row['Trench_depth'],
        nEpi_t=row['nEpi_t'],
        nEpi_doping=row['nEpi_doping'],
        tox_nm=65.0
    )
    ana_fom_list.append(m['FOM'])

# Correct conversion to mOhm * pF
valid_tcad['FoM_TCAD_mOhm_pF'] = (valid_tcad['Ron'] * 1000.0) * (valid_tcad['Cgd'] * 1e12)
valid_tcad['FoM_Ana_mOhm_pF'] = ana_fom_list

# 4. SORT strictly by ascending TCAD FOM value (from Min FOM to Max FOM)
sorted_df = valid_tcad.sort_values(by='FoM_TCAD_mOhm_pF').reset_index(drop=True)
sorted_df['Rank'] = np.arange(1, len(sorted_df) + 1)
sorted_df['Percentile'] = (sorted_df['Rank'] - 1) / (len(sorted_df) - 1) * 100.0

percentiles = sorted_df['Percentile'].values
tcad_fom = sorted_df['FoM_TCAD_mOhm_pF'].values
ana_fom = sorted_df['FoM_Ana_mOhm_pF'].values

corr = np.corrcoef(tcad_fom, ana_fom)[0, 1]

# Plot 1: Sorted Percentile Trend Comparison (BOTH LINES FULLY VISIBLE IN mOhm*pF!)
fig, ax = plt.subplots(figsize=(10, 6), dpi=300)

color_ana = '#1f77b4' # Blue
color_tcad = '#d62728' # Red

line1 = ax.plot(percentiles, ana_fom, 'o--', color=color_ana, linewidth=2.5, markersize=7, label=f'Analytical Model Prediction (r = {corr:.3f})')
line2 = ax.plot(percentiles, tcad_fom, 's-', color=color_tcad, linewidth=2.5, markersize=7, label='Actual Sentaurus TCAD Extraction (Sorted)')

ax.set_xlabel('TCAD Experiment Split Rank Sorted by Ascending FOM (Percentile 0% to 100%)', fontsize=11, fontweight='bold')
ax.set_ylabel(r'Active Silicon Figure of Merit FOM ($R_{\mathrm{on}} \times C_{\mathrm{gd}}$) [m$\Omega \cdot$pF]', fontsize=11, fontweight='bold')
ax.set_xlim(-5, 105)
ax.set_ylim(2600, 4400)

# Annotate Min & Max bounds without text overlap
ax.annotate('Rank 1: Min FOM\n(Ana 2952, TCAD 2804 m$\Omega\cdot$pF)', (percentiles[0] + 2, tcad_fom[0] - 120), fontsize=9, fontweight='bold', color=color_tcad)
ax.annotate('Rank 18: Max FOM\n(Ana 3592, TCAD 4128 m$\Omega\cdot$pF)', (percentiles[-1] - 35, tcad_fom[-1] + 40), fontsize=9, fontweight='bold', color=color_tcad)

plt.title(r'Sorted Trend Validation: Analytical Model vs. Sentaurus TCAD Across 18 Valid Splits', fontsize=12, fontweight='bold')
ax.grid(True, linestyle=':', alpha=0.6)
ax.legend(loc='upper left', framealpha=0.9, fontsize=10)

plt.tight_layout()
latex_dir = os.path.join(base_dir, "latex")
plt.savefig(os.path.join(latex_dir, "plot_fom_percentile_trend_comparison.png"))
plt.savefig(os.path.join(latex_dir, "figures", "plot_fom_percentile_trend_comparison.png"))
plt.close()

# Plot 2: Relative Variation Overlay (%) Sorted by Ascending FOM
fig, ax = plt.subplots(figsize=(10, 5), dpi=300)

tcad_rel_pct = ((tcad_fom - np.mean(tcad_fom)) / np.mean(tcad_fom)) * 100.0
ana_rel_pct = ((ana_fom - np.mean(ana_fom)) / np.mean(ana_fom)) * 100.0

plt.plot(percentiles, ana_rel_pct, 'o--', color=color_ana, linewidth=2.5, markersize=7, label='Analytical Model Relative FOM Variation (%)')
plt.plot(percentiles, tcad_rel_pct, 's-', color=color_tcad, linewidth=2.5, markersize=7, label='Actual TCAD Relative FOM Variation (%)')

plt.axhline(0, color='gray', linestyle=':', linewidth=1.5)
plt.xlabel('TCAD Experiment Split Rank Sorted by Ascending FOM (Percentile 0% to 100%)', fontsize=11, fontweight='bold')
plt.ylabel('Relative FOM Variation from Mean (%)', fontsize=11, fontweight='bold')
plt.title('Normalized Relative FOM Trajectory (%): Sorted from Min FOM to Max FOM', fontsize=12, fontweight='bold')
plt.grid(True, linestyle=':', alpha=0.6)
plt.legend(loc='upper left', framealpha=0.9)
plt.tight_layout()
plt.savefig(os.path.join(latex_dir, "plot_fom_relative_trend_error.png"))
plt.savefig(os.path.join(latex_dir, "figures", "plot_fom_relative_trend_error.png"))
plt.close()

print("Generated perfectly scaled FOM percentile trend plots with both blue and red lines clearly visible on matching mOhm*pF scale!")

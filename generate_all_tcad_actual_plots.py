import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os

# Load empirical TCAD extractions from experiment_output.csv
df_tcad = pd.read_csv('/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon/experiment_output.csv', header=2)
cols = ['Mesa_width', 'Trench_depth', 'nEpi_t', 'nEpi_doping', 'pWell_doping', 'ox_time', 'Cgd', 'Vth', 'Ron', 'BV', 'Vf', 'FoM']
df_tcad = df_tcad[cols].copy()
for c in ['Cgd', 'Vth', 'Ron', 'BV', 'Vf', 'FoM']:
    df_tcad[c] = pd.to_numeric(df_tcad[c], errors='coerce')

set_a = df_tcad.iloc[0:10].copy()
set_b = df_tcad.iloc[10:20].copy()

# Filter out missing BV nodes for clean plotting
valid_tcad = df_tcad.dropna(subset=['BV']).copy()

# Ensure destination directory exists
os.makedirs('/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon/latex', exist_ok=True)

# Plot 1: Ron vs Cgd Scatter with Constant FOM Hyperbolas (Actual TCAD Extractions)
plt.figure(figsize=(9, 6), dpi=300)

# Convert Ron to mOhm and Cgd to pF
set_a_ron_mOhm = set_a['Ron'] * 1000.0
set_a_cgd_pF = set_a['Cgd'] * 1e12

set_b_ron_mOhm = set_b['Ron'] * 1000.0
set_b_cgd_pF = set_b['Cgd'] * 1e12

plt.scatter(set_a_ron_mOhm, set_a_cgd_pF, color='#1f77b4', s=140, label='Actual TCAD Set A (Orig Doping)', zorder=5)
plt.scatter(set_b_ron_mOhm, set_b_cgd_pF, color='#ff7f0e', s=140, marker='s', label='Actual TCAD Set B (Upd Doping)', zorder=5)

# Annotate each point with Exp Split ID
for i in range(10):
    plt.annotate(f'Exp {i+1}', (set_a_ron_mOhm.iloc[i]+0.1, set_a_cgd_pF.iloc[i]+1.2), fontsize=8, color='#1f77b4', fontweight='bold')
    if not np.isnan(set_b['BV'].iloc[i]):
        plt.annotate(f'Exp {i+11}', (set_b_ron_mOhm.iloc[i]+0.1, set_b_cgd_pF.iloc[i]+1.2), fontsize=8, color='#ff7f0e', fontweight='bold')

# Draw CORRECT Constant FOM Hyperbolas in mOhm*pF (3000, 3500, 4000)
r_range = np.linspace(23.5, 29.0, 100)
for fom_val in [3000, 3500, 4000]:
    c_fom = fom_val / r_range
    plt.plot(r_range, c_fom, '--', color='gray', alpha=0.7, label=r'FOM = ' + str(fom_val) + r' m$\Omega \cdot$pF')

# Highlight Minimum FOM Split (Exp 1: 2804.33 mOhm*pF)
plt.scatter([28.0], [100.15], color='red', s=220, marker='*', zorder=10, label=r'Min FOM: Exp 1 (2804 m$\Omega \cdot$pF)')

plt.xlabel(r'Extracted On-Resistance $R_{\mathrm{on}}$ (m$\Omega$)', fontsize=11, fontweight='bold')
plt.ylabel(r'Extracted Gate-Drain Capacitance $C_{\mathrm{gd}}$ (pF)', fontsize=11, fontweight='bold')
plt.title(r'Actual Sentaurus TCAD Extraction: $C_{\mathrm{gd}}$ vs. $R_{\mathrm{on}}$ Pareto Scatter Plot', fontsize=12, fontweight='bold')
plt.xlim(23.5, 29.0)
plt.ylim(95, 175)
plt.grid(True, linestyle=':', alpha=0.6)
plt.legend(loc='upper right', framealpha=0.9, fontsize=9)
plt.tight_layout()

plt.savefig('/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon/latex/plot_tcad_ron_vs_cgd_scatter.png')
plt.close()

# Plot 2: BV vs Nepi Doping
plt.figure(figsize=(9, 6), dpi=300)
n_epi_range = np.linspace(1.9e16, 2.7e16, 100)
bv_analytical_curve = 34.70 * (2.12e16 / n_epi_range)**0.75

plt.plot(n_epi_range/1e16, bv_analytical_curve, 'k--', linewidth=2, label=r'Analytical Scaling Law $BV_{2D}$')
plt.scatter(set_a['nEpi_doping']/1e16, set_a['BV'], color='#1f77b4', s=120, label='Actual TCAD Set A Extractions', zorder=4)
plt.scatter(set_b['nEpi_doping']/1e16, set_b['BV'], color='#ff7f0e', s=120, marker='s', label='Actual TCAD Set B Extractions', zorder=4)

plt.axhspan(30.0, 36.0, color='green', alpha=0.15, label='Target BV Window (30V - 36V)')

plt.xlabel(r'Epitaxial Drift Doping $N_{\mathrm{epi}}$ ($10^{16}\text{ cm}^{-3}$)', fontsize=11, fontweight='bold')
plt.ylabel(r'Breakdown Voltage $BV$ (V)', fontsize=11, fontweight='bold')
plt.title(r'Breakdown Voltage $BV$ vs. $N_{\mathrm{epi}}$: Analytical Model vs. Actual TCAD Extractions', fontsize=12, fontweight='bold')
plt.grid(True, linestyle=':', alpha=0.6)
plt.legend(loc='upper right', framealpha=0.9, fontsize=9)
plt.tight_layout()

plt.savefig('/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon/latex/plot_tcad_bv_vs_nepi_scatter.png')
plt.close()

# Plot 3: Vth Error Histogram across 18 valid nodes
plt.figure(figsize=(8, 5), dpi=300)
vth_valid = valid_tcad['Vth'].values
vth_errors_pct = ((vth_valid - 2.015) / 2.015) * 100.0

plt.hist(vth_errors_pct, color='#2ca02c', bins=10, edgecolor='black', alpha=0.7)
plt.axvline(0, color='r', linestyle='--', linewidth=2, label=r'Target $V_{\mathrm{th}} = 2.015$ V')

plt.xlabel(r'Actual TCAD Threshold Voltage Deviation $V_{\mathrm{th}}$ Error (%)', fontsize=11, fontweight='bold')
plt.ylabel('Simulation Node Count', fontsize=11, fontweight='bold')
plt.title(r'Actual TCAD Threshold Voltage Calibration Accuracy ($V_{\mathrm{th}} \approx 2.015$ V)', fontsize=12, fontweight='bold')
plt.grid(True, linestyle=':', alpha=0.6)
plt.legend(loc='upper right', framealpha=0.9)
plt.tight_layout()

plt.savefig('/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon/latex/plot_tcad_vth_error_histogram.png')
plt.close()

# Plot 4: Extracted Figure of Merit (FOM) Bar Chart per SWB Node
plt.figure(figsize=(10, 5), dpi=300)
nodes = np.arange(1, 11)
width = 0.35

fom_a = (set_a['Ron']*1000.0) * (set_a['Cgd']*1e12)
fom_b = (set_b['Ron']*1000.0) * (set_b['Cgd']*1e12)

plt.bar(nodes - width/2, fom_a, width, label='Actual TCAD Set A (Orig Doping)', color='#1f77b4', alpha=0.85)
plt.bar(nodes + width/2, fom_b, width, label='Actual TCAD Set B (Upd Doping)', color='#ff7f0e', alpha=0.85)

plt.xlabel('Experiment Split Pair ID (1 to 10)', fontsize=11, fontweight='bold')
plt.ylabel(r'Extracted FOM = $R_{\mathrm{on}} \times C_{\mathrm{gd}}$ (m$\Omega \cdot$pF)', fontsize=11, fontweight='bold')
plt.title('Actual Sentaurus TCAD Figure of Merit (FOM) across Simulation Splits', fontsize=12, fontweight='bold')
plt.xticks(nodes)
plt.ylim(2500, 4500)
plt.grid(True, linestyle=':', alpha=0.6)
plt.legend(loc='upper left', framealpha=0.9)
plt.tight_layout()

plt.savefig('/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon/latex/plot_tcad_fom_node_breakdown.png')
plt.close()

print("Generated corrected TCAD plots with accurate mOhm*pF scale successfully!")

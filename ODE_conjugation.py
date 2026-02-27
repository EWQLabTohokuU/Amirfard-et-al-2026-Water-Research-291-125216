import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.integrate import solve_ivp

np.random.seed(42)
# === Parameters ===
ZnO_concentrations = [0.0, 0.002, 0.005, 0.01, 0.05, 0.1]

k_assim_lookup = {
  "Control": ,
    "0.002 g/L ZnO":  ,
    "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": ,
    "0.05 g/L ZnO": ,
    "0.1 g/L ZnO": 
}

# Updated Growth Parameters
growth_params = {
    "Control": {"mu_max":, "K_s": , "Y_growth": },
    "0.002 g/L ZnO": {"mu_max":, "K_s": , "Y_growth": },
    "0.005 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.01 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.05 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.1 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },

}

fitted_params = {
"Control": {
            "k_mobil": , "k_decay": , "Y_reserve": 
        },
        "0.002 g/L ZnO": {
            "k_mobil": , "k_decay": , "Y_reserve":
        },
        "0.005 g/L ZnO": {
            "k_mobil": , "k_decay": , "Y_reserve": 
        },
        "0.01 g/L ZnO": {
            "k_mobil": , "k_decay": , "Y_reserve": 
        },
        "0.05 g/L ZnO": {
            "k_mobil": , "k_decay": , "Y_reserve": 
        },
        "0.1 g/L ZnO": {
            "k_mobil": , "k_decay": , "Y_reserve": 
        }

}
alpha_values = {"12h": , "24h": , "36h": , "48h": }
lambda_values = {"12h":, "24h": , "36h": , "48h": }
ATP_data = {
    0.0: [],
    0.002: [],
    0.005: [],
    0.01: [],
    0.05: [],
    0.1: [],
}
conj_eff_data = {
    0.0:   [],   # Control
    0.002: [],   # 0.002 g/L ZnO
    0.005: [],   # 0.005 g/L ZnO
    0.01:  [],   # 0.01 g/L ZnO
    0.05:  [],   # 0.05 g/L ZnO
    0.1:   [],   # 0.1 g/L ZnO

}
# Optimized E_G values per condition
E_G_values = {
   "Control":  ,
   "0.002 g/L ZnO":  ,
   "0.005 g/L ZnO": ,
   "0.01 g/L ZnO":  ,
   "0.05 g/L ZnO":   ,
   "0.1 g/L ZnO": 
}

beta_values = {
"12h": {
        
    },
    "24h": {
        
    },
    "36h": {
        
    },
    "48h": {
      
    }


}

def extrapolate_list_value(t, values, time_points=[24, 36, 48]):
    if t <= 48:
        idx = min(int(t // 12), 3)
        return values[idx]
    else:
        slope = (values[2] - values[1]) / (time_points[2] - time_points[1])
        return values[2] + slope * (t - 48)

def deb_full_system(t, y, p, M_actual, atp_profile, conj_profiles):
    E, V, S = y

    # Determine time label
    E, V, S = y
    if t < 12:
         t_key = "12h"
    elif t < 24:
         t_key = "24h"
    elif t < 36:
         t_key = "36h"
    else:
        t_key = "48h"

    # Control (no metal): β = 1
    if M_actual == 0.0:
        beta = 1.0
    else:
        beta = beta_values[t_key][round(M_actual, 3)]

    M_ref = 1  # g/L (define this outside the function once)
    M_norm = M_actual / M_ref
    lambda_m = lambda_values[t_key]
    alpha = alpha_values[t_key]
    ATP = extrapolate_list_value(t, atp_profile)
    ATP_max = max(atp_profile)
    conj_eff_val = extrapolate_list_value(t, conj_profiles[M_actual])
    max_conj_eff = max([extrapolate_list_value(t, v) for v in conj_profiles.values()])
    conj_eff_norm = conj_eff_val / max_conj_eff

    J_assim = p['k_assim'] * S 
    J_mobil = p['k_mobil'] * E
    J_maintenance = p['k_decay'] * E 
    if J_mobil >= J_maintenance:
        J_mobil_remaining = J_mobil - J_maintenance
    else:
        J_mobil_remaining = 0  # Not enough energy for other functions
    J_growth = p['Y_growth'] * J_mobil_remaining * (S / (p['K_s'] + S))
    J_conjugation = conj_eff_norm * (ATP / ATP_max) * J_mobil_remaining
    J_metal = beta * (1 + alpha * M_norm) * M_norm**0.2 / (1 + lambda_m * M_norm**1.2) * J_mobil_remaining if M_actual > 0 else 0

    dE_dt = J_assim - J_mobil
    dV_dt = max(J_growth - J_conjugation - J_metal / p['E_G'], 0)
    dS_dt = -J_assim / p['Y_reserve']

    return [dE_dt, dV_dt, dS_dt]


# === Simulate with variability ===
n_replicates = 5
t_span = (0, 60)
t_eval = np.linspace(t_span[0], t_span[1], 300)
replicated_results = []

for M in ZnO_concentrations:
    name = "Control" if M == 0.0 else f"{M} g/L ZnO"
    for rep in range(n_replicates):
        sample_params = {
            'k_assim': k_assim_lookup[name] * np.random.normal(1, 0.05),
            'k_mobil': fitted_params[name]['k_mobil'] * np.random.normal(1, 0.05),
            'k_decay': fitted_params[name]['k_decay'] * np.random.normal(1, 0.05),
            'Y_reserve': fitted_params[name]['Y_reserve'] * np.random.normal(1, 0.05),
            'Y_growth': growth_params[name]['Y_growth'] * np.random.normal(1, 0.05),
            'K_s': growth_params[name]['K_s']* np.random.normal(1, 0.05),
            'E_G': E_G_values[name]
        }
        y0 = [50.0, 10.0, 600.0]
        sol = solve_ivp(deb_full_system, t_span, y0, args=(sample_params, M, ATP_data[M], conj_eff_data), t_eval=t_eval)
        for i in range(len(sol.t)):
            replicated_results.append({
                'Time': sol.t[i], 'Reserve': sol.y[0, i], 'Structure': sol.y[1, i], 'Substrate': sol.y[2, i],
                'Condition': name, 'Replicate': rep
            })


# Convert to DataFrame
df_repl = pd.DataFrame(replicated_results)
df_repl["Time_rounded"] = df_repl["Time"].round().astype(int)

# Aggregate by time + condition
df_summary = df_repl[df_repl["Time_rounded"].isin([0, 12, 24, 36, 48, 60])]
df_grouped = df_summary.groupby(["Condition", "Time_rounded"]).agg({
    "Reserve": ["mean", "std"],
    "Structure": ["mean", "std"],
    "Substrate": ["mean", "std"]
}).reset_index()
df_grouped.columns = [
    "Condition", "Time",
    "Reserve_mean", "Reserve_std",
    "Structure_mean", "Structure_std",
    "Substrate_mean", "Substrate_std"
]

# Define output folder
folder = r""

# === Save the summary table with mean ± std ===
summary_filename = ""
summary_path = os.path.join(folder, summary_filename)
df_grouped.to_excel(summary_path, index=False)
print(f"Summary Excel saved:\n- {summary_path}")

# Set Times New Roman globally before creating any plots
plt.rcParams['font.family'] = 'Times New Roman'
# === Plot with error bars ===
components = ['Reserve', 'Structure', 'Substrate']
colors = sns.color_palette("tab10", n_colors=len(df_grouped["Condition"].unique()))
condition_order = ["Control"] + [f"{z} g/L ZnO" for z in ZnO_concentrations if z != 0.0]
df_grouped["Condition"] = pd.Categorical(df_grouped["Condition"], categories=condition_order, ordered=True)
time_points = sorted(df_grouped["Time"].unique())

# Line styles and markers
# Define line styles and markers
line_styles = ['-', '--', '-.', ':', (0, (3, 5, 1, 5)), (0, (5, 10)), (0, (1, 1))]
markers = ['o', 's', '^', 'D', 'X', 'P', '*']
colors = sns.color_palette("colorblind", n_colors=len(condition_order))

# Create combined figure
fig, axs = plt.subplots(nrows=3, ncols=1, figsize=(10, 18), sharex=True)

for idx, component in enumerate(components):
    ax = axs[idx]
    for i, condition in enumerate(condition_order):
        subset = df_grouped[df_grouped["Condition"] == condition]
        if subset.empty or subset[f"{component}_mean"].isnull().all():
            continue

        x = subset["Time"].astype(float)
        y = subset[f"{component}_mean"].astype(float)
        yerr = subset[f"{component}_std"].astype(float)

        ax.plot(x, y,
                label=condition,
                linewidth=2,
                linestyle=line_styles[i % len(line_styles)],
                marker=markers[i % len(markers)])
        ax.fill_between(x, y - yerr, y + yerr, alpha=0.15)

    ax.set_title(f"{component} (mg/L) Over Time", fontsize=20, weight='bold')
    ax.set_ylabel(f"{component} (mg/L)", fontsize=20)
    ax.grid(True, linestyle='--', alpha=0.5)
    ax.tick_params(axis='both', labelsize=19)

axs[-1].set_xlabel("Time (h)", fontsize=19)
axs[-1].set_xticks(time_points)
axs[-1].tick_params(axis='x', labelsize=19)

# Add a single legend
axs[0].legend(title="ZnO Treatment", bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=20, title_fontsize=19)

plt.tight_layout()
plt.subplots_adjust(right=0.8)

# Save PNG
png_path = os.path.join(folder, "")

plt.savefig(png_path, dpi=600, bbox_inches='tight', format='png')

print(f"Saved combined plot: {png_path}")
plt.show()

# === Save full replicate Excel files ===
filename1 = ""
output_path1 = os.path.join(folder, filename1)
df_repl.to_excel(output_path1, index=False)

filename2 = ""
output_path2 = os.path.join(folder, filename2)
df_repl.to_excel(output_path2, index=False)

print(f"Excel files saved:\n- {output_path1}\n- {output_path2}")

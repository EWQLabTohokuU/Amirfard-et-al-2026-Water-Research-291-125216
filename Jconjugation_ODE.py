import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.integrate import solve_ivp

np.random.seed(42)

# === Parameters ===
ZnO_concentrations = [0.0, 0.002, 0.005, 0.01, 0.05, 0.1]
condition_order = ["Control"] + [f"{z} g/L ZnO" for z in ZnO_concentrations if z != 0.0]

k_assim_lookup = {
    "Control": , "0.002 g/L ZnO":, "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": , "0.05 g/L ZnO": , "0.1 g/L ZnO": 
}

growth_params = {cond: {"mu_max": 0.06, "K_s": 150.0, "Y_growth": 0.9} for cond in k_assim_lookup.keys()}

fitted_params = {
    "Control": {"k_mobil": , "k_decay":, "Y_reserve": },
    "0.002 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.005 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.01 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.05 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.1 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": }
}

E_G_values = {
    "Control": , "0.002 g/L ZnO":  , "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": , "0.05 g/L ZnO": , "0.1 g/L ZnO": 
}

alpha_values = {"12h": , "24h": , "36h": , "48h": }
lambda_values = {"12h": , "24h": , "36h": , "48h": }

ATP_data = {
    0.0: [],
    0.002: [],
    0.005: [],
    0.01: [],
    0.05: [],
    0.1: [],
}

conj_eff_data = {
    0.0: [], 0.002: [], 0.005: [],
    0.01: [], 0.05: [], 0.1: []
}

beta_values = {
    "12h": {0.002: , 0.005: , 0.01: , 0.05: , 0.1: },
    "24h": {0.002: , 0.005: , 0.01: , 0.05: , 0.1: },
    "36h": {0.002: , 0.005: , 0.01: , 0.05: , 0.1: },
    "48h": {0.002: , 0.005: , 0.01: , 0.05: , 0.1: },
}

# === Helper ===
def extrapolate_list_value(t, values, time_points=[24, 36, 48]):
    if t <= 48:
        idx = min(int(t // 12), 3)
        return values[idx]
    else:
        slope = (values[2] - values[1]) / (time_points[2] - time_points[1])
        return values[2] + slope * (t - 48)

# === Simulation settings ===
n_replicates = 5
t_span = (0, 60)
t_eval = np.array([0, 12, 24, 36, 48, 60])
t_eval_set = set(np.round(t_eval, 6).tolist())
replicated_results = []
j_conj_tracker = []

# === Simulation loop with conjugation tracking (±5% noise) ===
for M in ZnO_concentrations:
    name = "Control" if M == 0.0 else f"{M} g/L ZnO"
    for rep in range(n_replicates):
        # Apply 5% Gaussian noise to parameters
        noise = lambda val: val * np.random.normal(1, 0.05)

        p = {
            'k_assim': noise(k_assim_lookup[name]),
            'k_mobil': noise(fitted_params[name]['k_mobil']),
            'k_decay': noise(fitted_params[name]['k_decay']),
            'Y_reserve': noise(fitted_params[name]['Y_reserve']),
            'Y_growth': noise(growth_params[name]['Y_growth']),
            'K_s': noise(growth_params[name]['K_s']),
             'E_G': E_G_values[name]  # keep this fixed
}

        y0 = [50.0, 10.0, 600.0]
        

        def deb_model(t, y):
            E, V, S = y
            t_key = "12h" if t < 12 else "24h" if t < 24 else "36h" if t < 36 else "48h"
            beta = 1.0 if M == 0.0 else beta_values[t_key][round(M, 3)]
            alpha = alpha_values[t_key]
            lambda_m = lambda_values[t_key]
            ATP = extrapolate_list_value(t, ATP_data[M])
            ATP_max = max(ATP_data[M])
            conj_eff_val = extrapolate_list_value(t, conj_eff_data[M])
            max_conj_eff = max([extrapolate_list_value(t, v) for v in conj_eff_data.values()])
            conj_eff_norm = conj_eff_val / max_conj_eff

            J_assim = p['k_assim'] * S
            J_mobil = p['k_mobil'] * E
            J_maintenance = p['k_decay'] * E
            J_mobil_remaining = max(J_mobil - J_maintenance, 0)
            J_conjugation = conj_eff_norm * (ATP / ATP_max) * J_mobil_remaining
            J_metal = (beta * (1 + alpha * M) * M**0.2 / (1 + lambda_m * M**1.2)) * J_mobil_remaining if M > 0 else 0
            J_growth = p['Y_growth'] * J_mobil_remaining * (S / (p['K_s'] + S))

            # Track at exact t_eval time points
            if np.isclose(t, t_eval).any():
                j_conj_tracker.append({'Time': t, 'Condition': name, 'Replicate': rep, 'J_conjugation': J_conjugation})

            return [J_assim - J_mobil,
                    max(J_growth - J_conjugation - J_metal / p['E_G'], 0),
                    -J_assim / p['Y_reserve']]

        sol = solve_ivp(deb_model, t_span, y0, t_eval=t_eval)

                 
for i in range(len(sol.t)):
            replicated_results.append({
                'Time': sol.t[i],
                'Reserve': sol.y[0, i],
                'Structure': sol.y[1, i],
                'Substrate': sol.y[2, i],
                'Condition': name,
                'Replicate': rep
            })


# === Convert to DataFrame ===
df_conj = pd.DataFrame(j_conj_tracker)
df_conj["Time"] = pd.to_numeric(df_conj["Time"], errors="coerce")
df_conj["J_conjugation"] = pd.to_numeric(df_conj["J_conjugation"], errors="coerce").clip(lower=0)

# === Plot J_conjugation over time ===
with plt.rc_context({'font.family': 'Times New Roman'}):
 plt.figure(figsize=(12, 6))
 colors = sns.color_palette("tab10", n_colors=len(condition_order))

for i, cond in enumerate(condition_order):
    subset = df_conj[df_conj["Condition"] == cond].dropna()
    if not subset.empty:
        grouped = subset.groupby("Time")["J_conjugation"].agg(["mean", "std"]).reset_index()
        x_vals = grouped["Time"].values
        y_vals = grouped["mean"].values
        y_errs = grouped["std"].values

        plt.plot(x_vals, y_vals, label=cond, color=colors[i])
        plt.fill_between(x_vals, y_vals - y_errs, y_vals + y_errs, color=colors[i], alpha=0.2)

plt.xlabel("Time (h)", fontsize=16)
plt.ylabel("Jconjugation (mg/L·h)", fontsize=16)
plt.title("Conjugation Energy Flux Over Time", fontsize=20, weight='bold')
plt.legend(title="Condition", fontsize=14, title_fontsize=13)
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)
plt.grid(False)
plt.tight_layout()
plt.show()

# === Save mean and standard deviation to Excel ===
conj_stats = (
    df_conj
    .groupby(["Condition", "Time"])["J_conjugation"]
    .agg(["mean", "std"])
    .reset_index()
)

# Save to Excel
output_path = r""
conj_stats.to_excel(output_path, index=False)

print(f"Saved conjugation flux statistics to: {output_path}")

# === Save the figure as TIFF ===
tif_output_path = r""
plt.savefig(tif_output_path, dpi=600, format='tiff')  # High-resolution TIFF

plt.show()

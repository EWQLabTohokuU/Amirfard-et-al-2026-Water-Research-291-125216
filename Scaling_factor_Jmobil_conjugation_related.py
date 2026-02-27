import seaborn as sns
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# === Parameters ===
k_assim_lookup = {
    "Control": ,
    "0.002 g/L ZnO": ,
    "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": ,
    "0.05 g/L ZnO": ,
    "0.1 g/L ZnO": ,
}

fitted_params = {
    "Control": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.002 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.005 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.01 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.05 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
    "0.1 g/L ZnO": {"k_mobil": , "k_decay": , "Y_reserve": },
}

growth_params = {sample: {"mu_max": 0.06, "K_s": 150.0, "Y_growth": 0.9} for sample in k_assim_lookup}

ATP_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": [],
}

conjugation_eff_data = pd.DataFrame({
    "Sample": list(k_assim_lookup.keys()),
    24: [],
    36: [],
    48: [],
    60: [],
})

beta_Values = {
    0.002: [],
    0.005: [],
    0.010: [],
    0.050: [],
    0.100: [],
}

alpha_values = {"12h": , "24h": , "36h": , "48h": }
lambda_values = {"12h": , "24h": , "36h": , "48h": }

initial_TOC = 600
time_points_conjugation = [24, 36, 48, 60]
scaling_factors = np.linspace(0.005, 0.05, 10)
dt = 12

results = []

for sample in fitted_params:
    for scaling_factor in scaling_factors:
        reserve_tracker = 0
        structure_tracker = 0
        for i, time in enumerate(time_points_conjugation):
            TOC = initial_TOC
            k_assim = k_assim_lookup[sample]
            J_assim = k_assim * TOC
            J_mobil = fitted_params[sample]["k_mobil"] * fitted_params[sample]["Y_reserve"] * TOC * scaling_factor
            J_structural = 0.4 * J_mobil
            structure_tracker += J_structural * dt
            E_structure = structure_tracker
            reserve_tracker += (J_assim - J_mobil) * dt
            E_reserve = max(0, reserve_tracker)
            J_maintenance = fitted_params[sample]["k_decay"] * E_reserve

            J_growth = growth_params[sample]["Y_growth"] * J_mobil * (TOC / (growth_params[sample]["K_s"] + TOC))

            if sample != 'Control':
                M_actual = float(sample.split()[0])
                beta_index = i if time != 60 else 2
                beta = beta_Values[M_actual][beta_index]
                alpha = alpha_values.get(f"{time}h", alpha_values["48h"])
                lambda_metal = lambda_values.get(f"{time}h", lambda_values["48h"])
                M = M_actual
                J_metal = beta * (1 + alpha * M) * M**0.2 / (1 + lambda_metal * M**1.2) * J_mobil
            else:
                J_metal = 0

            conjugation_eff = conjugation_eff_data.loc[conjugation_eff_data['Sample'] == sample, time].values[0]
            ATP = ATP_data[sample][i]
            ATP_max = max(ATP_data[sample])
            max_conj_eff = conjugation_eff_data[time].max()
            J_conjugation = (conjugation_eff / max_conj_eff) * (ATP / ATP_max) * J_mobil

            total_energy = J_growth + J_metal + J_maintenance + J_conjugation

            results.append({
                'Sample': sample,
                'Time': time,
                'Scaling Factor': scaling_factor,
                'E_reserve': E_reserve,
                'E_structure': E_structure,
                'J_assim': J_assim,
                'J_growth': J_growth,
                'J_metal': J_metal,
                'J_conjugation': J_conjugation,
                'J_maintenance': J_maintenance,
                'J_structural': J_structural,
                'J_mobil': J_mobil,
                'growth_pct': (J_growth / total_energy) * 100 if total_energy > 0 else 0,
                'metal_resistance_pct': (J_metal / total_energy) * 100 if total_energy > 0 else 0,
                'conjugation_pct': (J_conjugation / total_energy) * 100 if total_energy > 0 else 0,
                'maintenance_pct': (J_maintenance / total_energy) * 100 if total_energy > 0 else 0
            })

# Create DataFrame
df = pd.DataFrame(results)
df.to_excel("conjugation_flux_scaling_sensitivity.xlsx", index=False)
print("Sensitivity analysis with mobilization scaling factor saved.")

# Melt flux columns for grouped plotting
flux_columns = ["J_assim", "J_mobil", "J_growth", "J_conjugation", "J_metal", "J_maintenance", "J_structural"]
melted = df.melt(
    id_vars=["Sample", "Time", "Scaling Factor"],
    value_vars=flux_columns,
    var_name="Flux Type",
    value_name="Flux Value"
)

# Set larger context
sns.set_context("notebook", font_scale=1)  # Increase font_scale as needed
# Plot each flux type as a separate facet
g = sns.relplot(
    data=melted,
    x="Scaling Factor",
    y="Flux Value",
    hue="Sample",
    col="Flux Type",
    row="Time",
    kind="line",
    facet_kws={'sharey': False},
    height=3.5,
    aspect=1.3,
    marker="o"
)

g.set_axis_labels("Scaling Factor", "Flux (mg/L·h)")
g.set_titles("{col_name} - {row_name}h")
g.fig.subplots_adjust(top=0.9)
g.fig.suptitle("Energy Fluxes vs. Scaling Factor by Time and Sample", fontsize=14, weight='bold')

# Save plot
plt.savefig("All_J_fluxes_vs_scaling_by_time.tif", dpi=600, bbox_inches="tight", format='tiff', pil_kwargs={"compression": "tiff_lzw"})
plt.show()
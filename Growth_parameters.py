import datetime
import os
import numpy as np
import pandas as pd
from scipy.integrate import odeint

# Time points
time_points = np.array([12, 24, 36, 48])

# Initial TOC (mg/L)
initial_TOC = {
    "Control": 600, "0.002 g/L ZnO": 600, "0.005 g/L ZnO": 600,
    "0.01 g/L ZnO": 600, "0.05 g/L ZnO": 600, "0.1 g/L ZnO": 600,

}

# TOC data after biofilm (mg/L)
TOC_after_biofilm = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": [],

}

# CFU/mL data
cfu_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": [],

}

# Biomass conversion factor
dry_weight_per_cell = 3.86e-13 * 1e3  # → mg/cell

# Monod ODE system
def monod_growth(y, t, mu_max, Ks, Y):
    X, S = y
    mu = mu_max * S / (Ks + S)
    dXdt = mu * X
    dSdt = -1 / Y * dXdt
    return [dXdt, dSdt]

# Parameter ranges
mu_values = np.linspace(0.05, 0.08, 4)    
Ks_values = np.linspace(80, 150, 4)       
Y_values = np.linspace(0.5, 0.9, 5)       


# Perform sensitivity analysis
results = []
for condition in cfu_data.keys():
    cfu_array = np.array(cfu_data[condition])
    biomass_obs = cfu_array * dry_weight_per_cell * 1e3
    TOC_obs = np.array(TOC_after_biofilm[condition])
    y0 = [biomass_obs[0], initial_TOC[condition]]

    for mu in mu_values:
        for Ks in Ks_values:
            for Y in Y_values:
                sol = odeint(monod_growth, y0, time_points, args=(mu, Ks, Y))
                X_model, S_model = sol[:, 0], sol[:, 1]
                
                # Compute errors
                sse_X = np.sum((np.log10(X_model + 1e-8) - np.log10(biomass_obs + 1e-8)) ** 2)
                sse_S = np.sum((S_model - TOC_obs) ** 2)
                mse_X = sse_X / len(time_points)
                mse_S = sse_S / len(time_points)
                total_sse = sse_X + sse_S
                total_mse = total_sse / (2 * len(time_points))

                results.append({
                    "Condition": condition,
                    "mu_max": mu,
                    "Ks": Ks,
                    "Y_growth": Y,
                    "SSE_X": sse_X,
                    "SSE_S": sse_S,
                    "Total_SSE": total_sse,
                    "MSE_X": mse_X,
                    "MSE_S": mse_S,
                    "Total_MSE": total_mse
                })

# Create DataFrame
sensitivity_3d_df = pd.DataFrame(results)

mu_fix = 0.06
Ks_fix = 150.0

# Safety: match floating values with isclose (in case of tiny rounding differences)
mask_fix = (
    np.isclose(sensitivity_3d_df["mu_max"].values, mu_fix, rtol=1e-12, atol=1e-12) &
    np.isclose(sensitivity_3d_df["Ks"].values, Ks_fix, rtol=1e-12, atol=1e-12)
)
at_fix = sensitivity_3d_df.loc[mask_fix].copy()

if at_fix.empty:
    raise ValueError(
        f"No rows match mu_max={mu_fix} and Ks={Ks_fix}. "
        "Make sure these exact values exist in mu_values and Ks_values."
    )

# Best Y per condition using Total_MSE
best_Y_each_cond = (
    at_fix.loc[
        at_fix.groupby("Condition")["Total_MSE"].idxmin(),
        ["Condition", "Y_growth", "SSE_X", "SSE_S", "MSE_X", "MSE_S", "Total_MSE"]
    ]
    .rename(columns={"Y_growth": "Y_star"})
    .sort_values("Condition")
    .reset_index(drop=True)
)

print("\nBest Y per condition at fixed mu_max and Ks:")
print(best_Y_each_cond)

folder = r""
os.makedirs(folder, exist_ok=True)

# Y profile = min Total_MSE over (mu, Ks) for each Y & condition
mse_vs_y = (
    sensitivity_3d_df
    .groupby(["Condition","Y_growth"], as_index=False)["Total_MSE"]
    .min()
    .sort_values(["Condition","Y_growth"])
)

# Keep the full table at the fixed (mu,Ks) 
at_fix_for_save = at_fix.sort_values(["Condition","Y_growth"])

# Build an output path; if locked, write a timestamped copy
def ts():
    return datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

base_name = "Growth_Sensitivity_3D_AllConditions_bestY.xlsx"
output_path = os.path.join(folder, base_name)

def write_all(path):
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        # full grid used by your plotting script
        sensitivity_3d_df.to_excel(xw, sheet_name="All_Grid", index=False)
        # best Y per condition at fixed mu,Ks
        best_Y_each_cond.to_excel(xw, sheet_name="BestY_at_muKs", index=False)
        # all rows at fixed mu,Ks (to draw Total_MSE vs Y curves)
        at_fix_for_save.to_excel(xw, sheet_name="AllY_at_muKs", index=False)
        # min Total_MSE over (mu,Ks) for each Y (per condition)
        mse_vs_y.to_excel(xw, sheet_name="MSE_vs_Y_min_over_muKs", index=False)

try:
    write_all(output_path)
    print(f"Saved to: {output_path}")
except PermissionError:
    alt = os.path.join(folder, f"Growth_Sensitivity_{ts()}.xlsx")
    write_all(alt)
    print(f"Main file locked; saved to: {alt}")




import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# CFU/mL dataset for biofilm at different time points
cfu_biofilm_data = {}

# Metal concentration mapping
metal_conc_map = {}

M_ref = 1
time_points = [12, 24, 36, 48]

# Biphasic model with log output
def biphasic_model_log(M_norm, alpha, lambda_metal, log_cfu_control):
    return np.log10(10**log_cfu_control * (1 + alpha * M_norm) / (1 + lambda_metal * M_norm))

# For final parameters
lambda_fits = {}
alpha_fits = {}

for i, time in enumerate(time_points):
    print(f"\nFitting for time = {time}h")

    cfu_values = np.array([
        cfu_biofilm_data[sample][i] for sample in cfu_biofilm_data if sample != "LB"
    ])
    metal_concs = np.array([
        metal_conc_map[sample.replace(" ZnO", "")] for sample in cfu_biofilm_data if sample != "LB"
    ])
    metal_conc_norm = metal_concs / M_ref

    log_cfu_control = np.log10(cfu_biofilm_data["LB"][i])
    log_cfu_values = np.log10(cfu_values)

    FIX_ALPHA = 40.0 if time == 24 else None

    try:
        if FIX_ALPHA is not None:
            popt, _ = curve_fit(
                lambda M_norm, lambda_metal: biphasic_model_log(M_norm, FIX_ALPHA, lambda_metal, log_cfu_control),
                metal_conc_norm,
                log_cfu_values,
                p0=[5],
                bounds=([0], [150])
            )
            alpha_est = FIX_ALPHA
            lambda_est = popt[0]
        else:
            popt, _ = curve_fit(
                lambda M_norm, alpha, lambda_metal: biphasic_model_log(M_norm, alpha, lambda_metal, log_cfu_control),
                metal_conc_norm,
                log_cfu_values,
                p0=[10, 5],  # Better guess for alpha and lambda
                bounds=([1e-3, 0], [100, 150])  # α must be ≥ 0.001)
            )
            alpha_est, lambda_est = popt

        alpha_fits[time] = alpha_est
        lambda_fits[time] = lambda_est

        log_predicted = biphasic_model_log(metal_conc_norm, alpha_est, lambda_est, log_cfu_control)
        residuals = log_predicted - log_cfu_values
        sse = np.sum(residuals**2)
        mse = sse / len(log_cfu_values)

        print(f"Estimated α at {time}h = {alpha_est:.4f}, λ_metal = {lambda_est:.4f}")
        print(f"SSE at {time}h = {sse:.4e}")
        print(f"MSE at {time}h = {mse:.4e}")

        # Plot (non-log CFU)
        M_plot = np.linspace(0, max(metal_conc_norm), 100)
        log_predicted_plot = biphasic_model_log(M_plot, alpha_est, lambda_est, log_cfu_control)
        predicted_plot = 10**log_predicted_plot

        plt.figure(figsize=(8, 5))
        plt.scatter(metal_conc_norm, cfu_values, color='red', label="Experimental Data")
        plt.plot(M_plot, predicted_plot, '--', color='blue',
                 label=f"α = {alpha_est:.2f}, λ_metal = {lambda_est:.2f}")
        plt.xlabel("Normalized Metal Concentration (M/M₀)")
        plt.ylabel("CFU/mL in Biofilm")
        plt.yscale("log")
        plt.title(f"Log-Transformed Biphasic Fit at {time}h")
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        plt.show()

    except RuntimeError as e:
        print(f" Fit failed at {time}h: {e}")
# === Bar chart of Observed vs. Estimated CFU for each time point ===
conditions = [k for k in cfu_biofilm_data.keys() if k != "LB"]
M_values = np.array([metal_conc_map[c.replace(" ZnO", "")] for c in conditions])
M_norm = M_values / M_ref
time_labels = [f"{t}h" for t in time_points]

# Prepare figure
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(14, 10))
axes = axes.flatten()

for idx, time in enumerate(time_points):
    log_cfu_control = np.log10(cfu_biofilm_data["LB"][idx])
    observed = np.array([cfu_biofilm_data[c][idx] for c in conditions])
    
    α = alpha_fits[time]
    λ = lambda_fits[time]
    predicted_log = biphasic_model_log(M_norm, α, λ, log_cfu_control)
    predicted = 10**predicted_log

    ax = axes[idx]
    bar_width = 0.35
    pos = np.arange(len(conditions))

    ax.bar(pos, observed, width=bar_width, label="Observed", color='gray')
    ax.bar(pos + bar_width, predicted, width=bar_width, label="Predicted", color='cornflowerblue')
    ax.set_title(f"Biofilm CFU at {time}h")
    ax.set_xticks(pos + bar_width / 2)
    ax.set_xticklabels(conditions, rotation=45, ha='right')
    ax.set_ylabel("CFU/mL")
    ax.set_yscale("log")
    ax.grid(True, linestyle='--', alpha=0.4)
    if idx == 0:
        ax.legend()

# Remove unused axes if any
for j in range(idx + 1, len(axes)):
    fig.delaxes(axes[j])

plt.tight_layout()
plt.suptitle("Observed vs. Predicted Biofilm CFU/mL - Bar Chart", fontsize=16, y=1.02)
plt.show()
# Set font and figure settings
plt.rcParams.update({
    'axes.titlesize': 16,
    'axes.labelsize': 15,
    'xtick.labelsize': 13,
    'ytick.labelsize': 13,
    'legend.fontsize': 13,
    'font.family': 'sans-serif'
})

# Output directory for saving TIFF
output_dir = "figures"
os.makedirs(output_dir, exist_ok=True)

# Create subplot
fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(18, 12))
axes = axes.flatten()
bar_width = 0.4

for idx, time in enumerate(time_points):
    log_cfu_control = np.log10(cfu_biofilm_data["LB"][idx])
    observed = np.array([cfu_biofilm_data[c][idx] for c in conditions])
    
    α = alpha_fits[time]
    λ = lambda_fits[time]
    predicted_log = biphasic_model_log(M_norm, α, λ, log_cfu_control)
    predicted = 10**predicted_log

    ax = axes[idx]
    pos = np.arange(len(conditions))

    ax.bar(pos, observed, width=bar_width, label="Observed", color='gray')
    ax.bar(pos + bar_width, predicted, width=bar_width, label="Predicted", color='cornflowerblue')
    ax.set_title(f"Biofilm CFU at {time}h")
    ax.set_xticks(pos + bar_width / 2)
    ax.set_xticklabels(conditions, rotation=45, ha='right')
    ax.set_ylabel("CFU/mL")
    ax.set_yscale("log")
    ax.grid(True, linestyle='--', alpha=0.4)
    if idx == 0:
        ax.legend()

# Remove unused axes if any
for j in range(idx + 1, len(axes)):
    fig.delaxes(axes[j])

# Adjust layout and save as TIFF
plt.tight_layout(rect=[0, 0, 1, 0.96])
plt.suptitle("Observed vs. Predicted Biofilm CFU/mL - Bar Chart", fontsize=20)

# Save as TIFF
tiff_path = os.path.join(output_dir, "Observed_vs_Predicted_Biofilm_CFU.tiff")
plt.savefig(tiff_path, format='tiff', dpi=300)
plt.show()

print(f"Figure saved as: {tiff_path}")

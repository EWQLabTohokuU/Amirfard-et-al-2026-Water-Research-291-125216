import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# Estimated lambda_metal values (dimensionless)
lambda_metal_estimated = {}

# Reference concentration for normalization (explicitly added)
M_ref = 1  # g/L

# Define the beta_metal function using normalized concentration (M_norm)
def beta_metal(M_norm, lambda_metal, theta=1.2):
    """Calculate dimensionless metal inhibition factor based on normalized metal concentration."""
    return 1 / (1 + lambda_metal * M_norm**theta)

# Original metal concentrations from experiments (g/L)
metal_concentrations = np.array([0.002, 0.005, 0.01, 0.05, 0.1])

# Explicitly normalize metal concentrations (dimensionless)
metal_conc_norm = metal_concentrations / M_ref

# Store results in DataFrame
results = []
for time, lambda_metal in lambda_metal_estimated.items():
    beta_values = [beta_metal(M, lambda_metal) for M in metal_conc_norm]
    for M_orig, beta in zip(metal_concentrations, beta_values):
        results.append([time, M_orig, beta])

# Create DataFrame
beta_metal_df = pd.DataFrame(results, columns=["Time", "Metal Concentration (g/L)", "β_metal"])

# Plot beta_metal vs. Normalized Metal Concentration for each time point
plt.figure(figsize=(10, 6))

for time, lambda_metal in lambda_metal_estimated.items():
    M_vals = np.linspace(0, max(metal_conc_norm), 100)
    beta_predicted = beta_metal(M_vals, lambda_metal)
    plt.plot(M_vals, beta_predicted, linestyle='--', label=f"{time} (λ_metal = {lambda_metal:.4f})")

# Plot original data points separately for each time point
for time in lambda_metal_estimated.keys():
    subset = beta_metal_df[beta_metal_df["Time"] == time]
    plt.scatter(
        subset["Metal Concentration (g/L)"] / M_ref,  # normalized explicitly
        subset["β_metal"],
        label=f"{time} (Data Points)"
    )

plt.xlabel("Metal Concentration (g/L)",fontsize=14)
plt.ylabel("βmetal (Dimensionless)", fontsize=14)
plt.title(" βmetal at Different Time Points", fontsize=14)
plt.legend()
plt.grid()
plt.show()

# Display computed beta_metal values
print(beta_metal_df)

# Save results to CSV
beta_metal_df.to_csv("beta_metal_values_normalized.csv", index=False)
# === Bar chart of β_metal vs. Metal Concentration for each time point ===



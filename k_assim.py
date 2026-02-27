import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import pandas as pd

# Define the TOC decay model with fixed TOC_0
def toc_decay(t, k_assim):
    TOC_0 = 600  # Fixed TOC_0 for all treatments
    return TOC_0 * np.exp(-k_assim * t)

# Updated TOC data from the table (in mg/L)
data = {    'Condition': ['Control', '0.002 g/L ZnO', '0.005 g/L ZnO', '0.01 g/L ZnO', '0.05 g/L ZnO', '0.1 g/L ZnO'],
    '12h': [],
    '24h': [],
    '36h': [],
    '48h': []
}

# Convert to DataFrame
df = pd.DataFrame(data)

# Time points (in hours)
time_points = np.array([12, 24, 36, 48])

# Initialize list to store results
results = []

# Loop over each condition and fit the model
for index, row in df.iterrows():
    toc_values = np.array([row['12h'], row['24h'], row['36h'], row['48h']])
    
    # Handle increasing TOC or invalid initial guess cases
    if toc_values[0] <= toc_values[-1]:
        initial_guess = [0.01]
    else:
        initial_guess = [max(0.01, np.log(toc_values[0] / toc_values[-1]) / (time_points[-1] - time_points[0]))]
    
    try:
        # Keep positive constraint for k_assim only (since TOC_0 is fixed)
        popt, _ = curve_fit(
            toc_decay, 
            time_points, 
            toc_values, 
            p0=initial_guess, 
            bounds=([1e-5], [np.inf])  # Only k_assim is free
        )
        k_assim_estimated = popt[0]
        k_assim_estimated = round(k_assim_estimated, 4)

        # Calculate SSE and MSE
        toc_predicted = toc_decay(time_points, k_assim_estimated)
        residuals = toc_predicted - toc_values
        sse = np.sum(residuals ** 2)
        mse = sse / len(toc_values)

        # Store the results
        results.append({
            'Condition': row['Condition'],
            'k_assim (1/h)': k_assim_estimated,
            'Fixed TOC_0 (mg/L)': 600,
            'SSE': round(sse, 2),
            'MSE': round(mse, 2)
        })
        
        # Generate model predictions for plotting
        time_fit = np.linspace(0, max(time_points), 100)
        toc_fit = toc_decay(time_fit, k_assim_estimated)
        
        # Plot actual data vs fitted model
        plt.figure(figsize=(6, 4))
        plt.scatter(time_points, toc_values, color='red', label='Observed TOC')
        plt.plot(time_fit, toc_fit, linestyle='--', color='blue', linewidth=2, 
                 label=f'Fitted Model (k_assim = {k_assim_estimated:.4f} h$^{{-1}}$)')
        plt.title(f"TOC Decay for {row['Condition']}")
        plt.xlabel('Time (h)')
        plt.ylabel('TOC (mg/L)')
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        plt.show()
    
    except RuntimeError:
        print(f"Fit failed for {row['Condition']}")
        results.append({
            'Condition': row['Condition'],
            'k_assim (1/h)': 'Fit Failed',
            'Fixed TOC_0 (mg/L)': 600,
            'SSE': 'NA',
            'MSE': 'NA'
        })

# Convert results to DataFrame
results_df = pd.DataFrame(results)

# Display the table at the end for review
print("\n=== Estimated k_assim Values with SSE and MSE ===")
print(results_df)

# Save results to CSV
results_df.to_csv("TOC_decay_results_with_SSE_MSE.csv", index=False)
# === Bar chart: Observed vs. Estimated TOC values ===
bar_width = 0.35
index = np.arange(len(time_points))
fig, axes = plt.subplots(nrows=3, ncols=3, figsize=(15, 10))
axes = axes.flatten()

for i, row in df.iterrows():
    condition = row["Condition"]
    toc_obs = np.array([row['12h'], row['24h'], row['36h'], row['48h']])
    
    # Skip if the fit failed
    if results_df.loc[i, 'k_assim (1/h)'] == 'Fit Failed':
        continue

    k_assim = results_df.loc[i, 'k_assim (1/h)']
    toc_pred = toc_decay(time_points, k_assim)

    ax = axes[i]
    ax.bar(index, toc_obs, bar_width, label='Observed', color='gray')
    ax.bar(index + bar_width, toc_pred, bar_width, label='Estimated', color='cornflowerblue')
    ax.set_title(condition, fontsize=14)
    ax.set_xticks(index + bar_width / 2)
    ax.set_xticklabels([f"{t}h" for t in time_points], fontsize=14)
    ax.set_ylabel("TOC (mg/L)", fontsize=14)
    ax.set_ylim(0, max(np.max(toc_obs), np.max(toc_pred)) * 1.2)
    ax.grid(True, linestyle='--', alpha=0.4)
    if i == 0:
        ax.legend(fontsize=8)

# Remove unused axes if fewer than 9 conditions
for j in range(i + 1, len(axes)):
    fig.delaxes(axes[j])

plt.tight_layout()
plt.suptitle("Observed vs. Estimated TOC (mg/L)", fontsize=16, y=1.03)
plt.show()
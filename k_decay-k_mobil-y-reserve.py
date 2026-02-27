import numpy as np
from scipy.optimize import minimize
import matplotlib.pyplot as plt
import pandas as pd

# === Constants and Initial Conditions ===
initial_TOC = 600  # mg/L
time_points = np.array([12, 24, 36, 48])

k_assim_lookup = {}

alpha_values = {}

beta_metal_df = pd.DataFrame({
    'Time': ['12h']*5 + ['24h']*5 + ['36h']*5 + ['48h']*5,
    'Metal Concentration (g/L)': [0.002, 0.005, 0.010, 0.050, 0.100]*4,
    'β_metal': []
})

TOC_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": [],
}

k_direct_uptake = 0.01

# === Model Function ===
def fit_reserve_model(params, TOC_obs, k_assim, alpha_values, beta_values):
    k_mobil, k_decay, Y_reserve = params
    E_reserve = initial_TOC * Y_reserve
    error = 0

    for i, t in enumerate(time_points):
        alpha = alpha_values[t]
        beta = beta_values[i]

        J_assim = alpha * beta * k_assim * TOC_obs[i]
        J_mobil = beta * k_mobil * E_reserve
        J_decay = beta * k_decay * E_reserve
        direct_uptake = beta * k_direct_uptake * TOC_obs[i]

        E_reserve += J_assim - J_mobil - J_decay - direct_uptake
        TOC_pred = E_reserve / Y_reserve
        error += (TOC_pred - TOC_obs[i]) ** 2

    return error

# === Optimization Settings ===
initial_guess = [0.1, 0.05, 0.6]
bounds = [(0.001, 2), (0.001, 0.5), (0.3, 0.7)]

# === Fitting and Simulation ===
fitted_params = {}
simulated_data = {}
error_metrics = {}

for sample in TOC_data.keys():
    beta_values = [1]*4 if sample == 'Control' else [
    beta_metal_df.loc[
        (beta_metal_df['Time'] == f"{t}h") &
        (beta_metal_df['Metal Concentration (g/L)'] == float(sample.split()[0])), 'β_metal'
    ].values[0] for t in time_points
]


    result = minimize(
        fit_reserve_model, initial_guess,
        args=(TOC_data[sample], k_assim_lookup[sample], alpha_values, beta_values),
        bounds=bounds, method="L-BFGS-B"
    )

    k_mobil, k_decay, Y_reserve = result.x
    fitted_params[sample] = {'k_mobil': k_mobil, 'k_decay': k_decay, 'Y_reserve': Y_reserve}

    E_reserve = initial_TOC * Y_reserve
    sim_reserve = []

    for i, t in enumerate(time_points):
        alpha = alpha_values[t]
        beta = beta_values[i]

        J_assim = alpha * beta * k_assim_lookup[sample] * TOC_data[sample][i]
        J_mobil = beta * k_mobil * E_reserve
        J_decay = beta * k_decay * E_reserve
        direct_uptake = beta * k_direct_uptake * TOC_data[sample][i]

        E_reserve += J_assim - J_mobil - J_decay - direct_uptake
        TOC_pred = E_reserve / Y_reserve
        sim_reserve.append(TOC_pred)

    simulated_data[sample] = sim_reserve

    squared_errors = [(sim_reserve[i] - TOC_data[sample][i]) ** 2 for i in range(len(time_points))]
    sse = sum(squared_errors)
    mse = sse / len(time_points)
    error_metrics[sample] = {'SSE': sse, 'MSE': mse}

# === Visualization ===
conditions = list(TOC_data.keys())
n_conditions = len(conditions)
n_timepoints = len(time_points)
bar_width = 0.35
x = np.arange(n_timepoints)

fig, axs = plt.subplots(nrows=(n_conditions + 1) // 2, ncols=2, figsize=(14, 10))
axs = axs.flatten()

for idx, cond in enumerate(conditions):
    obs = TOC_data[cond]
    pred = simulated_data[cond]

    ax = axs[idx]
    ax.bar(x - bar_width/2, obs, bar_width, label='Observed')
    ax.bar(x + bar_width/2, pred, bar_width, label='Simulated')
    ax.set_title(cond)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{int(tp)}h' for tp in time_points])
    ax.set_ylabel('TOC (mg/L)')
    ax.legend()
    ax.grid(True)

# Hide unused subplots
for j in range(idx + 1, len(axs)):
    fig.delaxes(axs[j])

fig.suptitle('Observed vs Simulated TOC (Bar Chart)', fontsize=16)
plt.tight_layout(rect=[0, 0, 1, 0.96])
plt.show()

# === Summary Table ===
print("\n=== Summary Table ===")
print(f"{'Condition':<18} {'k_mobil':>10} {'k_decay':>10} {'Y_reserve':>12} {'SSE':>10} {'MSE':>10}")
for cond in fitted_params:
    p = fitted_params[cond]
    e = error_metrics[cond]
    print(f"{cond:<18} {p['k_mobil']:10.6f} {p['k_decay']:10.6f} {p['Y_reserve']:12.6f} {e['SSE']:10.6f} {e['MSE']:10.6f}")
# Results and Plot
conditions = list(TOC_data.keys())
n_conditions = len(conditions)
n_timepoints = len(time_points)

bar_width = 0.35
x = np.arange(n_timepoints)  # Time point positions

fig, axs = plt.subplots(nrows=(n_conditions + 1) // 2, ncols=2, figsize=(14, 10))
axs = axs.flatten()

for idx, cond in enumerate(conditions):
    obs = TOC_data[cond]
    pred = simulated_data[cond]

    ax = axs[idx]
    ax.bar(x - bar_width/2, obs, bar_width, label='Observed')
    ax.bar(x + bar_width/2, pred, bar_width, label='Simulated')
    ax.set_title(cond)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{int(tp)}h' for tp in time_points])
    ax.set_ylabel('TOC (mg/L)')
    ax.legend()
    ax.grid(True)
    # Print fitted parameters
for cond, params in fitted_params.items():
    print(f"{cond}:\nk_mobil = {params['k_mobil']:.6f}, "
          f"k_decay = {params['k_decay']:.6f}, "
          f"Y_reserve = {params['Y_reserve']:.6f}\n")


# Hide any unused subplots
for j in range(idx + 1, len(axs)):
    fig.delaxes(axs[j])

fig.suptitle('Observed vs Simulated TOC (Bar Chart)', fontsize=16)
plt.tight_layout(rect=[0, 0, 1, 0.96])
plt.show()
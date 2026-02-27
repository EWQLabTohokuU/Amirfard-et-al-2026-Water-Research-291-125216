import numpy as np
from scipy.optimize import minimize
import pandas as pd

# Time points
time_points = np.array([12, 24, 36, 48])

# Experimental TOC data
TOC_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": []
}

# Correct alpha dictionary (integer keys to match time_points)
alpha_values = {12: , 24: , 36: , 48: }
k_direct_uptake = 0.01
initial_TOC_range = [400, 600, 800, 1000, 1200]

# Metal-specific beta values
beta_metal_df = pd.DataFrame({
    'Time': [12]*5 + [24]*5 + [36]*5 + [48]*5,
    'Metal Concentration (g/L)': [0.002, 0.005, 0.01, 0.05, 0.1]*4,
    'β_metal': [
        # 12h
        ,
        # 24h
        ,
        # 36h
        ,
        # 48h
        
    ]
})

# Reserve model
def fit_model(params, TOC_obs, alpha_vals, beta_vals, init_TOC):
    k_mobil, k_decay, Y_reserve, k_assim = params
    E = init_TOC * Y_reserve
    error = 0
    for i, t in enumerate(time_points):
        alpha = alpha_vals[t]
        beta = beta_vals[i]
        J_assim = alpha * beta * k_assim * TOC_obs[i]
        J_mobil = beta * k_mobil * E
        J_decay = beta * k_decay * E
        J_direct = beta * k_direct_uptake * TOC_obs[i]
        E += J_assim - J_mobil - J_decay - J_direct
        TOC_pred = E / Y_reserve
        error += (TOC_pred - TOC_obs[i]) ** 2
    return error

# Run analysis
results = []

for init_TOC in initial_TOC_range:
    total_mse = 0

    for sample, obs in TOC_data.items():
        if sample == 'Control':
            beta_values = [1.0] * 4
        else:
            metal_conc = float(sample.split()[0])
            beta_values = [
                beta_metal_df.loc[
                    (beta_metal_df['Time'] == t) &
                    (beta_metal_df['Metal Concentration (g/L)'] == metal_conc),
                    'β_metal'
                ].values[0] for t in time_points
            ]

        # Fit model with k_assim included
        res = minimize(
            fit_model,
            [0.1, 0.05, 0.6, 0.02],  # Initial guesses
            args=(obs, alpha_values, beta_values, init_TOC),
            bounds=[(0.001, 2), (0.001, 0.5), (0.3, 0.7), (0.001, 0.05)],
            method='L-BFGS-B'
        )

        k_mobil, k_decay, Y, k_assim = res.x
        E = init_TOC * Y
        preds = []

        for i, t in enumerate(time_points):
            alpha = alpha_values[t]
            beta = beta_values[i]
            J_assim = alpha * beta * k_assim * obs[i]
            J_mobil = beta * k_mobil * E
            J_decay = beta * k_decay * E
            J_direct = beta * k_direct_uptake * obs[i]
            E += J_assim - J_mobil - J_decay - J_direct
            preds.append(E / Y)

        mse = np.mean((np.array(preds) - np.array(obs)) ** 2)
        total_mse += mse

    results.append((init_TOC, total_mse / len(TOC_data)))

# Show results
df = pd.DataFrame(results, columns=["Initial_TOC", "Avg_MSE"])
print(df)

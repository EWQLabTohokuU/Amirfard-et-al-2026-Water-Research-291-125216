import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import pandas as pd

# Data preparation
dry_weight_per_cell = 3.86e-13 * 1e3  # mg/cell
time_points = np.array([12, 24, 36, 48])

cfu_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": [],
}

observed_structure = {cond: np.array(cfu) * dry_weight_per_cell for cond, cfu in cfu_data.items()}

# Model parameters
params = {
    'mu_max': 0.06, 'K_s': 150
}

k_assim_lookup = {
    "Control": ,
    "0.002 g/L ZnO": ,
    "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": ,
    "0.05 g/L ZnO": ,
    "0.1 g/L ZnO": ,
}



fitted_params = {
    "Control": {
        "k_mobil": , "k_decay": , "Y_reserve": , "Y_growth": 
    },
    "0.002 g/L ZnO": {
        "k_mobil": , "k_decay": , "Y_reserve": , "Y_growth": 
    },
    "0.005 g/L ZnO": {
        "k_mobil": , "k_decay": , "Y_reserve": , "Y_growth": 
    },
    "0.01 g/L ZnO": {
        "k_mobil": , "k_decay": , "Y_reserve": , "Y_growth": 
    },
    "0.05 g/L ZnO": {
        "k_mobil": , "k_decay": , "Y_reserve": , "Y_growth": 
    },
    "0.1 g/L ZnO": {
        "k_mobil": , "k_decay": , "Y_reserve": , "Y_growth": 
    }
}

# DEB ODE model 

def deb_model(t, y, params, M, E_G):
    E, V, S = y
    J_assim = params['k_assim'] * S 
    J_mobil = params['k_mobil'] * E
    J_growth = params['Y_growth'] * J_mobil * S / (params['K_s'] + S)
    J_maintenance = params['k_decay'] * E
    dE_dt = J_assim - J_mobil
    dV_dt = max((J_growth - J_maintenance)/ E_G, 0)
    dS_dt = -J_assim / params['Y_reserve']
    return [dE_dt, dV_dt, dS_dt]

def predict_structure(E_G, cond, M):
    local_params = params.copy()
    local_params['k_mobil'] = fitted_params[cond]['k_mobil']
    local_params['k_decay'] = fitted_params[cond]['k_decay']
    local_params['k_assim'] = k_assim_lookup[cond] 
    local_params['Y_reserve'] = fitted_params[cond]['Y_reserve'] 
    local_params['Y_growth'] = fitted_params[cond]['Y_growth']  
    
    V0 = observed_structure[cond][0]
    y0 = [50.0, V0, 600.0]
    
    sol = solve_ivp(deb_model, [0, 48], y0, t_eval=time_points,
                    args=(local_params, M, E_G), method='RK45')
    return sol.y[1]

# Fit individual E_G for each condition and calculate SSE, MSE
optimized_EGs = {}
error_metrics = {}

for cond in observed_structure:
    M = 0 if cond == "Control" else float(cond.split()[0])
    
    def obj(E_G):
        pred = predict_structure(E_G[0], cond, M)
        obs = observed_structure[cond]
        return np.sum((np.log(obs + 1e-8) - np.log(pred + 1e-8))**2)

    res = minimize(obj, [100], bounds=[(10, 600)], method='L-BFGS-B')
    optimized_EGs[cond] = res.x[0]

    # Recalculate prediction for error
    pred_final = predict_structure(res.x[0], cond, M)
    obs_final = observed_structure[cond]
    residuals = np.log(obs_final + 1e-8) - np.log(pred_final + 1e-8)
    SSE = np.sum(residuals**2)
    MSE = SSE / len(time_points)

    error_metrics[cond] = {"E_G": res.x[0], "SSE": SSE, "MSE": MSE}
    print(f"{cond}: optimized E_G = {res.x[0]:.4f}, SSE = {SSE:.4f}, MSE = {MSE:.4f}")

# Convert to DataFrame for display
summary_df = pd.DataFrame.from_dict(error_metrics, orient='index')
summary_df.index.name = "Condition"
summary_df.reset_index(inplace=True)
summary_df = summary_df[["Condition", "E_G", "SSE", "MSE"]]
print("\n=== Summary Table ===")
print(summary_df)

# Visualization of observed vs predicted
conditions = list(observed_structure.keys())
n_conditions = len(conditions)
n_timepoints = len(time_points)

bar_width = 0.35
x = np.arange(n_timepoints)

fig, axs = plt.subplots(nrows=(n_conditions + 1) // 2, ncols=2, figsize=(14, 10))
axs = axs.flatten()

for idx, cond in enumerate(conditions):
    M = 0 if cond == "Control" else float(cond.split()[0])
    pred = predict_structure(optimized_EGs[cond], cond, M)
    obs = observed_structure[cond]

    ax = axs[idx]
    ax.bar(x - bar_width/2, obs, bar_width, label='Observed')
    ax.bar(x + bar_width/2, pred, bar_width, label='Predicted')
    ax.set_title(cond, fontsize=14)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{int(tp)}h' for tp in time_points], fontsize=14)
    ax.set_ylabel('Biomass (mg/L)', fontsize=14)
    ax.tick_params(axis='y', labelsize=14)
    ax.legend()
    ax.grid(True)

# Hide unused subplots if any
for j in range(idx + 1, len(axs)):
    fig.delaxes(axs[j])

fig.suptitle('Observed vs Predicted Structural Biomass', fontsize=16)
plt.tight_layout(rect=[0, 0, 1, 0.96])
plt.show()

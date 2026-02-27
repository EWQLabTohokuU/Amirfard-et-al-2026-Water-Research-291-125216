import seaborn as sns
import os
import pandas as pd
import matplotlib.pyplot as plt


# Updated k_assim Values
k_assim_lookup = {
   "Control": ,
    "0.002 g/L ZnO":,
    "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": ,
    "0.05 g/L ZnO": ,
    "0.1 g/L ZnO": ,

}


# Updated Fitted Parameters

fitted_params = {
"Control": {
            "k_mobil":, "k_decay":, "Y_reserve": 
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

# Updated Growth Parameters
growth_params = {
    "Control": {"mu_max": , "K_s": , "Y_growth": },
    "0.002 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.005 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.01 g/L ZnO": {"mu_max":, "K_s": , "Y_growth": },
    "0.05 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.1 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },

}


# Updated ATP Data (mol/mL)
ATP_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": [],
}


# Conjugation Efficiency Data
conjugation_eff_data = pd.DataFrame({
    "Sample": ["Control", "0.002 g/L ZnO", "0.005 g/L ZnO", "0.01 g/L ZnO", "0.05 g/L ZnO", "0.1 g/L ZnO"],
    24: [],
    36: [],
    48: [],
    60: []
})

# Initial Conditions
initial_TOC = 600

# Conjugation Time Points
time_points_conjugation = [24, 36, 48, 60]

# Updated Beta and Metal Resistance Parameters
beta_Values = {
    0.002: [],
    0.005: [],
    0.010: [],
    0.050: [],
    0.100: []
}

# Updated Metal Resistance Parameters
alpha_values = {"12h": , "24h": , "36h": , "48h": }
lambda_values = {"12h":, "24h": , "36h": , "48h": }

# Initial Conditions
initial_TOC = 600

# Conjugation Time Points
time_points_conjugation = [24, 36, 48, 60]

# Results Calculation
results = []
scaling_factor = 0.03

# Initialize energy pools
reserve_tracker = {sample: 0 for sample in fitted_params}
structure_tracker = {sample: 0 for sample in fitted_params}
dt = 12  # hours


for sample in fitted_params.keys():
    for i, time in enumerate(time_points_conjugation):
        TOC = initial_TOC
        k_assim = k_assim_lookup[sample]
        J_assim = k_assim * initial_TOC
        J_mobil = fitted_params[sample]["k_mobil"] * fitted_params[sample]["Y_reserve"] * TOC * scaling_factor
        J_structural = 0.4 * J_mobil
        structure_tracker[sample] += J_structural * dt
        E_structure = structure_tracker[sample]
        reserve_tracker[sample] += (J_assim - J_mobil) * dt
        E_reserve = max(0, reserve_tracker[sample])
        J_maintenance = fitted_params[sample]["k_decay"] * E_reserve


        J_growth = growth_params[sample]["Y_growth"] * J_mobil * (
    TOC / (growth_params[sample]["K_s"] + TOC)
)
        
        if sample != 'Control':
           M_actual = float(sample.split()[0])  # ZnO in g/L
           M_ref = 1.0
           M = M_actual / M_ref  # M is normalized for use in the equation only

           beta_index = i if time != 60 else 2
           beta = beta_Values[M_actual][beta_index]  
           alpha = alpha_values.get(f"{time}h", alpha_values["48h"])
           lambda_metal = lambda_values.get(f"{time}h", lambda_values["48h"])

           J_metal = beta * (1 + alpha * M) * M**0.2 / (1 + lambda_metal * M**1.2) * J_mobil
        else:
           J_metal = 0

        
        conjugation_eff = conjugation_eff_data.loc[conjugation_eff_data['Sample'] == sample, time].values[0]
        ATP = ATP_data[sample][i]
        ATP_max = max(ATP_data[sample])
        max_conjugation_eff = conjugation_eff_data[time].max()
        conjugation_eff_normalized = conjugation_eff / max_conjugation_eff 
        J_conjugation = conjugation_eff_normalized * (ATP / ATP_max) * J_mobil
        
        total_energy = J_growth + J_metal + J_maintenance + J_conjugation

        maintenance_pct = (J_maintenance / total_energy) * 100 if total_energy > 0 else 0
        growth_pct = (J_growth / total_energy) * 100 if total_energy > 0 else 0
        metal_resistance_pct = (J_metal / total_energy) * 100 if total_energy > 0 else 0
        conjugation_pct = (J_conjugation / total_energy) * 100 if total_energy > 0 else 0
        results.append({  
            'Sample': sample,
            'Time': time,
            'E_reserve': E_reserve,
            'E_structure': E_structure,
            'J_assim': J_assim,
            'J_growth': J_growth,
            'J_metal': J_metal,
            'J_conjugation': J_conjugation,
            'J_maintenance': J_maintenance,
            'J_structural': J_structural,
            'J_mobil': J_mobil,
            'growth_pct': growth_pct,                    
            'metal_resistance_pct': metal_resistance_pct, 
            'conjugation_pct': conjugation_pct,          
            'maintenance_pct': maintenance_pct           
        })
        
        
# Create DataFrame
df = pd.DataFrame(results)

# Normalize total energy flux for percentage plot
df['total_energy'] = (
    df['J_growth'] +
    df['J_metal'] +
    df['J_conjugation'] +
    df['J_mobil'] +
    df['J_assim'] +
    df['J_maintenance']
)

# Add percentage columns
df['Jgrowth'] = (df['J_growth'] / df['total_energy']) * 100
df['Jmetal'] = (df['J_metal'] / df['total_energy']) * 100
df['Jconjugation'] = (df['J_conjugation'] / df['total_energy']) * 100
df['Jmobilization'] = (df['J_mobil'] / df['total_energy']) * 100
df['Jassimmilation'] = (df['J_assim'] / df['total_energy']) * 100
df['Jmaintenance'] = (df['J_maintenance'] / df['total_energy']) * 100



# Sort so "Control" appears first on x-axis ---
df['Sample'] = pd.Categorical(df['Sample'], categories=[
    'Control',
    '0.002 g/L ZnO', '0.005 g/L ZnO', '0.01 g/L ZnO',
    '0.05 g/L ZnO', '0.1 g/L ZnO'
], ordered=True)

df = df.sort_values(by=['Sample', 'Time'])
# Ensure Time is numeric
df['Time'] = df['Time'].astype(int)

# Smooth gradient from light to dark for 24h → 60h
shade_index = {24: 2, 36: 4, 48: 6, 60: 8}

# Generate pastel palette dictionaries for each energy type
green_palette  = {t: sns.color_palette("Greens", 10)[shade_index[t]] for t in df['Time'].unique()}
purple_palette = {t: sns.color_palette("Purples", 10)[shade_index[t]] for t in df['Time'].unique()}
blue_palette   = {t: sns.color_palette("Blues", 10)[shade_index[t]] for t in df['Time'].unique()}
orange_palette = {t: sns.color_palette("Oranges", 10)[shade_index[t]] for t in df['Time'].unique()}
gray_palette   = {t: sns.color_palette("Greys", 10)[shade_index[t]] for t in df['Time'].unique()}
red_palette    = {t: sns.color_palette("Reds", 10)[shade_index[t]] for t in df['Time'].unique()}


# Create DataFrame after plotting if not yet done
df = pd.DataFrame(results)

# Normalize total energy flux for percentage plot
df['total_energy'] = (
    df['J_growth'] +
    df['J_metal'] +
    df['J_conjugation'] +
    df['J_mobil'] +
    df['J_assim'] +
    df['J_maintenance']
)

# Add percentage columns
df['Jgrowth'] = (df['J_growth'] / df['total_energy']) * 100
df['Jmetal'] = (df['J_metal'] / df['total_energy']) * 100
df['Jconjugation'] = (df['J_conjugation'] / df['total_energy']) * 100
df['Jmobilization'] = (df['J_mobil'] / df['total_energy']) * 100
df['Jassimmilation'] = (df['J_assim'] / df['total_energy']) * 100
df['Jmaintenance'] = (df['J_maintenance'] / df['total_energy']) * 100

# Prepare label
df['Label'] = df['Sample'] + " (" + df['Time'].astype(str) + "h)"
df = df.sort_values(by=['Sample', 'Time'])


# --- Step 1: Create display label for x-axis ---
df['Label'] = df['Sample'] + " (" + df['Time'].astype(str) + "h)"

# --- Step 2: Sort so "Control" appears first on x-axis ---
df['Sample'] = pd.Categorical(df['Sample'], categories=[
    'Control',
    '0.002 g/L ZnO', '0.005 g/L ZnO', '0.01 g/L ZnO',
    '0.05 g/L ZnO', '0.1 g/L ZnO'
], ordered=True)

df = df.sort_values(by=['Sample', 'Time'])

# --- Step 3: Set up soft pastel colors for each energy type ---
colors = {
    'Jgrowth': '#A1D99B',         # pastel green
    'Jmetal': '#FC9272',          # pastel red
    'Jconjugation': '#9ECAE1',    # pastel blue
    'Jmobilization': '#FDD0A2',          # pastel orange
    'Jassimmilation': '#D4B9DA',          # pastel purple-pink
    'Jmaintenance': '#BDBDBD'     # gray
}

# --- Step 4: Create the plot ---

fig, ax = plt.subplots(figsize=(20, 10))  # create a single plot axis
df.set_index('Label')[list(colors.keys())].plot(
    kind='bar',
    stacked=True,
    width=0.85,
    color=[colors[col] for col in colors],
    edgecolor='black',
    ax=ax
)


# --- Step 5: Beautify the chart ---
ax.set_title("Total Energy Flux Allocation", fontsize=20, weight='bold')
ax.set_ylabel("Percentage (%)", fontsize=19)
ax.set_xlabel("Sample (Time)", fontsize=25)

# Ticks formatting
ax.tick_params(axis='x', labelrotation=90, labelsize=10)
ax.tick_params(axis='y', labelsize=12)

# Remove internal gridlines
ax.grid(False)

# External legend
ax.legend(
    title="Energy Type",
    bbox_to_anchor=(1.01, 1),
    loc='upper left',
    fontsize=19,
    title_fontsize=19
)

plt.tight_layout()
plt.savefig("flux_allocation_final.tif", dpi=600, bbox_inches='tight', format='tiff', pil_kwargs={"compression": "tiff_lzw"})
plt.show()

fig, ax = plt.subplots(figsize=(20, 10))  # create a single plot axis

# Set Times New Roman globally
plt.rcParams['font.family'] = 'Times New Roman'
# Plot the stacked bar chart
stacked = df.set_index('Label')[list(colors.keys())].plot(
    kind='bar',
    stacked=True,
    width=0.85,
    color=[colors[col] for col in colors],
    edgecolor='black',
    ax=ax
)

# Add text labels
for container in stacked.containers:
    labels = [f"{v.get_height():.0f}%" if v.get_height() > 0.8 else "" for v in container]
    stacked.bar_label(container, labels=labels, label_type='center', fontsize=17, color='black')

# Beautify
ax.set_title("Total Energy Allocation", fontsize=25, weight='bold')
ax.set_ylabel("Percentage (%)", fontsize=26)
ax.set_xlabel("Sample (Time)", fontsize=26)
for label in ax.get_xticklabels():
    label.set_rotation(45)
    label.set_ha('right')  # Aligns label to the right
    label.set_fontsize(20)  # Keeps the font size large
ax.tick_params(axis='y', labelsize=20)
ax.grid(False)

# External legend
ax.legend(
    title="Energy Fluxes",
    bbox_to_anchor=(1.01, 1),
    loc='upper left',
    fontsize=22,
    title_fontsize=22,
    prop={'style': 'italic', 'size': 22}
)

plt.tight_layout()
plt.savefig(
    "flux_Conjugation_final.png",
    dpi=600,
    bbox_inches='tight',
    format='png'
)
plt.show()
# Define output path
folder = r""
filename = "flux_conjugation_results.xlsx"
output_path = os.path.join(folder, filename)

df.to_excel(output_path, index=False)
print(f"Results saved to: {output_path}")


import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# Updated k_assim Values
k_assim_lookup = {
    "Control": ,
    "0.002 g/L ZnO":  ,
    "0.005 g/L ZnO": ,
    "0.01 g/L ZnO": ,
    "0.05 g/L ZnO": ,
    "0.1 g/L ZnO": ,
}

# Updated Fitted Parameters
fitted_params = {
"Control": {
            "k_mobil": , "k_decay": , "Y_reserve": 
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
    "0.01 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.05 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },
    "0.1 g/L ZnO": {"mu_max": , "K_s": , "Y_growth": },

}


# Biofilm Data (OD550)
biofilm_data = {
    "Control": [],
    "0.002 g/L ZnO": [],
    "0.005 g/L ZnO": [],
    "0.01 g/L ZnO": [],
    "0.05 g/L ZnO": [],
    "0.1 g/L ZnO": []

}
biofilm_max = max(max(b) for b in biofilm_data.values())

# Metal Resistance Parameters
beta_Values = {
    0.002: [],
    0.005: [],
    0.010: [],
    0.050: [],
    0.100: []
}

alpha_values = {"12h": , "24h": , "36h": , "48h": }
lambda_values = {"12h":, "24h": , "36h": , "48h": }

# Initial Conditions
initial_TOC = 600
time_points = [12, 24, 36, 48]

# Results Calculation 
results = []
scaling_factor = 0.03  # Scaling factor to adjust mobilization
# Initialize energy pools
reserve_tracker = {sample: 0 for sample in fitted_params}
structure_tracker = {sample: 0 for sample in fitted_params}
dt = 12  # hours
for sample in fitted_params.keys():
    for i, time in enumerate(time_points):
        TOC = initial_TOC
        k_assim = k_assim_lookup[sample]
        J_assim = k_assim * TOC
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
            M_actual = float(sample.split()[0])  # ZnO concentration in g/L
            M_ref = 1.0  # Reference for normalization
            M = M_actual / M_ref  # Normalize M to be dimensionless (M_norm)

            beta = beta_Values[M_actual][i]  
            alpha = alpha_values[f"{time}h"]
            lambda_metal = lambda_values[f"{time}h"]

           
            J_metal = beta * (1 + alpha * M) * M**0.2 / (1 + lambda_metal * M**1.2) * J_mobil
        else:
            J_metal = 0


        J_biofilm = fitted_params[sample]["Y_reserve"] * J_mobil * (biofilm_data[sample][i] / biofilm_max)

        total_energy = J_growth + J_metal + J_maintenance + J_biofilm

        maintenance_pct = (J_maintenance / total_energy) * 100 if total_energy > 0 else 0
        growth_pct = (J_growth / total_energy) * 100 if total_energy > 0 else 0
        metal_resistance_pct = (J_metal / total_energy) * 100 if total_energy > 0 else 0
        biofilm_pct = (J_biofilm / total_energy) * 100 if total_energy > 0 else 0

        results.append({
            'Sample': sample,
            'Time': time,
            'E_reserve': E_reserve,
            'J_assim': J_assim,
            'J_growth': J_growth,
            'J_metal': J_metal,
            'J_biofilm': J_biofilm,
            'J_maintenance': J_maintenance,
            'J_mobil': J_mobil,
            'growth_pct': growth_pct,
            'metal_resistance_pct': metal_resistance_pct,
            'biofilm_pct': biofilm_pct,
            'maintenance_pct': maintenance_pct,
            'E_structure': E_structure,
            'J_structural': J_structural
        })

# Create DataFrame
df = pd.DataFrame(results)
plt.rcParams['font.family'] = 'Arial'
# Normalize total energy flux for energy flux plot
df['total_energy'] = df['J_growth'] + df['J_metal'] + df['J_maintenance'] + df['J_mobil'] + df['J_assim'] + df['J_biofilm']
df['Jgrowth'] = (df['J_growth'] / df['total_energy']) * 100
df['Jmetal'] = (df['J_metal'] / df['total_energy']) * 100
df['Jmaintenance'] = (df['J_maintenance'] / df['total_energy']) * 100
df['Jmobilization'] = (df['J_mobil'] / df['total_energy']) * 100
df['Jassimmilation'] = (df['J_assim'] / df['total_energy']) * 100
df['Jbiofilm'] = (df['J_biofilm'] / df['total_energy']) * 100

# Step 1: Create display label for x-axis
df['Label'] = df['Sample'] + " (" + df['Time'].astype(str) + "h)"

# Step 2: Sort so "Control" appears first on x-axis
df['Sample'] = pd.Categorical(df['Sample'], categories=[
    'Control',
    '0.002 g/L ZnO', '0.005 g/L ZnO', '0.01 g/L ZnO',
    '0.05 g/L ZnO', '0.1 g/L ZnO'
], ordered=True)

df = df.sort_values(by=['Sample', 'Time'])

# Step 3: Set up pastel colors for each energy flux type
colors = {
    'Jgrowth': '#A1D99B',         # pastel green
    'Jmetal': '#FC9272',          # pastel red
    'Jbiofilm': '#9ECAE1',        # pastel blue
    'Jmobilization': '#FDD0A2',          # pastel orange
    'Jassimmilation': '#D4B9DA',          # pastel purple-pink
    'Jmaintenance': '#BDBDBD'     # gray
}

# Step 4: Create the stacked bar chart
fig, ax = plt.subplots(figsize=(20, 7))
# Set Times New Roman globally
plt.rcParams['font.family'] = 'Times New Roman'

df.set_index('Label')[list(colors.keys())].plot(
    kind='bar',
    stacked=True,
    width=0.85,
    color=[colors[col] for col in colors],
    edgecolor='black',
    ax=ax
)

# Step 5: Customize plot aesthetics
ax.set_title("Total Energy Flux Allocation", fontsize=16, weight='bold')
ax.set_ylabel("Percentage (%)", fontsize=12)
ax.set_xlabel("Sample (Time)", fontsize=12)
ax.tick_params(axis='x', rotation=90, labelsize=10)
ax.tick_params(axis='y', labelsize=12)
ax.grid(False)

# External legend for clarity
ax.legend(
    title="Energy Fluxes",
    bbox_to_anchor=(1.01, 1),
    loc='upper left',
    fontsize=12,
    title_fontsize=13
)

plt.tight_layout()
plt.show()
print(df.columns)  

# Make sure Time is int
df['Time'] = df['Time'].astype(int)

# Smooth pastel shades for time points
shade_index = {12: 2, 24: 4, 36: 6, 48: 8}

# Palettes: hue=int, keys must match Time values
green_palette  = {t: sns.color_palette("Greens", 10)[shade_index[t]] for t in df['Time'].unique()}
purple_palette = {t: sns.color_palette("Purples", 10)[shade_index[t]] for t in df['Time'].unique()}
blue_palette   = {t: sns.color_palette("Blues", 10)[shade_index[t]] for t in df['Time'].unique()}
orange_palette = {t: sns.color_palette("Oranges", 10)[shade_index[t]] for t in df['Time'].unique()}
gray_palette   = {t: sns.color_palette("Greys", 10)[shade_index[t]] for t in df['Time'].unique()}
red_palette    = {t: sns.color_palette("Reds", 10)[shade_index[t]] for t in df['Time'].unique()}

# Order the samples
df['Sample'] = pd.Categorical(df['Sample'], categories=[
    'Control', '0.002 g/L ZnO', '0.005 g/L ZnO',
    '0.01 g/L ZnO', '0.05 g/L ZnO', '0.1 g/L ZnO'
], ordered=True)
df = df.sort_values(by=['Sample', 'Time'])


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
ax.set_title("Total Energy Flux Allocation", fontsize=18, weight='bold')
ax.set_ylabel("Percentage (%)", fontsize=16)
ax.set_xlabel("Sample (Time)", fontsize=16)

# Ticks formatting
ax.tick_params(axis='x', labelrotation=90, labelsize=10)
ax.tick_params(axis='y', labelsize=12)

# Remove internal gridlines
ax.grid(False)

# External legend
ax.legend(
    title="Energy Fluxes",
    bbox_to_anchor=(1.01, 1),
    loc='upper left',
    fontsize=12,
    title_fontsize=13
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
plt.savefig("flux_biofilm_final.png", dpi=600, bbox_inches='tight', format='png')
plt.show()

# Define output path
folder = r""
filename = "flux_biofilm_results.xlsx"
output_path = os.path.join(folder, filename)

df.to_excel(output_path, index=False)
print(f"Results saved to: {output_path}")


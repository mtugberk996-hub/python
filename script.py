import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# --- USER INPUTS ---
# Select the crippling calculation method: 'Bruhn' or 'HSB'
crippling_method = 'HSB'  # or 'Bruhn'

# Select the cross-section and material numbers
cs_no = 1
skin_material_no = 1
stiffener_material_no = 1
# --- END USER INPUTS ---


#---------------------------------------------------
# FILE READING AND DATA EXTRACTION
#---------------------------------------------------

# Read cross-section properties
df_cs = pd.read_csv("CS_properties.txt", sep=r'\s+')
df_cs = df_cs.loc[df_cs['CS#'] == cs_no]

# Extract geometry
widths = df_cs[[f"b{i}" for i in range(1, 17)]].iloc[0].to_numpy()
thicknesses = df_cs[[f"t{i}" for i in range(1, 17)]].iloc[0].to_numpy()
r = df_cs["r"].iloc[0] # Corner radius for HSB

# Read material properties
df_mat = pd.read_csv("Material_Properties.txt", sep=r'\s+')

# Skin material properties
skin_props = df_mat.loc[df_mat['No'] == skin_material_no].squeeze()
E_skin = skin_props['E[MPa]']
Fcy_skin = skin_props['Fcy[MPa]']
Ftu_skin = skin_props['Ftu[MPa]']
nu_skin = skin_props['ν[-]']

# Stiffener material properties
stiffener_props = df_mat.loc[df_mat['No'] == stiffener_material_no].squeeze()
E_stiffener = stiffener_props['E[MPa]']
Fcy_stiffener = stiffener_props['Fcy[MPa]']
Ftu_stiffener = stiffener_props['Ftu[MPa]']
Fty_stiffener = stiffener_props['Fty[MPa]'] # Tensile yield for HSB
nu_stiffener = stiffener_props['ν[-]']


# Stiffener and skin element indices
stiffener_indices = list(range(6, 16))
skin_indices = list(range(0, 6))
N = len(widths)

#---------------------------------------------------
# ELEMENT PLACEMENT AND GEOMETRY CALCULATION
#---------------------------------------------------
areas = widths * thicknesses
x_centroids = np.zeros(N)
y_centroids = np.zeros(N)

padup_exists = (thicknesses[0] > 0 or thicknesses[1] > 0)

for i in range(N):
    # X centroid calculations (as provided by user)
    if i in [0,4]: x_centroids[i] = -widths[i]/2
    elif i in [1,5]: x_centroids[i] = widths[i]/2
    elif i in [2]: x_centroids[i] = -widths[0]-widths[i]/2 if padup_exists else -widths[i]/2
    elif i in [3]: x_centroids[i] = widths[1]+widths[i]/2 if padup_exists else widths[i]/2
    elif i in [10,11]: x_centroids[i] = 0
    elif i in [8,12]: x_centroids[i] = -widths[i]/2-widths[10]/2
    elif i in [9,13]: x_centroids[i] = widths[i]/2+widths[10]/2
    elif i in [6]: x_centroids[i] = widths[i]/2-widths[8]-widths[10]/2
    elif i in [14]: x_centroids[i] = widths[i]/2-widths[12]-widths[10]/2
    elif i in [7]: x_centroids[i] = -widths[i]/2+widths[9]+widths[10]/2
    elif i in [15]: x_centroids[i] = -widths[i]/2+widths[13]+widths[10]/2

    # Y centroid calculations (as provided by user)
    if i in [0,1]: y_centroids[i] = thicknesses[i]/2
    elif i in [2,3]: y_centroids[i] = thicknesses[i]/2
    elif i in [4]: y_centroids[i] = (thicknesses[0] if padup_exists else thicknesses[2]) + thicknesses[i]/2
    elif i in [5]: y_centroids[i] = (thicknesses[1] if padup_exists else thicknesses[3]) + thicknesses[i]/2
    elif i in [10]: y_centroids[i] = (thicknesses[0]+thicknesses[4] if padup_exists else thicknesses[2]+thicknesses[4]) + thicknesses[i]/2
    elif i in [11]: y_centroids[i] = y_centroids[10] + thicknesses[10]/2 + thicknesses[i]/2
    elif i in [12,13]: y_centroids[i] = y_centroids[11] + thicknesses[11]/2 - thicknesses[i]/2
    elif i in [14]: y_centroids[i] = y_centroids[11] + thicknesses[11]/2 - thicknesses[12] - thicknesses[i]/2
    elif i in [15]: y_centroids[i] = y_centroids[11] + thicknesses[11]/2 - thicknesses[13] - thicknesses[i]/2
    elif i in [8]: y_centroids[i] = (thicknesses[0]+thicknesses[4] if padup_exists else thicknesses[2]+thicknesses[4]) + thicknesses[i]/2
    elif i in [9]: y_centroids[i] = (thicknesses[1]+thicknesses[5] if padup_exists else thicknesses[3]+thicknesses[5]) + thicknesses[i]/2
    elif i in [6]: y_centroids[i] = y_centroids[8] + thicknesses[8]/2 + thicknesses[i]/2
    elif i in [7]: y_centroids[i] = y_centroids[9] + thicknesses[9]/2 + thicknesses[i]/2


#---------------------------------------------------
# CROSS SECTION PROPERTY CALCULATIONS
#---------------------------------------------------
A = np.sum(areas)
x_c = np.sum(areas * x_centroids) / A if A > 0 else 0
y_c = np.sum(areas * y_centroids) / A if A > 0 else 0

Ixx = np.sum((widths * thicknesses**3)/12 + areas*(y_centroids - y_c)**2)
Iyy = np.sum((thicknesses * widths**3)/12 + areas*(x_centroids - x_c)**2)
Ixy = np.sum(areas*(x_centroids - x_c)*(y_centroids - y_c))

print("\n--- CROSS SECTION RESULTS ---")
print(f"Total Area A = {A:.2f} mm^2")
print(f"Centroid (x_c, y_c) = ({x_c:.2f}, {y_c:.2f}) mm")
print(f"Ixx = {Ixx:.2f} mm^4")
print(f"Iyy = {Iyy:.2f} mm^4")
print(f"Ixy = {Ixy:.2f} mm^4")

#---------------------------------------------------
# CRIPPLING CALCULATION
#---------------------------------------------------

# --- BRUHN METHOD ---
def calculate_bruhn_crippling(widths, thicknesses, areas, E, Fcy):
    active_indices = [i for i in stiffener_indices if areas[i] > 0]

    crippling_elements = {}
    for i in active_indices:
        if i not in [10, 11]:
            crippling_elements[i] = {'b': widths[i], 't': thicknesses[i], 'area': areas[i]}

    if 10 in active_indices and 11 in active_indices:
        crippling_elements['web'] = {'b': thicknesses[10] + thicknesses[11], 't': widths[10], 'area': areas[10] + areas[11]}
    elif 10 in active_indices:
        crippling_elements[10] = {'b': widths[10], 't': thicknesses[10], 'area': areas[10]}
    elif 11 in active_indices:
        crippling_elements[11] = {'b': widths[11], 't': thicknesses[11], 'area': areas[11]}

    edge_supporters = {6:[8], 7:[9], 8:[6,'web'], 9:[7,'web'], 'web':[8,9,12,13], 12:['web',14], 13:['web',15], 14:[12], 15:[13]}

    C_coeffs = {}
    for i in crippling_elements:
        supported = [s for s in edge_supporters.get(i, []) if s in crippling_elements]
        C_coeffs[i] = 0.566 if len(supported) == 1 else 1.425

    def get_stress(b, t, E, Fcy, C):
        if b < t: b, t = t, b
        if b == 0 or t == 0: return 0
        return C * Fcy**0.6 * E**0.4 / (b / t)**0.8

    stresses = {i: get_stress(crippling_elements[i]['b'], crippling_elements[i]['t'], E, Fcy, C_coeffs[i]) for i in crippling_elements}

    total_area = sum(elem['area'] for elem in crippling_elements.values())
    if total_area == 0: return 0

    weighted_stress = sum(stresses[i] * crippling_elements[i]['area'] for i in crippling_elements)
    return weighted_stress / total_area

# --- HSB METHOD ---
def calculate_hsb_crippling(widths, thicknesses, areas, E, Fty, r, cs_no):
    df_types = pd.read_csv("HSB_types.txt", sep=r'\s+')
    df_types = df_types.loc[df_types['CS#'] == cs_no]
    element_types = df_types[[f"type{i}" for i in range(1, 17)]].iloc[0].to_numpy()

    active_indices = [i for i in stiffener_indices if areas[i] > 0]

    # Handle element combinations for HSB
    hsb_elements = {}
    processed_indices = []
    for i in active_indices:
        if i in processed_indices: continue
        # Special case for element 12: combine with 11
        if i == 12 and 11 in active_indices:
            b = widths[11] + widths[12]
            t = thicknesses[12] # Assume same thickness
            hsb_elements[i] = {'b': b, 't': t, 'area': b*t, 'type': element_types[i]}
            processed_indices.extend([11, 12])
        else:
             hsb_elements[i] = {'b': widths[i], 't': thicknesses[i], 'area': areas[i], 'type': element_types[i]}

    edge_supporters = {6:[8], 7:[9], 8:[6,10,11], 9:[7,10,11], 10:[8,9,11], 11:[8,9,10,12,13], 12:[11,14], 13:[11,15], 14:[12], 15:[13]}

    Ki_coeffs = {}
    for i in hsb_elements:
        num_supported = len([s for s in edge_supporters.get(i, []) if s in active_indices])
        Ki_coeffs[i] = 0.41 if num_supported == 1 else 3.6

    stresses = {}
    for i, elem in hsb_elements.items():
        b, t, type = elem['b'], elem['t'], elem['type']
        if b == 0 or t == 0:
            stresses[i] = 0
            continue

        # Calculate effective width 'a'
        if type == 1: a = (b+t) - 0.5*(t+r/2)
        elif type == 2: a = (b+t) - t/2*(1-0.2*r**2/(t**2))
        elif type == 3: a = (b+t/2) - t/2*(0.25-0.2*r**2/t**2)
        elif type == 4: a = (b+t) - t/2*(1.5-0.2*r**2/t**2)
        elif type == 5: a = (b+t)-(t+r/2)
        elif type == 6: a = (b+t)-t*(1-0.2*r**2/t**2)
        elif type == 7: a = (b+t)-t*(1.5-0.2*r**2/t**2)
        else: a = b # Default for type 0 or undefined

        Ki = Ki_coeffs[i]
        xi = (a / t) * np.sqrt(Fty / (Ki * E))

        if 0.001 <= xi <= 1.095: yi = 1.4 - 0.628 * xi
        elif 1.095 < xi <= 1.633: yi = 0.78 / xi
        elif xi > 1.633: yi = 0.69 / xi**0.75
        else: yi = 0 # Or handle as error

        stresses[i] = yi * Fty

    total_area = sum(elem['area'] for elem in hsb_elements.values())
    if total_area == 0: return 0

    weighted_stress = sum(stresses[i] * hsb_elements[i]['area'] for i in hsb_elements)
    return weighted_stress / total_area


# --- Execute Calculation ---
if crippling_method == 'Bruhn':
    Fcs = calculate_bruhn_crippling(widths, thicknesses, areas, E_stiffener, Fcy_stiffener)
    print(f"\n--- BRUHN CRIPPLING RESULTS ---")
    print(f"Crippling Allowable Fcs = {Fcs:.2f} MPa")
elif crippling_method == 'HSB':
    Fcs = calculate_hsb_crippling(widths, thicknesses, areas, E_stiffener, Fty_stiffener, r, cs_no)
    print(f"\n--- HSB CRIPPLING RESULTS ---")
    print(f"Crippling Allowable Fcs = {Fcs:.2f} MPa")
else:
    print(f"Error: Unknown crippling_method '{crippling_method}'")


#---------------------------------------------------
# CROSS SECTION PLOT
#---------------------------------------------------
plt.figure(figsize=(10,5))

for i in range(N):
    if widths[i] == 0 or thicknesses[i] == 0: continue
    x0 = x_centroids[i] - widths[i]/2
    y0 = y_centroids[i] - thicknesses[i]/2
    color = 'blue' if i in skin_indices else 'red'
    rect = plt.Rectangle((x0, y0), widths[i], thicknesses[i], fill=None, edgecolor=color)
    plt.gca().add_patch(rect)

plt.scatter(x_c, y_c, color='green', marker='+', s=120, label='Centroid')

from matplotlib.patches import Patch
legend_elements = [Patch(facecolor='blue', edgecolor='blue', label='Skin'),
                   Patch(facecolor='red', edgecolor='red', label='Stiffener'),
                   plt.Line2D([0], [0], marker='+', color='w', markerfacecolor='green', markersize=10, label='Centroid')]
plt.legend(handles=legend_elements)

plt.title("Cross Section Layout")
plt.xlabel("X [mm]")
plt.ylabel("Y [mm]")
plt.grid(True)
plt.axis('equal')
plt.show()

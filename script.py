import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Dosya adı
filename = "CS_properties.txt"

# CS Başlıklı dosyayı oku
df = pd.read_csv(filename, sep=r'\s+')

# Kullanmak istediğin CS numarası
cs_no = 1
crippling_method_choice = "HSB" # "Bruhn" or "HSB"

# İlgili CS satırını seç
df_cs = df.loc[df['CS#'] == cs_no]

#  sütunlarını ayır
widths = df_cs[[f"b{i}" for i in range(1, 17)]].iloc[0].to_numpy()
thicknesses = df_cs[[f"t{i}" for i in range(1, 17)]].iloc[0].to_numpy()

a = df_cs["a"].iloc[0]
b0 = df_cs["b0"].iloc[0]
R = df_cs["R"].iloc[0]
ts = df_cs["ts"].iloc[0]
r = df_cs["r"].iloc[0]



print("Widths  (b): ", widths)
print("Thickness (t): ", thicknesses)
print(a, b0, R, ts)




# Stiffener element indices
stiffener_indices = list(range(6, 16))
skin_indices = list(range(0, 6))

# Dosya adı CS
df_mat = pd.read_csv("Material_Properties.txt", sep=r'\s+')

# Malzeme numarasıyla seçim
skin_material_no = 1
stiffener_material_no = 1

# Skin material properties
skin_props = df_mat.loc[df_mat['No'] == skin_material_no].squeeze()
material_name_skin = skin_props['Material']
E_skin = skin_props['E[MPa]']
Fcy_skin = skin_props['Fcy[MPa]']
Ftu_skin = skin_props['Ftu[MPa]']
nu_skin = skin_props['ν[-]']

# Stiffener material properties
stiffener_props = df_mat.loc[df_mat['No'] == stiffener_material_no].squeeze()
material_name_stiffener = stiffener_props['Material']
E_stiffener = stiffener_props['E[MPa]']
Fcy_stiffener = stiffener_props['Fcy[MPa]']
Ftu_stiffener = stiffener_props['Ftu[MPa]']
Fty_stiffener = stiffener_props['Fty[MPa]']
nu_stiffener = stiffener_props['ν[-]']

####

N = len(widths)

#---------------------------------------------------
# ELEMAN YERLEŞİMİ
#---------------------------------------------------
areas = widths * thicknesses
x_centroids = np.zeros(N)
y_centroids = np.zeros(N)

current_x = 0

# Skin pad-up var mı kontrol
padup_exists = (thicknesses[0] > 0 or thicknesses[1] > 0)

# Y build başlangıcı
y_build = 0


for i in range(N):

        # X centroid
    if i in [0,4]:  # Left Skin pad-up and Left Doubler
        x_centroids[i] = -widths[i] / 2
    elif i in [1, 5]: # Right Skin pad-up and Right Doubler
        x_centroids[i] = widths[i] / 2
    elif i in [2]:  # Skin Left
        if padup_exists:
            x_centroids[i] = -widths[0]-widths[i]/2
        else:
            x_centroids[i] = - widths[i] / 2
    elif i in [3]:  # Skin Right
        if padup_exists:
            x_centroids[i] = widths[1]+widths[i]/2
        else:
            x_centroids[i] =  widths[i] / 2
    elif i in [10,11]: # Stiffener Web
        x_centroids[i] = 0
    elif i in [8, 12]: # Stiffener Left Inner Outer Flange
        x_centroids[i] = -widths[i] / 2 - widths[10] / 2
    elif i in [9, 13]: # Stiffener Right Inner Outer Flange
        x_centroids[i] = widths[i] / 2 + widths[10] / 2
    elif i in [6]: # Stiffener Left Outer Lip
        x_centroids[i] = widths[i] / 2 -widths[8] - widths[10] / 2
    elif i in [14]: # Stiffener Left Inner Lip
        x_centroids[i] = widths[i] / 2 - widths[12] - widths[10] / 2
    elif i in [7]: # Stiffener Right Outer Lip
        x_centroids[i] = -widths[i] / 2 + widths[9] + widths[10] / 2
    elif i in [15]: # Stiffener Right Inner Lip
        x_centroids[i] = -widths[i] / 2 + widths[13] + widths[10] / 2


    # Y centroid
    if i in [0,1]:  # Skin pad-up
        y_centroids[i] = thicknesses[i]/2
    elif i in [2,3]:  # Skin
        if padup_exists:
              y_centroids[i] =  thicknesses[i]/2
        else:
              y_centroids[i] = thicknesses[i]/2
    elif i in [4]:  # Doubler Left
        if padup_exists:
              y_centroids[i] = thicknesses[0]+thicknesses[i]/2
        else:
              y_centroids[i] = thicknesses[2]+thicknesses[i]/2
    elif i in [5]:  # # Doubler Right
        if padup_exists:
              y_centroids[i] = thicknesses[1] + thicknesses[i] / 2
        else:
              y_centroids[i] = thicknesses[3] + thicknesses[i] / 2
    elif i in [10]:
              y_centroids[i] = thicknesses[0] + thicknesses[4] + thicknesses[i] / 2
    elif i in [11]:
              y_centroids[i] = y_centroids[10] + thicknesses[10]/2 + thicknesses[i]/2
    elif i in [12,13]:
              y_centroids[i] = y_centroids[11] + thicknesses[11] / 2 - thicknesses[i] / 2
    elif i in [14]:
              y_centroids[i] = y_centroids[11] + thicknesses[11] / 2 - thicknesses[12]-thicknesses[i]/2
    elif i in [15]:
              y_centroids[i] = y_centroids[11] + thicknesses[11] / 2 - thicknesses[13]-thicknesses[i]/2
    elif i in [8]:
        if padup_exists:
            y_centroids[i] = thicknesses[0] + thicknesses[4] + thicknesses[i]/2
        else:
            y_centroids[i] = thicknesses[2] + thicknesses[4] + thicknesses[i]/2
    elif i in [9]:
              y_centroids[i] = thicknesses[1] + thicknesses[5] + thicknesses[i]/2
    elif i in [6]:
        if padup_exists:
            y_centroids[i] = thicknesses[0] + thicknesses[4] + thicknesses[8]+ thicknesses[i]/2
        else:
            y_centroids[i] = thicknesses[2] + thicknesses[4] + thicknesses[8]+ thicknesses[i]/2
    elif i in [7]:
        if padup_exists:
            y_centroids[i] = thicknesses[1] + thicknesses[5] + thicknesses[9] + thicknesses[i] / 2
        else:
            y_centroids[i] = thicknesses[3] + thicknesses[5] + thicknesses[9] + thicknesses[i] / 2


#---------------------------------------------------
# CROSS SECTION HESAPLARI
#---------------------------------------------------
A = np.sum(areas)
x_c = np.sum(areas * x_centroids) / A
y_c = np.sum(areas * y_centroids) / A

Ixx = np.sum((widths * thicknesses**3)/12 + areas*(y_centroids - y_c)**2)
Iyy = np.sum((thicknesses * widths**3)/12 + areas*(x_centroids - x_c)**2)
Ixy = np.sum(areas*(x_centroids - x_c)*(y_centroids - y_c))

print("\n--- CROSS SECTION RESULTS ---")
print(f"Toplam Alan A = {A:.2f} mm^2")
print(f"Ağırlık Merkezi (x_c, y_c) = ({x_c:.2f}, {y_c:.2f}) mm")
print(f"Ixx = {Ixx:.2f} mm^4")
print(f"Iyy = {Iyy:.2f} mm^4")
print(f"Ixy = {Ixy:.2f} mm^4")

#---------------------------------------------------
# CRIPPLING CALCULATION
#---------------------------------------------------
if crippling_method_choice == "HSB":
    print("\n--- HSB CRIPPLING RESULTS ---")
    df_types = pd.read_csv("HSB_types.txt", sep=r'\s+')
    df_types = df_types.loc[df_types['CS#'] == cs_no]
    element_types = df_types[[f"type{i}" for i in range(1, 17)]].iloc[0].to_numpy()

    active_indices = [i for i in stiffener_indices if areas[i] > 0]

    # Start with a dictionary of all active elements
    hsb_elements = {i: {'b': widths[i], 't': thicknesses[i], 'area': areas[i], 'type': element_types[i]} for i in active_indices}

    # Handle the special combination of element 11 (idx 10) and 12 (idx 11)
    if 10 in hsb_elements and 11 in hsb_elements:
        combined_b = hsb_elements[10]['b'] + hsb_elements[11]['b']
        t = hsb_elements[11]['t'] # Use thickness from element 12
        # Update element 12's properties
        hsb_elements[11]['b'] = combined_b
        hsb_elements[11]['area'] = combined_b * t
        # Remove element 11 as it's now part of 12
        del hsb_elements[10]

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

        if type == 1: a_eff = (b+t) - 0.5*(t+r/2)
        elif type == 2: a_eff = (b+t) - t/2*(1-0.2*r**2/(t**2))
        elif type == 3: a_eff = (b+t/2) - t/2*(0.25-0.2*r**2/t**2)
        elif type == 4: a_eff = (b+t) - t/2*(1.5-0.2*r**2/t**2)
        elif type == 5: a_eff = (b+t)-(t+r/2)
        elif type == 6: a_eff = (b+t)-t*(1-0.2*r**2/t**2)
        elif type == 7: a_eff = (b+t)-t*(1.5-0.2*r**2/t**2)
        else: a_eff = b

        Ki = Ki_coeffs.get(i, 3.6) # Default to 3.6 if not found
        xi = (a_eff / t) * np.sqrt(Fty_stiffener / (Ki * E_stiffener))

        if 0.001 <= xi <= 1.095: yi = 1.4 - 0.628 * xi
        elif 1.095 < xi <= 1.633: yi = 0.78 / xi
        elif xi > 1.633: yi = 0.69 / xi**0.75
        else: yi = 0

        stresses[i] = yi * Fty_stiffener

    total_area = sum(elem['area'] for elem in hsb_elements.values())
    if total_area > 0:
        weighted_stress = sum(stresses[i] * hsb_elements[i]['area'] for i in hsb_elements)
        Fcs = weighted_stress / total_area
    else:
        Fcs = 0

    print(f"Crippling Allowable for the Stiffener Fcs = {Fcs:.2f} MPa")

else: # Bruhn Method
    def calculate_crippling_stress(b, t, E, Fcy, C):
        """
        Calculates the crippling stress for a single plate element.
        """
        if b < t:
            b, t = t, b  # Ensure b is the larger dimension
        if b == 0 or t == 0:
            return 0
        return C * Fcy**0.6 * E**0.4 / (b / t)**0.8

    active_stiffener_indices = [i for i in stiffener_indices if areas[i] > 0]

    crippling_elements = {}
    for i in active_stiffener_indices:
        if i not in [10, 11]:
            crippling_elements[i] = {'b': widths[i], 't': thicknesses[i], 'area': areas[i]}

    if 10 in active_stiffener_indices and 11 in active_stiffener_indices:
        crippling_elements['web'] = {
            'b': thicknesses[10] + thicknesses[11],
            't': widths[10],
            'area': areas[10] + areas[11]
        }
    elif 10 in active_stiffener_indices:
        crippling_elements[10] = {'b': widths[10], 't': thicknesses[10], 'area': areas[10]}
    elif 11 in active_stiffener_indices:
        crippling_elements[11] = {'b': widths[11], 't': thicknesses[11], 'area': areas[11]}

    edge_supporters = { 6: [8], 7: [9], 8: [6, 'web'], 9: [7, 'web'], 'web': [8, 9, 12, 13], 12: ['web', 14], 13: ['web', 15], 14: [12], 15: [13] }

    def get_C_coefficients(crippling_elements, edge_supporters):
        C_coefficients = {}
        for i in crippling_elements:
            supported_edges = [supporter for supporter in edge_supporters.get(i, []) if supporter in crippling_elements]
            if len(supported_edges) == 1:
                C_coefficients[i] = 0.566
            else:
                C_coefficients[i] = 1.425
        return C_coefficients

    C_coefficients = get_C_coefficients(crippling_elements, edge_supporters)
    crippling_stresses = {i: calculate_crippling_stress(crippling_elements[i]['b'], crippling_elements[i]['t'], E_stiffener, Fcy_stiffener, C_coefficients[i]) for i in crippling_elements}

    total_area_stiffener = np.sum([crippling_elements[i]['area'] for i in crippling_elements])
    if total_area_stiffener > 0:
        weighted_crippling_stress = np.sum([crippling_stresses[i] * crippling_elements[i]['area'] for i in crippling_elements])
        Fcs = weighted_crippling_stress / total_area_stiffener
    else:
        Fcs = 0

    print("\n--- BRUHN CRIPPLING RESULTS ---")
    print(f"Crippling Allowable for the Stiffener Fcs = {Fcs:.2f} MPa")


#---------------------------------------------------
# CROSS SECTION PLOT
#---------------------------------------------------
plt.figure(figsize=(10,5))

for i in range(N):
    x0 = x_centroids[i] - widths[i]/2
    y0 = y_centroids[i] - thicknesses[i]/2
    # Color code: skin elements in blue, stiffener in red
    color = 'blue' if i in skin_indices else 'red'
    rect = plt.Rectangle((x0, y0), widths[i], thicknesses[i], fill=None, edgecolor=color)
    plt.gca().add_patch(rect)

# Centroid
plt.scatter(x_c, y_c, color='green', marker='+', s=120, label='Centroid')

# Legend
from matplotlib.patches import Patch
legend_elements = [Patch(facecolor='blue', edgecolor='blue', label='Skin'),
                   Patch(facecolor='red', edgecolor='red', label='Stiffener'),
                   plt.Line2D([0], [0], marker='+', color='w', markerfacecolor='green', markersize=10, label='Centroid')]
plt.legend(handles=legend_elements)

plt.title("Cross Section Layout")
plt.xlabel("X [mm]")
plt.ylabel("Y [mm]")

plt.grid(True)

plt.xlim(-100,100)        # X ekseni 0–200 mm
plt.ylim(0,50)     # Y ekseninde negatif değer yok

plt.show()
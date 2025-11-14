import pandas as pd
import numpy as np
import matplotlib.pyplot as plt



# Dosya adı
filename = "CS_properties.txt"

# CS Başlıklı dosyayı oku
df = pd.read_csv(filename, sep=r'\s+')

# Kullanmak istediğin CS numarası
cs_no = 1

# İlgili CS satırını seç
df_cs = df.loc[df['CS#'] == cs_no]

#  sütunlarını ayır
widths = df_cs[[f"b{i}" for i in range(1, 17)]].iloc[0].to_numpy()
thicknesses = df_cs[[f"t{i}" for i in range(1, 17)]].iloc[0].to_numpy()

a = df_cs["a"].iloc[0]
b0 = df_cs["b0"].iloc[0]
R = df_cs["R"].iloc[0]
t0 = df_cs["t0"].iloc[0]



print("Widths  (b): ", widths)
print("Thickness (t): ", thicknesses)
print(a, b0, R, t0)




# Stiffener element indices
stiffener_indices = list(range(6, 16))
skin_indices = list(range(0, 6))

# Dosya adı CS
df_mat = pd.read_csv("Material_Properties.txt", sep=r'\s+')

# Malzeme numarasıyla seçim
skin_material_no = 2
stiffener_material_no = 1

# Skin material properties
skin_props = df_mat.loc[df_mat['No'] == skin_material_no].squeeze()
material_name_skin = skin_props['Material']
E_skin = skin_props['E[MPa]']
Fcy_skin = skin_props['Fcy[MPa]']
Ftu_skin = skin_props['Ftu[MPa]']
density_skin = skin_props['ρ[kg/m3]']
nu_skin = skin_props['ν[-]']

# Stiffener material properties
stiffener_props = df_mat.loc[df_mat['No'] == stiffener_material_no].squeeze()
material_name_stiffener = stiffener_props['Material']
E_stiffener = stiffener_props['E[MPa]']
Fcy_stiffener = stiffener_props['Fcy[MPa]']
Ftu_stiffener = stiffener_props['Ftu[MPa]']
density_stiffener = stiffener_props['ρ[kg/m3]']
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
# CURVED SHELL BUCKLING
#---------------------------------------------------
def calculate_buckling_stress(K, E, t, b, nu):
    """
    Calculates the buckling stress.
    """
    return K * np.pi**2 * E / (12 * (1 - nu**2)) * (t / b)**2

def get_Kc(Z):
    """
    Approximates the compression buckling coefficient Kc.
    """
    if Z <= 10:
        return 4.0
    else:
        return 0.9 * Z**0.6

def get_Ks(Z):
    """
    Approximates the shear buckling coefficient Ks.
    """
    if Z <= 10:
        return 5.34
    else:
        return 4.5 * Z**0.5

Z = b0**2 / (R * t0) * (1 - nu_skin**2)**0.5
Kc = get_Kc(Z)
Ks = get_Ks(Z)
Fcr_comp = calculate_buckling_stress(Kc, E_skin, t0, b0, nu_skin)
Fcr_shear = calculate_buckling_stress(Ks, E_skin, t0, b0, nu_skin)

print("\n--- CURVED SHELL BUCKLING RESULTS ---")
print(f"Compression Buckling Allowable Fcr = {Fcr_comp:.2f} MPa")
print(f"Shear Buckling Allowable Fcr = {Fcr_shear:.2f} MPa")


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
def calculate_crippling_stress(b, t, E, Fcy, C):
    """
    Calculates the crippling stress for a single plate element.
    """
    if b < t:
        b, t = t, b  # Ensure b is the larger dimension
    if b == 0 or t == 0:
        return 0
    return C * Fcy**0.6 * E**0.4 / (b / t)**0.8

# Identify active elements
active_stiffener_indices = [i for i in stiffener_indices if areas[i] > 0]

# Combine web elements 10 and 11 for crippling analysis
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


edge_supporters = {
    6: [8],
    7: [9],
    8: [6, 'web'],
    9: [7, 'web'],
    'web': [8, 9, 12, 13],
    12: ['web', 14],
    13: ['web', 15],
    14: [12],
    15: [13]
}

def get_C_coefficients(crippling_elements, edge_supporters):
    """
    Determines the 'C' coefficient for each stiffener element.
    """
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

# Calculate overall crippling allowable
total_area_stiffener = np.sum([crippling_elements[i]['area'] for i in crippling_elements])
if total_area_stiffener > 0:
    weighted_crippling_stress = np.sum([crippling_stresses[i] * crippling_elements[i]['area'] for i in crippling_elements])
    Fcs = weighted_crippling_stress / total_area_stiffener
else:
    Fcs = 0

print("\n--- CRIPPLING RESULTS ---")
print(f"Crippling Allowable for the Stiffener Fcs = {Fcs:.2f} MPa")


#---------------------------------------------------
# CROSS SECTION PLOT
#---------------------------------------------------
plt.figure(figsize=(10,5))

for i in range(N):
    x0 = x_centroids[i] - widths[i]/2
    y0 = y_centroids[i] - thicknesses[i]/2
    rect = plt.Rectangle((x0, y0), widths[i], thicknesses[i], fill=None, edgecolor='b')
    plt.gca().add_patch(rect)

# Centroid
plt.scatter(x_c, y_c, color='r', marker='+', s=120, label='Centroid')

plt.title("Cross Section Layout")
plt.xlabel("X [mm]")
plt.ylabel("Y [mm]")

plt.grid(True)
plt.legend()

plt.xlim(-100,100)        # X ekseni 0–200 mm
plt.ylim(0,50)     # Y ekseninde negatif değer yok

plt.show()

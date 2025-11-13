import pandas as pd

import numpy as np
import matplotlib.pyplot as plt

# Dosya adı
filename = "CS_properties.txt"

# Material Properties for Al 7075-T6
E = 71700  # Young's Modulus (MPa)
Fcy = 503  # Compressive Yield Strength (MPa)

# Stiffener element indices
stiffener_indices = list(range(6, 16))
skin_indices = list(range(0, 6))

# Başlıklı dosyayı oku (sütun isimleri: b1 t1 b2 t2 ...)
df = pd.read_csv(filename, sep=r'\s+')

# b sütunlarını ve t sütunlarını ayır
widths = df.filter(regex=r"^b").values.flatten()
thicknesses = df.filter(regex=r"^t").values.flatten()

print("Widths  (b): ", widths)
print("Thickness (t): ", thicknesses)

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
def calculate_crippling_stress(b, t, E, Fcy, C):
    """
    Calculates the crippling stress for a single plate element.
    """
    if b < t:
        b, t = t, b  # Ensure b is the larger dimension
    if b == 0 or t == 0:
        return 0
    return C * (E * Fcy)**0.5 * (t / b)**0.75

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


def get_element_connectivity(element_indices, all_element_indices, x_centroids, y_centroids, widths, thicknesses):
    """
    Analyzes the geometry to determine element connectivity.
    """
    connectivity = {i: [] for i in element_indices}
    element_boxes = {}
    tolerance = 1e-6

    for i in all_element_indices:
        x_min = x_centroids[i] - widths[i] / 2
        x_max = x_centroids[i] + widths[i] / 2
        y_min = y_centroids[i] - thicknesses[i] / 2
        y_max = y_centroids[i] + thicknesses[i] / 2
        element_boxes[i] = {'x_min': x_min, 'x_max': x_max, 'y_min': y_min, 'y_max': y_max}

    for i in element_indices:
        for j in all_element_indices:
            if i == j:
                continue

            box1 = element_boxes[i]
            box2 = element_boxes[j]

            y_overlap = max(0, min(box1['y_max'], box2['y_max']) - max(box1['y_min'], box2['y_min']))
            if y_overlap > tolerance:
                if abs(box1['x_max'] - box2['x_min']) < tolerance or abs(box1['x_min'] - box2['x_max']) < tolerance:
                    connectivity[i].append(j)

            x_overlap = max(0, min(box1['x_max'], box2['x_max']) - max(box1['x_min'], box2['x_min']))
            if x_overlap > tolerance:
                if abs(box1['y_max'] - box2['y_min']) < tolerance or abs(box1['y_min'] - box2['y_max']) < tolerance:
                    connectivity[i].append(j)
    return connectivity

def get_C_coefficients(crippling_elements, connectivity):
    """
    Determines the 'C' coefficient for each stiffener element.
    """
    C_coefficients = {}
    for i in crippling_elements:
        if i == 'web':
            connections = connectivity[10] + connectivity[11]
            connections = list(set(connections) - {10, 11})
        else:
            connections = connectivity.get(i, [])

        if len(connections) == 1:
            C_coefficients[i] = 0.566
        else:
            C_coefficients[i] = 1.425
    return C_coefficients

all_active_indices = [i for i in range(len(widths)) if areas[i] > 0]
connectivity = get_element_connectivity(active_stiffener_indices, all_active_indices, x_centroids, y_centroids, widths, thicknesses)
C_coefficients = get_C_coefficients(crippling_elements, connectivity)
crippling_stresses = {i: calculate_crippling_stress(crippling_elements[i]['b'], crippling_elements[i]['t'], E, Fcy, C_coefficients[i]) for i in crippling_elements}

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
plt.scatter(x_c, y_c, color='r', marker='x', s=120, label='Centroid')

plt.title("Cross Section Layout")
plt.xlabel("X [mm]")
plt.ylabel("Y [mm]")

plt.grid(True)
plt.legend()

plt.xlim(-100,100)        # X ekseni 0–200 mm
plt.ylim(0,50)     # Y ekseninde negatif değer yok

plt.show()

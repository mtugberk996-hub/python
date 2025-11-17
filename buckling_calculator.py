import pandas as pd
import numpy as np
from scipy.interpolate import interp1d

# --- 1. Input Data and Material Properties ---

# Initial geometric parameters (in mm)
skin_a = 200.0  # Length
skin_b = 50.0   # Width
skin_R = 500.0  # Radius
skin_ts = 1.5   # Thickness

# Material properties for Al2024T3
E = 72723.0     # Young's Modulus [MPa]
ve = 0.33       # Poisson's Ratio [-]
Fty = 235.0     # Tensile Yield Strength [MPa]
Fcy = 255.0     # Compressive Yield Strength [MPa]
Ftu = 430.0     # Tensile Ultimate Strength [MPa]
e_max = 15.0    # Maximum Elongation [%]

# --- 2. Calculation Parameters ---
ITERATION_TOLERANCE = 0.1 # [MPa]

# --- 3. Data Loading ---
# Load the digitized data for Shear Buckling Coefficient (Ks)
ks_data = {
    1.0: pd.read_csv('ks_ab_1.csv'),
    1.5: pd.read_csv('ks_ab_1.5.csv'),
    2.0: pd.read_csv('ks_ab_2.csv'),
    3.0: pd.read_csv('ks_ab_3.csv'),
    np.inf: pd.read_csv('ks_ab_inf.csv')
}

# Load the digitized data for Compressive Buckling Coefficient (Kc)
kc_data = {
    500: pd.read_csv('kc_rts_500.csv'),
    700: pd.read_csv('kc_rts_700.csv'),
    1000: pd.read_csv('kc_rts_1000.csv'),
    2000: pd.read_csv('kc_rts_2000.csv'),
    3000: pd.read_csv('kc_rts_3000.csv')
}

# --- 4. Plasticity Functions ---

def calculate_ramberg_osgood_n(e_max_pct, ftu, yield_stress, young_mod_e):
    """Calculates the Ramberg-Osgood exponent 'n'."""
    e_us = 100 * (e_max_pct / 100 - ftu / young_mod_e)
    # Per user instruction, the 0.2% offset is multiplied by 100
    n = np.log(e_us / 0.2) / np.log(ftu / yield_stress)
    return n

def calculate_secant_modulus(f_plastic, n_exp, young_mod_e, yield_stress):
    """Calculates the secant modulus 'Es'."""
    # If stress is below yield, the material is elastic. Es = E.
    if f_plastic <= yield_stress:
        return young_mod_e

    # Ramberg-Osgood plasticity correction for stresses above yield
    denominator = 1 + 0.002 * (young_mod_e / yield_stress) / ((f_plastic / yield_stress)**(n_exp - 1))
    Es = young_mod_e / denominator
    return Es

# --- 5. Iterative Solvers ---
def find_shear_plastic_allowable(f_elastic_shear, n_exp, young_mod_e, fty_val, tolerance):
    """
    Iteratively solves for the shear plastic buckling allowable.
    """
    f_plastic_assumed_shear = f_elastic_shear

    for i in range(1, 101):
        Es = calculate_secant_modulus(f_plastic_assumed_shear, n_exp, young_mod_e, fty_val)
        eta = Es / young_mod_e
        f_plastic_calculated = f_elastic_shear * eta

        if abs(f_plastic_calculated - f_plastic_assumed_shear) < tolerance:
            return f_plastic_calculated

        f_plastic_assumed_shear = (f_plastic_assumed_shear + f_plastic_calculated) / 2

    return f_plastic_assumed_shear

def find_compression_plastic_allowable(f_elastic_comp, n_exp, young_mod_e, fcy_val, tolerance):
    """
    Iteratively solves for the compression plastic buckling allowable.
    """
    f_plastic_assumed_comp = f_elastic_comp

    for i in range(1, 101):
        Es = calculate_secant_modulus(f_plastic_assumed_comp, n_exp, young_mod_e, fcy_val)
        eta = Es / young_mod_e
        f_plastic_calculated = f_elastic_comp * eta

        if abs(f_plastic_calculated - f_plastic_assumed_comp) < tolerance:
            return f_plastic_calculated

        f_plastic_assumed_comp = (f_plastic_assumed_comp + f_plastic_calculated) / 2

    return f_plastic_assumed_comp

# --- 6. Interpolation Functions ---

def get_ks(z_val, ab_ratio, ks_data_dict):
    """
    Calculates the shear buckling coefficient (Ks) for a given Z value and a/b ratio
    by performing a 2D interpolation on the provided digitized curve data.
    """
    # Get the available a/b ratios from the data
    ab_ratios = sorted(ks_data_dict.keys())

    # Handle cases for a/b ratio
    if ab_ratio in ab_ratios:
        # Direct match: 1D interpolation on the specific curve
        curve_data = ks_data_dict[ab_ratio]
        interp_func = interp1d(curve_data['Zb'], curve_data['Ks'], bounds_error=False, fill_value="extrapolate")
        return interp_func(z_val)

    # Find the bounding a/b ratios for interpolation
    if ab_ratio > max(ab_ratios):
         # If a/b is very large, use the infinity curve
        lower_ab = np.inf
        upper_ab = np.inf
    else:
        lower_ab = max([r for r in ab_ratios if r <= ab_ratio])
        upper_ab = min([r for r in ab_ratios if r >= ab_ratio])


    # 1D interpolation on the lower and upper bounding curves
    lower_curve_data = ks_data_dict[lower_ab]
    upper_curve_data = ks_data_dict[upper_ab]

    interp_lower = interp1d(lower_curve_data['Zb'], lower_curve_data['Ks'], bounds_error=False, fill_value="extrapolate")
    ks_lower = interp_lower(z_val)

    interp_upper = interp1d(upper_curve_data['Zb'], upper_curve_data['Ks'], bounds_error=False, fill_value="extrapolate")
    ks_upper = interp_upper(z_val)

    # 2D interpolation: Linear interpolation between the two Ks values
    # Weighting factor for the interpolation
    weight = (ab_ratio - lower_ab) / (upper_ab - lower_ab)

    ks_final = ks_lower + weight * (ks_upper - ks_lower)
    return ks_final

def get_kc(z_val, rts_ratio, kc_data_dict):
    """
    Calculates the compressive buckling coefficient (Kc) for a given Z value and R/ts ratio
    by performing a 2D interpolation on the provided digitized curve data.
    """
    # Get the available R/ts ratios from the data
    rts_ratios = sorted(kc_data_dict.keys())

    # Handle cases for R/ts ratio
    if rts_ratio in rts_ratios:
        # Direct match: 1D interpolation on the specific curve
        curve_data = kc_data_dict[rts_ratio]
        interp_func = interp1d(curve_data['Z'], curve_data['kc'], bounds_error=False, fill_value="extrapolate")
        return interp_func(z_val)

    # Find the bounding R/ts ratios for interpolation
    if rts_ratio < min(rts_ratios):
         # If R/ts is smaller than the smallest, extrapolate from the two lowest curves
        lower_rts = rts_ratios[0]
        upper_rts = rts_ratios[1]
    elif rts_ratio > max(rts_ratios):
        # If R/ts is larger than the largest, extrapolate from the two highest curves
        lower_rts = rts_ratios[-2]
        upper_rts = rts_ratios[-1]
    else:
        lower_rts = max([r for r in rts_ratios if r <= rts_ratio])
        upper_rts = min([r for r in rts_ratios if r >= rts_ratio])

    # 1D interpolation on the lower and upper bounding curves
    lower_curve_data = kc_data_dict[lower_rts]
    upper_curve_data = kc_data_dict[upper_rts]

    interp_lower = interp1d(lower_curve_data['Z'], lower_curve_data['kc'], bounds_error=False, fill_value="extrapolate")
    kc_lower = interp_lower(z_val)

    interp_upper = interp1d(upper_curve_data['Z'], upper_curve_data['kc'], bounds_error=False, fill_value="extrapolate")
    kc_upper = interp_upper(z_val)

    # 2D interpolation: Linear interpolation between the two Kc values
    weight = (rts_ratio - lower_rts) / (upper_rts - lower_rts)

    kc_final = kc_lower + weight * (kc_upper - kc_lower)
    return kc_final

# --- 7. Main Calculation Logic ---

# Calculate geometric ratios
ab_ratio = skin_a / skin_b
rts_ratio = skin_R / skin_ts

# Calculate the curvature parameter Z
Z = (skin_b**2) / (skin_R * skin_ts) * np.sqrt(1 - ve**2)

# Get the buckling coefficients using the interpolation functions
Ks = get_ks(Z, ab_ratio, ks_data)
Kc = get_kc(Z, rts_ratio, kc_data)

# Calculate the final buckling stresses
pi = np.pi
ts_b_ratio_sq = (skin_ts / skin_b)**2
common_factor = pi**2 * E / (12 * (1 - ve**2))

Fs_cr_elastic = Ks * common_factor * ts_b_ratio_sq
Fc_cr_elastic = Kc * common_factor * ts_b_ratio_sq

# Calculate plasticity parameters and solve for plastic allowables
n_tensile = calculate_ramberg_osgood_n(e_max, Ftu, Fty, E)
n_compressive = calculate_ramberg_osgood_n(e_max, Ftu, Fcy, E)
Fs_cr_plastic = find_shear_plastic_allowable(Fs_cr_elastic, n_tensile, E, Fty, ITERATION_TOLERANCE)
Fc_cr_plastic = find_compression_plastic_allowable(Fc_cr_elastic, n_compressive, E, Fcy, ITERATION_TOLERANCE)


# --- 8. Output Results ---
print("\n--- Curved Shell Buckling Analysis Results ---")
print("\nInputs:")
print(f"  Skin Length (a):      {skin_a:.2f} mm")
print(f"  Skin Width (b):       {skin_b:.2f} mm")
print(f"  Skin Radius (R):      {skin_R:.2f} mm")
print(f"  Skin Thickness (ts):  {skin_ts:.2f} mm")
print(f"  Young's Modulus (E):  {E:.0f} MPa")
print(f"  Poisson's Ratio (ve): {ve:.2f}")

print("\nCalculated Geometric Parameters:")
print(f"  a/b Ratio:            {ab_ratio:.3f}")
print(f"  R/ts Ratio:           {rts_ratio:.3f}")
print(f"  Curvature Param (Z):  {Z:.3f}")

print("\nPlasticity Parameters:")
print(f"  Ramberg-Osgood (n) Tensile:   {n_tensile:.3f}")
print(f"  Ramberg-Osgood (n) Compressive: {n_compressive:.3f}")


print("\nInterpolated Buckling Coefficients:")
print(f"  Shear (Ks):           {Ks:.3f}")
print(f"  Compression (Kc):     {Kc:.3f}")

print("\n--- Allowable Stresses ---")
print("\nElastic Buckling Allowables:")
print(f"  Shear Stress (Fs_cr):       {Fs_cr_elastic:.2f} MPa")
print(f"  Compressive Stress (Fc_cr): {Fc_cr_elastic:.2f} MPa")

print("\nPlastic Buckling Allowables (with reduction):")
print(f"  Shear Stress (Fs_cr):       {Fs_cr_plastic:.2f} MPa")
print(f"  Compressive Stress (Fc_cr): {Fc_cr_plastic:.2f} MPa")
print("-------------------------------------------------")

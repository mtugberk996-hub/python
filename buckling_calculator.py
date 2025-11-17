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
E = 72723.0  # Young's Modulus [MPa]
ve = 0.33    # Poisson's Ratio [-]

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

print("Successfully loaded all data and parameters.")

# --- 2. Interpolation Functions ---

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

# --- 3. Main Calculation Logic ---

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

Fs_cr = Ks * common_factor * ts_b_ratio_sq
Fc_cr = Kc * common_factor * ts_b_ratio_sq

# --- 4. Output Results ---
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

print("\nInterpolated Buckling Coefficients:")
print(f"  Shear (Ks):           {Ks:.3f}")
print(f"  Compression (Kc):     {Kc:.3f}")

print("\nElastic Buckling Allowables:")
print(f"  Shear Stress (Fs_cr):       {Fs_cr:.2f} MPa")
print(f"  Compressive Stress (Fc_cr): {Fc_cr:.2f} MPa")
print("-------------------------------------------------")

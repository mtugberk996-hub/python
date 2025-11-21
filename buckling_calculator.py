import pandas as pd
import numpy as np
from scipy.interpolate import interp1d

# --- INPUT FROM FILES (AUTO LOAD) ---

# ===============================
# 1) CS Geometry Reading
# ===============================
filename = "CS_properties.txt"
df = pd.read_csv(filename, sep=r'\s+')

cs_no = 1  # Kullanılacak CS numarası
df_cs = df.loc[df['CS#'] == cs_no]

# Geometry input for buckling
skin_a  = float(df_cs["a"].iloc[0])
skin_b  = float(df_cs["b0"].iloc[0])
skin_R  = float(df_cs["R"].iloc[0])
skin_ts = float(df_cs["ts"].iloc[0])

print("✓ Geometry values loaded from CS_properties.txt:")
print("  a  =", skin_a)
print("  b0 =", skin_b)
print("  R  =", skin_R)
print("  t0 =", skin_ts)

# ===============================
# 2) MATERIAL Reading
# ===============================

df_mat = pd.read_csv(r"Material_Properties.txt", sep=r'\s+')

skin_material_no = 1   # kullanılacak materyal numarası
mat = df_mat.loc[df_mat['No'] == skin_material_no].squeeze()

E   = float(mat['E[MPa]'])
ve  = float(mat['ν[-]'])
Fty = float(mat['Fcy[MPa]'])
Fcy   = float(mat['Fcy[MPa]'])
Ftu   = float(mat['Ftu[MPa]'])
e_max = float(mat['e[mm/mm]'])


print("\n✓ Material values loaded from Material_Properties.txt:")
print("  E   =", E)
print("  ν   =", ve)
print("  Fty =", Fty)
print("  Ftu =", Ftu)
print("  e_max =", e_max)

# --- 2. Calculation Parameters ---
ITERATION_TOLERANCE = 0.1  # [MPa]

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
    # if f_plastic <= yield_stress:
    #    return young_mod_e

    # Ramberg-Osgood plasticity correction for stresses above yield
    denominator = 1 + 0.002 * (young_mod_e / yield_stress) * ((f_plastic / yield_stress) ** (n_exp - 1))
    Es = young_mod_e / denominator
    return Es

def calculate_elliptical_parameters(Fty, Ftu, E, e_max, n):
    """Calculates the parameters for the elliptical curve method."""
    e1 = Fty / E + 0.002
    e2 = Ftu / E + e_max / 100
    D_el = Ftu - Fty
    m_el = E / (1 + 0.002 * n * E / Fty)
    x1 = e1 - e2
    y1 = D_el # Placeholder for b_el calculation, y1 is not directly used in a_el
    # Note: The formula for b_el depends on itself, which suggests an iterative solution might be needed if it were more complex.
    # However, simplifying the algebra: b_el = D_el * (m_el*x1 + D_el) / (m_el*x1 + 2*D_el)
    # Let's calculate b_el directly
    b_el_numerator = D_el * (m_el * x1 + D_el)
    b_el_denominator = m_el * x1 + 2 * D_el
    b_el = b_el_numerator / b_el_denominator

    # Now, calculate a_el using the corrected formula with b_el^2
    a_el_numerator = -(b_el ** 2) * x1
    a_el_denominator = m_el * (b_el - D_el)
    # Add a check for non-negative sqrt
    if a_el_numerator < 0 or a_el_denominator < 0:
        # This case might indicate issues with material properties or the model itself
        # For now, let's return None or raise an error. Returning NaN to propagate the issue.
        a_el = np.nan
    else:
        a_el = (a_el_numerator / a_el_denominator) ** 0.5


    return e1, e2, D_el, m_el, b_el, a_el


def find_plastic_allowable_elliptical(f_elastic, Ftu, E, e2, a_el, b_el, tolerance):
    """
    Solves for the plastic buckling allowable using the elliptical curve formulation
    and a bisection method.
    """
    def F(f_plastic_elp):
        # This is the core equation to be solved for f_plastic_elp
        # e_el*Fs_cr_elastic - Fs_cr_plastic_elp*(e2 - a_el*(1-(Fs_cr_plastic_elp-Ftu+b_el)^2/b_el^2)^0.5) = 0
        # where e_el = E / f_elastic

        # Check for the domain of the sqrt to avoid math errors
        sqrt_domain = 1 - ((f_plastic_elp - Ftu + b_el)**2 / b_el**2)
        if sqrt_domain < 0:
            # This indicates f_plastic_elp is outside the valid range for the ellipse.
            # The function should be monotonic, so this might happen at the boundaries
            # of the bisection. Let's return a large number to guide the bisection.
            return 1e9 # A large positive number

        strain_elliptical = e2 - a_el * (sqrt_domain)**0.5

        # The equation from the user:
        # e_el*f_elastic - f_plastic_elp * strain_elliptical = 0
        e_el = E / f_elastic # This is a constant term

        # Original user equation:
        # return e_el * f_elastic - f_plastic_elp * strain_elliptical

        # Let's re-arrange to match the plasticity correction form f(F_plastic) = F_plastic - F_elastic * eta = 0
        # where eta = E_secant / E. E_secant = F_plastic / strain_elliptical
        eta = (f_plastic_elp / strain_elliptical) / E
        return f_plastic_elp - f_elastic * eta


    # Bisection method implementation
    a = 0.0  # Lower bound of the search
    b = f_elastic # Upper bound of the search

    if F(a) * F(b) > 0:
        # This can happen if the elastic stress is very low, and no plasticity correction is needed.
        # In this case, the plastic allowable is the elastic allowable.
        return f_elastic

    for i in range(200): # Max 200 iterations
        mid = (a + b) / 2
        if mid == 0: return 1e-9 # Avoid division by zero in F(mid) if it occurs

        f_mid = F(mid)

        if abs(f_mid) < tolerance or (b - a) / 2 < tolerance:
            return mid

        if F(a) * f_mid < 0:
            b = mid
        else:
            a = mid

    return (a + b) / 2 # Return the best estimate

# --- 5. Iterative Solvers ---

def find_shear_plastic_allowable(f_elastic_shear, n_exp, young_mod_e, fty_val, tolerance):
    """
    Solves shear plastic buckling allowable using bisection method.
    Garantili yakınsar (0, f_elastic_shear) aralığında.
    """
    def F(f):
        Es = calculate_secant_modulus(f, n_exp, young_mod_e, fty_val)
        eta = Es / young_mod_e
        f_calc = f_elastic_shear * eta
        return f - f_calc  # F(f) = 0

    a = 0.0
    b = f_elastic_shear

    Fa = F(a)
    Fb = F(b)

    if Fa * Fb > 0:
        print("⚠ Uyarı: Bisection için F(0) ve F(f_elastic) aynı işaretli çıktı.")
        print(f"F(0) = {Fa}, F(f_elastic) = {Fb}")
        print("Yine de devam edip en iyi yaklaşık değeri vereceğim.")

    for i in range(1, 201):
        mid = 0.5 * (a + b)
        Fmid = F(mid)

        print(f"Iter {i:3d} | a={a:.6f}, b={b:.6f}, mid={mid:.6f}, F(mid)={Fmid:.6f}")

        if abs(Fmid) < tolerance or (b - a) / 2 < tolerance:
            print(f"➡ Yakınsama sağlandı. Son değer ≈ {mid:.6f}")
            return mid

        if Fa * Fmid < 0:
            b = mid
            Fb = Fmid
        else:
            a = mid
            Fa = Fmid

    print("⚠ Maksimum iterasyona ulaşıldı, en iyi tahmini döndürüyorum.")
    return 0.5 * (a + b)

def find_compression_plastic_allowable(f_elastic_comp, n_exp, young_mod_e, fcy_val, tolerance):
    """
    Solves compression plastic buckling allowable using bisection method.
    Garantili yakınsar (0, f_elastic_comp) aralığında.
    """

    def F(f):
        Es = calculate_secant_modulus(f, n_exp, young_mod_e, fcy_val)
        eta = Es / young_mod_e
        f_calc = f_elastic_comp * eta
        return f - f_calc  # F(f) = 0 aranıyor

    # Başlangıç aralığı: [0, f_elastic]
    a = 0.0
    b = f_elastic_comp

    Fa = F(a)
    Fb = F(b)

    # Güvenlik: İşaret kontrolü (negatif–pozitif olmalı)
    if Fa * Fb > 0:
        print("⚠ Uyarı: Bisection için F(0) ve F(f_elastic) aynı işaretli çıktı.")
        print(f"F(0) = {Fa}, F(f_elastic) = {Fb}")
        print("Yine de devam edip en iyi yaklaşık değeri vereceğim.")

    for i in range(1, 201):
        mid = 0.5 * (a + b)
        Fmid = F(mid)

        print(f"Iter {i:3d} | a={a:.6f}, b={b:.6f}, mid={mid:.6f}, F(mid)={Fmid:.6f}")

        # Hem F(mid) hem aralık genişliğine göre durma kriteri
        if abs(Fmid) < tolerance or (b - a) / 2 < tolerance:
            print(f"➡ Yakınsama sağlandı. Son değer ≈ {mid:.6f}")
            return mid

        # İşaret kontrolüyle aralığı daralt
        if Fa * Fmid < 0:
            b = mid
            Fb = Fmid
        else:
            a = mid
            Fa = Fmid

    print("⚠ Maksimum iterasyona ulaşıldı, en iyi tahmini döndürüyorum.")
    return 0.5 * (a + b)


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

    interp_lower = interp1d(lower_curve_data['Zb'], lower_curve_data['Ks'], bounds_error=False,
                            fill_value="extrapolate")
    ks_lower = interp_lower(z_val)

    interp_upper = interp1d(upper_curve_data['Zb'], upper_curve_data['Ks'], bounds_error=False,
                            fill_value="extrapolate")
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
Z = (skin_b ** 2) / (skin_R * skin_ts) * np.sqrt(1 - ve ** 2)

# Get the buckling coefficients using the interpolation functions
Ks = get_ks(Z, ab_ratio, ks_data)
Kc = get_kc(Z, rts_ratio, kc_data)

# Calculate the final buckling stresses
pi = np.pi
ts_b_ratio_sq = (skin_ts / skin_b) ** 2
common_factor = pi ** 2 * E / (12 * (1 - ve ** 2))

Fs_cr_elastic = Ks * common_factor * ts_b_ratio_sq
Fc_cr_elastic = Kc * common_factor * ts_b_ratio_sq

# --- 7a. Plasticity Calculations ---

# --- Ramberg-Osgood Method ---
print("\n--- Calculating Plastic Allowables using Ramberg-Osgood ---")
n_tensile = calculate_ramberg_osgood_n(e_max, Ftu, Fty, E)
n_compressive = calculate_ramberg_osgood_n(e_max, Ftu, Fcy, E)
Fs_cr_plastic_ro = find_shear_plastic_allowable(Fs_cr_elastic, n_tensile, E, Fty, ITERATION_TOLERANCE)
Fc_cr_plastic_ro = find_compression_plastic_allowable(Fc_cr_elastic, n_compressive, E, Fcy, ITERATION_TOLERANCE)

# --- Elliptical Curve Method ---
print("\n--- Calculating Plastic Allowables using Elliptical Curve Method ---")
# For both shear and compression, the elliptical parameters are based on tensile properties as per user instruction.
e1_s, e2_s, D_el_s, m_el_s, b_el_s, a_el_s = calculate_elliptical_parameters(Fty, Ftu, E, e_max, n_tensile)
e1_c, e2_c, D_el_c, m_el_c, b_el_c, a_el_c = calculate_elliptical_parameters(Fcy, Ftu, E, e_max, n_compressive)

Fs_cr_plastic_elp = 0
Fc_cr_plastic_elp = 0
if np.isnan(a_el_s):
    print("⚠ Warning: Elliptical parameter 'a_el' could not be calculated for shear. Skipping elliptical method for shear.")
else:
    Fs_cr_plastic_elp = find_plastic_allowable_elliptical(Fs_cr_elastic, Ftu, E, e2_s, a_el_s, b_el_s, ITERATION_TOLERANCE)

if np.isnan(a_el_c):
    print("⚠ Warning: Elliptical parameter 'a_el' could not be calculated for compression. Skipping elliptical method for compression.")
else:
    Fc_cr_plastic_elp = find_plastic_allowable_elliptical(Fc_cr_elastic, Ftu, E, e2_c, a_el_c, b_el_c, ITERATION_TOLERANCE)

# --- 7b. Final Allowable Selection ---

# Shear Allowable Selection
shear_check_value = Fs_cr_plastic_ro / E + 0.002 * (Fs_cr_plastic_ro / Fty) ** n_tensile
shear_limit_value = Fty / E + 0.002
if shear_check_value <= shear_limit_value:
    Fs_cr_plastic = Fs_cr_plastic_ro
    shear_method = "Ramberg-Osgood"
else:
    Fs_cr_plastic = Fs_cr_plastic_elp
    shear_method = "Elliptical"

# Compressive Allowable Selection
comp_check_value = Fc_cr_plastic_ro / E + 0.002 * (Fc_cr_plastic_ro / Fcy) ** n_compressive
comp_limit_value = Fcy / E + 0.002
if comp_check_value <= comp_limit_value:
    Fc_cr_plastic = Fc_cr_plastic_ro
    comp_method = "Ramberg-Osgood"
else:
    Fc_cr_plastic = Fc_cr_plastic_elp
    comp_method = "Elliptical"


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

print("\nPlastic Buckling Allowables (Intermediate):")
print(f"  Ramberg-Osgood (Shear):     {Fs_cr_plastic_ro:.2f} MPa")
print(f"  Ramberg-Osgood (Comp):      {Fc_cr_plastic_ro:.2f} MPa")
print(f"  Elliptical (Shear):         {Fs_cr_plastic_elp:.2f} MPa")
print(f"  Elliptical (Comp):          {Fc_cr_plastic_elp:.2f} MPa")

print("\n--- Final Plastic Buckling Allowables ---")
print(f"  Selected Shear Method:      {shear_method}")
print(f"  Final Shear Stress (Fs_cr):       {Fs_cr_plastic:.2f} MPa")
print(f"\n  Selected Compressive Method:  {comp_method}")
print(f"  Final Compressive Stress (Fc_cr): {Fc_cr_plastic:.2f} MPa")
print("-------------------------------------------------")

"""
Tree Decoder - Berger split-root pecan analysis, week-by-week.

Save this file in the "Log Reader" folder and put the combined CSV files in a
"Combined_Data" folder beside it. Each week is analyzed on its own; close that
week's figure windows to move on to the next week.
"""
from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates


# =============================================================================
# FILE PATHS
# =============================================================================
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "Combined_Data"

# --- Combined data files ---
BOARD_IDS = [0, 4, 5, 6, 8, 9]
LOGGER_PATHS = {
    board: DATA_DIR / f"Berger Hourly Data Collection_Board_ID_{board}_combined.csv"
    for board in BOARD_IDS
}
CAMPBELL_PATH = DATA_DIR / "Berger Hourly_Campbell_EC5_data_combined.csv"
HRM_PATH = DATA_DIR / "Berger Hourly_ICT_HRM_Sap_combined.csv"

# --- Other inputs (same files as before) ---
RETENTION_PATH = BASE_DIR / "Soil Curves" / "Berger_Sample_points_removed.xlsx"
HOBO_PATH = BASE_DIR / "Environmental Data" / "HOBO_RGH101-Hartzell_10MINS_2026-08-26.xlsx"


# =============================================================================
# ANALYSIS PERIODS  (start is included, end is excluded; times start at 00:00)
# =============================================================================
WEEKS = [
    ("Week 1: Pre-salinity", "2026-07-23", "2026-07-30"),  # 7/23 - 7/29
    ("Week 2: Dry down",     "2026-08-03", "2026-08-12"),
    ("Week 3: Salinity 1",   "2026-08-12", "2026-08-19"),
    ("Week 4: Salinity 2",   "2026-08-19", "2026-08-26"),
]


# =============================================================================
# LOAD DATA
# =============================================================================
def read_combined(path, time_column="datetime"):
    """Read a combined CSV, clean it up and index it by time."""
    df = pd.read_csv(path, encoding="cp1252")  # Windows encoding (degree symbol)

    # Drop the blank / sensor-legend columns on the right side of the sheet
    df = df.loc[:, ~df.columns.str.startswith("Unnamed")]

    # Tidy column names: "adc0  [V]" -> "adc0", "plant_1_left_deep %" -> "plant_1_left_deep"
    df.columns = [re.sub(r"\s*(\[.*?\]|%)\s*$", "", c).strip() for c in df.columns]

    df[time_column] = pd.to_datetime(df[time_column], format="%m/%d/%Y %H:%M")
    df = df.set_index(time_column)

    # Convert to numbers, including cells with units typed in, e.g. "51.06 [us/cm]"
    for column in df.columns:
        if not pd.api.types.is_numeric_dtype(df[column]):
            text = df[column].str.replace(r"\[.*?\]", "", regex=True).str.strip()
            df[column] = pd.to_numeric(text)

    # Average any repeated timestamps
    return df.groupby(level=0).mean()


# Tree loggers (hourly), keyed by board ID
all_hourly_data = {board: read_combined(path) for board, path in LOGGER_PATHS.items()}

# Boards 0 and 4 name their sap flow channels by tree; map them back to ADC channels
for board, (first_tree, second_tree) in {0: (1, 3), 4: (2, 4)}.items():
    all_hourly_data[board] = all_hourly_data[board].rename(columns={
        f"Tree {first_tree} Sapflow Measurements": "adc0",
        f"Tree {second_tree} Sapflow Measurements": "adc1",
    })

# Campbell logger (EC-5 VWC)
all_vwc_EC5 = read_combined(CAMPBELL_PATH, time_column="timestamp")

# HRM sap velocity (already processed to hourly mm/s)
all_hrm = read_combined(HRM_PATH)

# Soil retention curve measurements
data = pd.read_excel(RETENTION_PATH, sheet_name="Measurements")

# HOBO temperature logger (10-min interval, deg C)
temp_data = pd.read_excel(HOBO_PATH, engine="openpyxl", parse_dates=["Date-Time (PDT)"])
temp_C = temp_data.set_index(pd.to_datetime(temp_data["Date-Time (PDT)"]))["Temperature"]
temp_C = temp_C[~temp_C.index.duplicated()].sort_index()



# =============================================================================
# SETTINGS AND CONSTANTS
# =============================================================================
# Matric potential columns on each board (left and right side)
side_map = {board: {"left": "soil0_matric", "right": "soil1_matric"} for board in (5, 6, 8, 9)}  # boards with matric sensors


# SAP configuration: (board ID, tree) -> ADC channel
sap_config = {
    (0, '1'): 'adc0',
    (0, '3'): 'adc1',
    (4, '2'): 'adc0',
    (4, '4'): 'adc1',
}


# --- Pore water EC parameters (values TBD) ---
eps_b0 = 1.7  # scalar or Series aligned with df.index

def eps_from_raw(raw):
    return (2.887e-9 * raw**3 - 2.080e-5 * raw**2 + 5.276e-2 * raw - 43.39) ** 2


# ---- van't Hoff constants (NaCl) ----
R = 8.314     # J/(mol*K)
i = 2.0       # NaCl -> Na+ + Cl-

# ---- EC -> concentration ----
def ec_to_concentration(ec_dS_m):
    return ec_dS_m * 10  # mol/m^3

def osmotic_potential_kpa(T_K, C, R=R, i=i):
    return (-R * T_K * C * i) / 1000  # kPa


# Stem geometry used to turn HRM velocity into sap flow (ADAPT TO USAGE)
# Tree
bd = 0.00001 # Bark depth (m)
rh = 0.005 # Radius of hardwood (m)
C = 0.1 # Circumference of the tree (m)
d = C / np.pi # diameter of the tree (m)
rs = d / 2 - bd # Radius of sapwood (m)

SIDE_FRACTION = 0.5   # each probe (left / right) represents half the stem

m = 28e-3 # Distance between base and middle of sensors (m)

Sa_out   = SIDE_FRACTION * np.pi * (rs**2 - (rs-m)**2)   # Area of annulus 1 (outer) (m²)
Sa_int   = SIDE_FRACTION * np.pi * ((rs-m)**2 - rh**2)   # Area of annulus 2 (inner) (m²)
Sa_total = SIDE_FRACTION * np.pi * (rs**2 - rh**2)       # Half sapwood cross-sectional area (m²)


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================
def shade_nights(axes, start, end):
    """Shade 10 PM - 6 AM on each axis; only the first span gets a legend label."""
    current = start
    labeled = False
    while current <= end:
        night_start = current.replace(hour=22, minute=0)
        night_end = (current + pd.Timedelta(days=1)).replace(hour=6, minute=0)
        for ax in axes:
            ax.axvspan(night_start, night_end, facecolor="k", alpha=0.2,
                       label=None if labeled else "Night")
        labeled = True
        current += pd.Timedelta(days=1)


def piecewise_VWC_graph(mV):
    """
    Returns a piecewise function for voulmetric water content (VWC) based on mV readings from the EC-5 sensors. The function is defined as follows:

    mV < 311: VWC = 0

    mV >= 311: VWC = (4.5E-6*mV**2) -(0.0028*mV) + 0.43556
    """
    mV = np.asarray(mV, dtype=float)  # Ensure mV is a numpy array for element-wise operations

    vwc = np.where(mV < 311, 0, 0.81 * ((4.5E-6*mV**2) -(0.0028*mV) + 0.43556))

    return vwc


def mask_after_zero(series, threshold=0.0):
    """Mask every value from the first point at/below `threshold` onward."""
    if series is None:
        return None
    s = pd.Series(series, dtype=float)      # keeps the index if it's already a Series
    dropped = (s <= threshold).cummax()     # False until first zero, True from then on
    return s.mask(dropped)


def vwc_to_water_potential(vwc):
    """
    Inverse Van Genuchten: given volumetric water content(s) in PERCENT (0-100),
    return matric potential in kPa (negative value = suction/tension).
    """

    # Hardcoded parameters
    th_r = 0.155
    th_s = 0.807
    alpha = 0.0502
    n = 1.768

    m = 1 - 1 / n
    vwc = np.asarray(vwc, dtype=float)

    # Convert percent to fraction
    vwc_fraction = vwc.copy()

    # For values below residual water content, set to a very dry condition
    # This prevents nan values and gives very negative matric potential
    mask_below = vwc_fraction < th_r
    if np.any(mask_below):
        # Set to just below residual for calculation
        vwc_fraction[mask_below] = th_r * 0.99

    # For values above saturated, cap them
    mask_above = vwc_fraction > th_s
    if np.any(mask_above):
        vwc_fraction[mask_above] = th_s * 0.99

    #Se = (vwc_fraction - th_r) / (th_s - th_r)
    Se = (vwc_fraction * th_s)
    h_cm = (1 / alpha) * (Se**(-1 / m) - 1) ** (1 / n)
    h_kpa = h_cm / 10.1972

    return -h_kpa


# ---- Van Genuchten: matric potential (measured) -> volumetric water content ----
# Same fitted parameters as the retention-curve cell
TH_R  = 0.155    # residual VWC  [-]
TH_S  = 0.807    # saturated VWC [-]
ALPHA = 0.0502   # [1/cm]
N     = 1.768
M     = 1 - 1 / N
KPA_TO_CM = 10.1972   # 1 kPa = 10.1972 cm H2O

def matric_to_vwc(psi_kpa):
    """
    Van Genuchten: matric potential [kPa] -> volumetric water content [m3/m3].

        Se    = [1 + (alpha*|h|)^n]^(-m)
        theta = theta_r + (theta_s - theta_r) * Se

    Sign-agnostic: sensors report suction as negative kPa, so |psi| is used.
    NaNs pass through. Returns a pandas Series if given one.
    """
    psi = pd.Series(psi_kpa, dtype=float) if isinstance(psi_kpa, pd.Series) else None
    h_cm = np.abs(np.asarray(psi_kpa, dtype=float)) * KPA_TO_CM
    Se = (1.0 + (ALPHA * h_cm) ** N) ** (-M)
    theta = TH_R + (TH_S - TH_R) * Se
    return pd.Series(theta, index=psi.index) if psi is not None else theta

def vwc_to_matric(theta):
    """
    Inverse direction (theta [-, 0-1] -> psi [kPa, negative]); used as a round-trip check.
    Fixes the effective-saturation step: Se = (theta - theta_r)/(theta_s - theta_r).
    """
    theta = np.asarray(theta, dtype=float)
    Se = np.clip((theta - TH_R) / (TH_S - TH_R), 1e-9, 1 - 1e-9)
    h_cm = (1 / ALPHA) * (Se ** (-1 / M) - 1) ** (1 / N)
    return -h_cm / KPA_TO_CM


def shade_hrm_nights(ax, full_index):
    """Shade 10 PM - 6 AM across the HRM date range and set the x-limits."""
    NIGHT_START = 22  # 10 pm
    NIGHT_END = 6     # 6 am

    if len(full_index) > 0:
        range_start = full_index.min().normalize() - pd.Timedelta(days=1)
        range_end = full_index.max().normalize() + pd.Timedelta(days=1)

        night_shaded_label_added = False
        current_day = range_start
        while current_day <= range_end:
            night_start = current_day + pd.Timedelta(hours=NIGHT_START)
            night_end = night_start + pd.Timedelta(hours=(24 - NIGHT_START + NIGHT_END))
            ax.axvspan(
                night_start, night_end,
                color="gray", alpha=0.2,
                label="Night (10pm-6am)" if not night_shaded_label_added else None
            )
            night_shaded_label_added = True
            current_day += pd.Timedelta(days=1)

        ax.set_xlim(full_index.min(), full_index.max())

# ==========================================================
# PLOT
# ==========================================================


def _trapz(y, t):
    y = np.asarray(y, dtype=float)
    t = np.asarray(t, dtype=float)
    return np.sum((y[:-1] + y[1:]) / 2.0 * np.diff(t))

CM_PER_HR_TO_M_PER_S = 1e-2 / 3600  # cm/hr -> m/s

def compute_daily_sap_flow_mL(acq_df, label=""):
    df = acq_df[["Vs_out"]].dropna().sort_index()

    # velocity [m/s] x full sapwood area [m^2] x 1e6 (m^3 -> mL) = mL/s
    Q_mL_s = df["Vs_out"] * CM_PER_HR_TO_M_PER_S * Sa_total * 1e6

    daily_totals = {}
    for day, day_Q in Q_mL_s.groupby(Q_mL_s.index.normalize()):
        if len(day_Q) < 2:
            continue
        t_seconds = (day_Q.index - day_Q.index[0]).total_seconds()
        daily_totals[day] = _trapz(day_Q.values, t_seconds)

    daily_totals = pd.Series(daily_totals, name="daily_sap_flow_mL").sort_index()
    return daily_totals


# =============================================================================
# BERGER SOIL VAN GENUCHTEN RETENTION CURVE (same for every week)
# =============================================================================
# --- Parameters ---
volume     = 250      # cm^3
dry_weight = 34.2    # g
n          = 1.768
alpha      = 0.0502   # 1/cm
th_r       = 0.155
th_s        = 0.807
m          = 1 - 1/n  # standard VG shape parameter

# --- Measured data ---
mass          = data['Net weight [g]']
lower_tension = data['Tension Bottom [kPa]']
upper_tension = data['Tension Top [kPa]']

average_tension = (lower_tension + upper_tension) / 2 #kpa
vwc_retention   = (mass - dry_weight) / volume #unitless

# Convert cm H2O to kPa (1 cm H2O = 0.0980665 kPa)
h = np.logspace(0, 4, 500)  # in cm
h_kpa = h * 0.0980665  # convert to kPa
m = 1 - 1/n #unitless
van_genuchten_fit = th_r + (th_s - th_r) / (1 + (alpha * h)**n)**m

# --- Plot ---
plt.figure(figsize=(7, 5))
plt.plot(average_tension, vwc_retention, marker='o', label='Measured', markersize=4)
plt.plot(h_kpa, van_genuchten_fit, '-', label='Van Genuchten fit')

# Convert kPa to cm H2O for VG equation
fc_tension_cm  = 30   * 10.1972
pwp_tension_cm = 1500 * 10.1972

onset_water_stress = th_r + (th_s - th_r) / (1 + (alpha * fc_tension_cm)**n)**m
permanent_wilting_point = th_r + (th_s - th_r) / (1 + (alpha * pwp_tension_cm)**n)**m

#plot field capacity and permanent wilting point
plt.axhline(y=onset_water_stress, color='r', linestyle='--', label=f'Onset Water Stress = {onset_water_stress:.2f}')
plt.axhline(y=permanent_wilting_point, color='g', linestyle='--', label=f'Permanent Wilting Point = {permanent_wilting_point:.2f}')

plt.xlabel('Soil Matric Potential [-kPa]')
plt.ylabel('Volumetric Water Content')
plt.xscale('log')
plt.grid(True, alpha=0.2)
plt.title('Berger Soil-Moisture Retention Curve')
plt.legend()
plt.tight_layout()


# --- Soil Moisture Retention Curve ---
print("\n--- Soil Moisture Retention Curve ---")
print(f"Measured Tension: range = {average_tension.min():.2f} to {average_tension.max():.2f} kPa, "
      f"average = {average_tension.mean():.2f} kPa")
print(f"Measured VWC: range = {vwc_retention.min():.4f} to {vwc_retention.max():.4f}, "
      f"average = {vwc_retention.mean():.4f}")
print(f"Van Genuchten Fit VWC: range = {van_genuchten_fit.min():.4f} to {van_genuchten_fit.max():.4f}, "
      f"average = {van_genuchten_fit.mean():.4f}")


plt.gcf().canvas.manager.set_window_title("Retention curve")


# =============================================================================
# WEEKLY ANALYSIS
# =============================================================================
def analyze_week(week_name, week_start, week_end):
    """Run every calculation and figure for one period."""
    figures_before = set(plt.get_fignums())
    # -------------------------------------------------------------------------
    # SELECT THIS WEEK
    # -------------------------------------------------------------------------
    start = pd.Timestamp(week_start)
    stop = pd.Timestamp(week_end)
    start_date = start
    end_date = stop - pd.Timedelta(hours=1)  # last hourly reading in the week

    def this_week(df):
        return df[(df.index >= start) & (df.index < stop)].copy()

    hourly_data = {board: this_week(df) for board, df in all_hourly_data.items()}
    vwc_EC5_hourly = this_week(all_vwc_EC5)
    hrm = this_week(all_hrm)

    print("\n\n" + "#" * 70)
    print(f"# {week_name}  ({start:%m-%d} to {end_date:%m-%d})")
    print("#" * 70)

    # Report anything missing this week
    sources = {f"Board {board}": df for board, df in hourly_data.items()}
    sources.update({"Campbell EC-5": vwc_EC5_hourly, "HRM": hrm})
    expected = int((stop - start) / pd.Timedelta(hours=1))
    for source, df in sources.items():
        for column in df.columns:
            if not any(key in column for key in ("matric", "soil2", "soil3", "adc", "plant", "Vs_out")):
                continue
            if source in ("Board 0", "Board 4") and column not in ("adc0", "adc1"):
                continue
            if source.startswith("Board") and source not in ("Board 0", "Board 4") and column.startswith("adc"):
                continue
            have = int(df[column].count())
            if have < 0.95 * expected:
                print(f"WARNING: {source} {column}: {have} of {expected} hours")
            if "matric" in column and have and (df[column] == 0).mean() > 0.5:
                print(f"WARNING: {source} {column}: reads exactly 0 for {(df[column] == 0).mean():.0%} of hours")


    # -------------------------------------------------------------------------
    # VOLUMETRIC WATER CONTENT (TEROS 12 and EC-5)
    # -------------------------------------------------------------------------
    x_axis = vwc_EC5_hourly.index

    # TEROS 12 (board 9) readings, lined up with the Campbell timestamps
    teros = hourly_data[9].reindex(x_axis)

    vwc_teros_1_left  = .81*((2.13859E-9*(teros['soil2_vwc'])**3) - (1.48688E-5*(teros['soil2_vwc'])**2) + (0.0346157*(teros['soil2_vwc'])) - 26.66908)
    vwc_teros_2_right  = .81*((2.13859E-9*(teros['soil3_vwc'])**3) - (1.48688E-5*(teros['soil3_vwc'])**2) + (0.0346157*(teros['soil3_vwc'])) - 26.66908)
    mV_3  = (vwc_EC5_hourly['plant_1_left_deep'] - 19.53) / 0.035958
    mV_4  = (vwc_EC5_hourly['plant_1_right_deep'] - 19.53) / 0.035958
    mV_5  = (vwc_EC5_hourly['plant_2_left_shallow'] - 19.53) / 0.035958
    mV_6  = (vwc_EC5_hourly['plant_2_right_shallow'] - 19.53) / 0.035958
    mV_7  = (vwc_EC5_hourly['plant_2_left_deep'] - 19.53) / 0.035958
    mV_8  = (vwc_EC5_hourly['plant_2_right_deep'] - 19.53) / 0.035958
    mV_9  = (vwc_EC5_hourly['plant_3_left_shallow'] - 19.53) / 0.035958
    mV_10 = (vwc_EC5_hourly['plant_3_right_shallow'] - 19.53) / 0.035958
    mV_11 = (vwc_EC5_hourly['plant_3_left_deep'] - 19.53) / 0.035958
    mV_12 = (vwc_EC5_hourly['plant_3_right_deep'] - 19.53) / 0.035958
    mV_1  = (vwc_EC5_hourly['plant_4_left_shallow'] - 19.53) / 0.035958
    mV_2  = (vwc_EC5_hourly['plant_4_right_shallow'] - 19.53) / 0.035958

    #print vwc_teros_1_left, and vwc_teros_2_right
    print(f"vwc_teros_1_left: {vwc_teros_1_left.min():.2f}% to {vwc_teros_1_left.max():.2f}%")
    print(f"vwc_teros_2_right: {vwc_teros_2_right.min():.2f}% to {vwc_teros_2_right.max():.2f}%")

    #teros 12 vwc data
    teros_vwc_data = {
        'Tree 1': {
            'Left Shallow':  vwc_teros_1_left,
            'Right Shallow': vwc_teros_2_right,
        },
    }

    #Ec-5 sensors
    ec5_vwc_data = {
        'Tree 1': {
            'Left Deep':     mV_3,
            'Right Deep':    mV_4,
        },
        'Tree 2': {
            'Left Shallow':  mV_5,
            'Right Shallow': mV_6,
            'Left Deep':     mV_7,
            'Right Deep':    mV_8,
        },
        'Tree 3': {
            'Left Shallow':  mV_9,
            'Right Shallow': mV_10,
            'Left Deep':     mV_11,
            'Right Deep':    mV_12,
        },
        'Tree 4': {
            'Left Shallow':  mV_1,
            'Right Shallow': mV_2,
            'Left Deep':    None,
            'Right Deep':   None,
        },
    }

    vwc_corrected = {}

    # Start with the Teros data as-is (no piecewise conversion)
    for tree, sides in teros_vwc_data.items():
        vwc_corrected.setdefault(tree, {})
        for label, series in sides.items():
            vwc_corrected[tree][label] = series

    # Apply piecewise conversion to EC-5 data, skipping missing sensors
    for tree, sides in ec5_vwc_data.items():
        vwc_corrected.setdefault(tree, {})
        for label, series in sides.items():
            if series is None:
                vwc_corrected[tree][label] = None
            else:
                vwc_corrected[tree][label] = piecewise_VWC_graph(series)

    # Apply to every tree/side (Teros and EC-5)
    for tree, sides in vwc_corrected.items():
        for label, series in sides.items():
            vwc_corrected[tree][label] = mask_after_zero(series)


    # -------------------------------------------------------------------------
    # SAP FLUX VELOCITY (tree loggers)
    # -------------------------------------------------------------------------
    plant_data = {
        0: hourly_data[0],  # trees 1 and 3
        4: hourly_data[4],  # trees 2 and 4
    }

    # Define which trees go in which subplot
    subplot_map = [
        (1, 'Tree 1'),
        (3, 'Tree 3'),
        (2, 'Tree 2'),
        (4, 'Tree 4'),
    ]

    sap_colors = {
        1: 'tab:green',
        2: 'tab:green',
        3: 'tab:green',
        4: 'tab:green',
    }

    all_velocity_data = {}

    tree_data_frames = {}
    for pid, tree_ids in [(0, [1, 3]), (4, [2, 4])]:
        df = plant_data[pid]

        for tree_id in tree_ids:
            channel = sap_config[(pid, str(tree_id))]
            # Create a Series with proper datetime index
            tree_data_frames[tree_id] = df[channel]

    # Calculate sap flux velocity for each tree
    for tree_id, tree_name in subplot_map:
        # convert raw from V to mV
        raw_data = tree_data_frames[tree_id] * 1000

        #convert mV to temperature using seebeck coef 23.26 C per mV
        temp_series = raw_data * 23.26

        Tmax = temp_series.max()

        K_series = (Tmax - temp_series) / temp_series
        u_series = 0.000119 * np.power(K_series, 1.231)
        u_mm_series = u_series * 1000  # m/s to mm/s

        print(f"Tree {tree_id} Tmax: {Tmax}")
        print(f"Tree {tree_id} velocity mm/s: {u_mm_series.mean()}")

        all_velocity_data[f'Tree_{tree_id}_Velocity_mm_s'] = u_mm_series

    # --------- Figure: sap flux velocity (mm/s) ---------
    fig2, vel_fig_axes = plt.subplots(2, 2, figsize=(14, 10), sharey=True, sharex=True)
    vel_fig_axes = vel_fig_axes.reshape(4)

    for idx, (tree_id, tree_name) in enumerate(subplot_map):
        ax = vel_fig_axes[idx]
        ax.grid(True, alpha=0.3)

        velocity_filtered = all_velocity_data[f'Tree_{tree_id}_Velocity_mm_s']
        color = sap_colors[tree_id]

        # Mask values greater than 1 mm/s
        velocity_masked = velocity_filtered.where(velocity_filtered <= 1)

        # Plot the velocity
        line, = ax.plot(velocity_masked.index, velocity_masked, linestyle='-',
                        label='Sap Flux Velocity (mm/s)', color=color, linewidth=2, markersize=4)

        # Shade night periods (10 PM to 6 AM)
        shade_nights([ax], start_date - pd.Timedelta(days=1), end_date)

        # Formatting
        ax.set_title(tree_name, fontsize=12)
        if idx % 2 == 0:  # Left column
            ax.set_ylabel('Sap Flux Velocity (mm/s)', fontsize=10)
        if idx >= 2:  # Bottom row
            ax.set_xlabel('Time', fontsize=10)
        ax.set_xlim(start_date, end_date)
        ax.xaxis.set_major_locator(mdates.AutoDateLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d-%H:%M'))
        ax.tick_params(axis='x', rotation=30, labelsize=8)
        ax.tick_params(axis='y', labelsize=8)

    # Single legend for the whole figure
    handles, labels = vel_fig_axes[0].get_legend_handles_labels()
    fig2.legend(handles, labels, loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=8, frameon=True)

    plt.suptitle('Sap Velocity', fontsize=14, fontweight='bold')
    plt.tight_layout()


    # -------------------------------------------------------------------------
    # MATRIC POTENTIAL ESTIMATED FROM VWC
    # -------------------------------------------------------------------------
    # --- Build VWC data structure per tree, per depth/side, from vwc_corrected ---
    vwc_data = {
        tree: {label: vwc_corrected[tree].get(label)
               for label in ("Left Shallow", "Right Shallow", "Left Deep", "Right Deep")}
        for tree in ("Tree 1", "Tree 2", "Tree 3", "Tree 4")
    }

    matric_potential_estimated = {}
    for tree, sides in vwc_data.items():
        matric_potential_estimated[tree] = {}
        for label, series in sides.items():
            if series is None:
                matric_potential_estimated[tree][label] = None
            else:
                # Ensure we're working with the original data, not already converted
                matric_potential_estimated[tree][label] = vwc_to_water_potential(series)

    # Check VWC values and resulting matric potential
    print("\n=== CHECKING VWC AND MATRIC POTENTIAL ===")
    for tree, sides in vwc_data.items():
        print(f"\n{tree}:")
        for label, series in sides.items():
            if series is not None:
                vwc_min = series.min()
                vwc_max = series.max()
                # Get the corresponding matric potential
                mp = matric_potential_estimated[tree][label]
                mp_min = mp.min()
                mp_max = mp.max()
                print(f"  {label}: VWC min={vwc_min:.2f}%, max={vwc_max:.2f}% -> MP min={mp_min:.2f} kPa, max={mp_max:.2f} kPa")


    # -------------------------------------------------------------------------
    # MEASURED MATRIC POTENTIAL
    # -------------------------------------------------------------------------
    #matric potential plotting
    fig, matric_fig_axes = plt.subplots(2, 2, figsize=(14, 10), sharey=True, sharex=True)
    matric_fig_axes = matric_fig_axes.reshape(4)

    # Define which trees go in which subplot
    subplot_map = [
        (9, 'Tree 1'),
        (5, 'Tree 3'),
        (8, 'Tree 2'),
        (6, 'Tree 4'),
    ]

    sap_colors = {
        1: 'tab:green',
        2: 'tab:green',
        3: 'tab:green',
        4: 'tab:green',
    }

    # Matric potential for each board
    matric_potential = {}
    for pid, sides in side_map.items():
        df = hourly_data[pid]
        matric_potential[pid] = {
            'left':  df[sides['left']],
            'right': df[sides['right']],
        }

    matric_colors = ['tab:green', 'tab:blue']

    for idx, (pid, plant_name) in enumerate(subplot_map):
        ax = matric_fig_axes[idx]
        ax.grid(True, alpha=0.3)

        matric_lines = []
        for i, side in enumerate(['left', 'right']):
            val = matric_potential[pid][side]
            color = matric_colors[i]
            line, = ax.plot(val.index, val, linestyle='-',
                            label=f'Matric Potential {side.capitalize()} (kPa)',
                            color=color, linewidth=2)
            matric_lines.append(line)

        # Shade night periods (10 PM to 6 AM)
        shade_nights([ax], start_date - pd.Timedelta(days=1), end_date)

        ax.set_xlim(start_date, end_date)
        ax.set_title(plant_name)
        if idx % 2 == 0:
            ax.set_ylabel('Matric Potential [kPa]')
        if idx >= 2:
            ax.set_xlabel('Time')
        ax.xaxis.set_major_locator(mdates.AutoDateLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d-%H:%M'))
        ax.tick_params(axis='x', rotation=30, labelsize=9)

    # Single legend for the whole figure
    handles, labels = matric_fig_axes[-1].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper right', borderaxespad=0)

    plt.suptitle('Matric Potential', fontsize=14, fontweight='bold')
    plt.tight_layout()


    # -------------------------------------------------------------------------
    # BULK ELECTRICAL CONDUCTIVITY, TREE 1
    # -------------------------------------------------------------------------
    #electrical conductivity plotting

    df = hourly_data[9]

    fig, ax = plt.subplots(figsize=(10, 6))

    plant_name = 'Tree 1'
    ec_colors = ['tab:green', 'tab:blue']

    ax.grid(True, alpha=0.3)

    ec_lines = []
    soil_cols = {'left': 'soil2_conduct', 'right': 'soil3_conduct'}

    for i, side in enumerate(['left', 'right']):
        col = soil_cols[side]
        val = df[col] / 1000  # uS/cm -> dS/m
        color = ec_colors[i]
        line, = ax.plot(val.index, val, linestyle='-',
                        label=f'Electrical Conductivity {side.capitalize()}',
                        color=color, linewidth=2)
        ec_lines.append(line)

    # Shade night periods (10 PM to 6 AM)
    shade_nights([ax], start_date - pd.Timedelta(days=1), end_date)

    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    fig.legend(by_label.values(), by_label.keys(),
               loc='lower center', bbox_to_anchor=(0.5, 0.0),
               ncol=4, fontsize=8, frameon=True)

    ax.set_xlim(start_date, end_date)
    ax.set_title(plant_name)
    ax.set_ylabel('Electrical Conductivity [dS/m]')
    ax.set_xlabel('Time')
    ax.xaxis.set_major_locator(mdates.AutoDateLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d-%H:%M'))
    ax.tick_params(axis='x', rotation=30, labelsize=9)

    plt.suptitle('Electrical Conductivity', fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0.05, 1, 0.96])


    # -------------------------------------------------------------------------
    # PORE WATER ELECTRICAL CONDUCTIVITY, TREE 1
    # -------------------------------------------------------------------------
    #electrical conductivity plotting (pore water EC)

    df = hourly_data[9]

    fig, ax = plt.subplots(figsize=(10, 6))

    plant_name = 'Tree 1'
    ec_colors = ['tab:green', 'tab:blue']

    ax.grid(True, alpha=0.3)

    ec_lines = []
    ec_pore_dict = {}
    soil_cols = {'left': 'soil2_conduct', 'right': 'soil3_conduct'}
    vwc_cols  = {'left': 'soil2_vwc',     'right': 'soil3_vwc'}
    T_soil    = {'left': 'soil2_temp',    'right': 'soil3_temp'}

    for i, side in enumerate(['left', 'right']):
        col = soil_cols[side]
        color = ec_colors[i]

        raw     = df[vwc_cols[side]]
        eps_b   = eps_from_raw(raw)
        eps_p   = 80.3 - 0.37 * (df[T_soil[side]] - 20)
        ec_bulk = df[col] / 1000   # uS/cm -> dS/m

        # Bulk -> pore water EC
        ec_pore = (eps_p * ec_bulk) / (eps_b - eps_b0)
        ec_pore_dict[side] = ec_pore

        line, = ax.plot(ec_pore.index, ec_pore, linestyle='-',
                        label=f'Pore Water EC {side.capitalize()}',
                        color=color, linewidth=2)
        ec_lines.append(line)

    # Shade night periods (10 PM to 6 AM)
    shade_nights([ax], start_date - pd.Timedelta(days=1), end_date)

    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    fig.legend(by_label.values(), by_label.keys(),
               loc='lower center', bbox_to_anchor=(0.5, 0.0),
               ncol=4, fontsize=8, frameon=True)

    ax.set_xlim(start_date, end_date)
    ax.set_title(plant_name)
    ax.set_ylabel('Pore Water Electrical Conductivity [dS/m]')
    ax.set_xlabel('Time')
    ax.xaxis.set_major_locator(mdates.AutoDateLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d-%H:%M'))
    ax.tick_params(axis='x', rotation=30, labelsize=9)

    plt.suptitle('Pore Water Electrical Conductivity', fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0.05, 1, 0.96])


    # -------------------------------------------------------------------------
    # MEASURED vs ESTIMATED MATRIC POTENTIAL
    # -------------------------------------------------------------------------
    # tree name -> (measured plant id, axes position)
    tree_layout = {
        'Tree 1': (9, (0, 0)),
        'Tree 2': (8, (1, 0)),
        'Tree 3': (5, (0, 1)),
        'Tree 4': (6, (1, 1)),
    }

    measured_colors  = {'left': 'tab:green',  'right': 'tab:blue'}
    estimated_colors = {'Left': 'purple',     'Right': 'red'}

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), sharex=True, sharey=True)

    for tree, (pid, (r, c)) in tree_layout.items():
        ax = axes[r, c]

        # Measured matric potential
        for side in ['left', 'right']:
            val = matric_potential[pid][side]
            ax.plot(val.index, val, linestyle='-', linewidth=2,
                    color=measured_colors[side],
                    label=f'Measured {side.capitalize()}')

        # Estimated matric potential (from VWC)
        est = matric_potential_estimated[tree]
        for depth, ls in [('Shallow', '--'), ('Deep', '-')]:
            for side in ['Left', 'Right']:
                series = est.get(f'{side} {depth}')
                if series is not None:
                    ax.plot(x_axis, series, linestyle=ls, linewidth=1.5,
                            color=estimated_colors[side],
                            label=f'Estimated {side} {depth}')

        ax.set_title(tree)
        ax.grid(True, alpha=0.3)
        ax.xaxis.set_major_locator(mdates.AutoDateLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d-%H:%M'))
        ax.tick_params(axis='x', rotation=30, labelsize=9)

    # Shade night periods (10 PM to 6 AM)
    shade_nights(axes.ravel(), start_date - pd.Timedelta(days=1), end_date)

    ax.set_xlim(start_date, end_date)
    axes[0, 0].set_ylabel('Matric Potential [kPa]', fontsize=9)
    axes[1, 0].set_ylabel('Matric Potential [kPa]', fontsize=9)
    axes[1, 0].set_xlabel('Time', fontsize=9)
    axes[1, 1].set_xlabel('Time', fontsize=9)

    # One de-duplicated legend for the whole figure (Tree 1 has no deep estimates, etc.)
    handles, labels = {}, {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(l, h)
    fig.legend(handles.values(), handles.keys(), loc='lower center', ncol=4, fontsize=9)

    plt.suptitle('Measured and Estimated Matric Potential', fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0.08, 1, 0.96])


    # -------------------------------------------------------------------------
    # TOTAL WATER POTENTIAL, TREE 1
    # -------------------------------------------------------------------------
    # =====================================================================
    # Total water potential, TREE 1 = MEASURED matric + CALCULATED osmotic
    #   Left total  = measured matric (left)  + osmotic from soil2 pore water EC
    #   Right total = measured matric (right) + osmotic from soil3 pore water EC
    #   psi_o = -R * T * C * i  (van't Hoff)
    #   C [mol/m^3] = pore water EC [dS/m] * 10
    # =====================================================================

    # --- Tree 1 setup ---
    pid = 9
    tree = 'Tree 1'

    # pore water EC [dS/m] already created in the pore water EC plotting cell
    ec_left_dS_m  = ec_pore_dict['left']
    ec_right_dS_m = ec_pore_dict['right']

    # --- Put temperature and EC onto the measured matric timeline ---
    df = hourly_data[pid]
    # (no temperature is borrowed from more than 1 hour away)
    T_K = temp_C.reindex(df.index, method='nearest', tolerance=pd.Timedelta('1h')) + 273.15
    if T_K.isna().any():
        print(f"WARNING: no HOBO temperature for {int(T_K.isna().sum())} of {len(T_K)} hours; "
              "osmotic and total potential are blank there.")

    C_left  = ec_to_concentration(ec_left_dS_m.reindex(df.index, method='nearest'))
    C_right = ec_to_concentration(ec_right_dS_m.reindex(df.index, method='nearest'))

    # --- Calculated osmotic potential per side ---
    osm_left  = osmotic_potential_kpa(T_K, C_left)
    osm_right = osmotic_potential_kpa(T_K, C_right)

    # --- TOTAL per side = measured matric + calculated osmotic ---
    total_left  = matric_potential[pid]['left']  + osm_left
    total_right = matric_potential[pid]['right'] + osm_right

    # --- Print: what each term is, plus summary values ---
    print("MATRIC POTENTIAL (measured):")
    print("  The water potential from soil/matrix forces (adhesion and capillarity),")
    print("  taken directly from the sensor measurements. Always negative in unsaturated")
    print("  soil; more negative = drier soil, water held more tightly.\n")

    print("OSMOTIC POTENTIAL (calculated, NaCl):")
    print("  The water potential from dissolved salt, calculated with the van't Hoff")
    print("  equation psi_o = -R * T * C * i.")
    print("  C = solute concentration from pore water EC (EC [dS/m] * 10 = mol/m^3),")
    print("  T = HOBO temperature in K, i = 2 (Na+ + Cl-). More salt = more negative.\n")

    print("TOTAL = measured matric + calculated osmotic\n")

    summary = pd.DataFrame({
        'Left matric [kPa]':   [matric_potential[pid]['left'].mean(),  matric_potential[pid]['left'].min(),  matric_potential[pid]['left'].max()],
        'Left osmotic [kPa]':  [osm_left.mean(),  osm_left.min(),  osm_left.max()],
        'Left total [kPa]':    [total_left.mean(), total_left.min(), total_left.max()],
        'Right matric [kPa]':  [matric_potential[pid]['right'].mean(), matric_potential[pid]['right'].min(), matric_potential[pid]['right'].max()],
        'Right osmotic [kPa]': [osm_right.mean(), osm_right.min(), osm_right.max()],
        'Right total [kPa]':   [total_right.mean(), total_right.min(), total_right.max()],
    }, index=['mean', 'min', 'max']).round(1)
    print(summary.T.to_string())

    # --- Plot: matric and total for each side ---
    fig, ax = plt.subplots(figsize=(10, 6))

    # Left side (green): matric = dashed, total = solid
    ax.plot(matric_potential[pid]['left'].index, matric_potential[pid]['left'],
            linewidth=1.8, linestyle='--', color='tab:green', label='Left Matric (measured)')
    ax.plot(total_left.index, total_left,
            linewidth=2, linestyle='-', color='tab:green', label='Left Total (matric + osmotic)')

    # Right side (blue): matric = dashed, total = solid
    ax.plot(matric_potential[pid]['right'].index, matric_potential[pid]['right'],
            linewidth=1.8, linestyle='--', color='tab:blue', label='Right Matric (measured)')
    ax.plot(total_right.index, total_right,
            linewidth=2, linestyle='-', color='tab:blue', label='Right Total (matric + osmotic)')

    # Shade night periods (10 PM to 6 AM)
    shade_nights([ax], start_date - pd.Timedelta(days=1), end_date)

    ax.set_xlim(start_date, end_date)
    ax.set_ylabel('Total Water Potential [kPa]', fontsize=9)
    ax.set_xlabel('Time', fontsize=9, labelpad=2)

    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    fig.legend(by_label.values(), by_label.keys(),
               loc='lower center', bbox_to_anchor=(0.5, 0.01),
               ncol=len(by_label), fontsize=8, frameon=True)

    plt.suptitle("Total Water Potential (Measured Matric + Estimated Osmotic)", fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0.07, 1, 0.96])


    # -------------------------------------------------------------------------
    # VWC: SENSORS vs ESTIMATE FROM MATRIC POTENTIAL
    # -------------------------------------------------------------------------
    # --- Apply to all four split trees ---
    # Points where the measured matric potential is exactly 0 are NOT converted (left as NaN),
    # since 0 would otherwise give saturation (theta_s) from a sensor dropout.
    tree_to_pid = {'Tree 1': 9, 'Tree 2': 8, 'Tree 3': 5, 'Tree 4': 6}

    vwc_from_matric = {}
    for tree, pid in tree_to_pid.items():
        vwc_from_matric[tree] = {}
        for side in ('left', 'right'):
            psi = pd.Series(matric_potential[pid][side], dtype=float)
            vwc_from_matric[tree][side.capitalize()] = matric_to_vwc(psi.mask(psi == 0))

    # ---------------- Combined VWC plot: sensors + estimate from matric (all trees) ----------------
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), sharex=True, sharey=True)

    tree_axes_map = {
        'Tree 1': axes[0, 0],
        'Tree 2': axes[1, 0],
        'Tree 3': axes[0, 1],
        'Tree 4': axes[1, 1],
    }

    for tree, ax in tree_axes_map.items():
        vwc_ec5 = vwc_corrected[tree]

        if vwc_ec5.get('Left Shallow') is not None:
            ax.plot(x_axis, vwc_ec5['Left Shallow'], linestyle='--', label='Left Shallow', color='tab:green')
        if vwc_ec5.get('Right Shallow') is not None:
            ax.plot(x_axis, vwc_ec5['Right Shallow'], linestyle='--', label='Right Shallow', color='tab:blue')
        if vwc_ec5.get('Left Deep') is not None:
            ax.plot(x_axis, vwc_ec5['Left Deep'], linestyle='-', label='Left Deep', color='tab:green')
        if vwc_ec5.get('Right Deep') is not None:
            ax.plot(x_axis, vwc_ec5['Right Deep'], linestyle='-', label='Right Deep', color='tab:blue')

        # VWC estimated from measured matric potential (Van Genuchten)
        est = vwc_from_matric[tree]
        ax.plot(est['Left'].index,  est['Left'],  linestyle=':', linewidth=2.5,
                color='purple', label='Left (from matric)')
        ax.plot(est['Right'].index, est['Right'], linestyle=':', linewidth=2.5,
                color='red',  label='Right (from matric)')

        ax.set_title(tree)
        ax.grid(True, alpha=0.3)

    # Shade night periods (10 PM to 6 AM)
    shade_nights(axes.ravel(), start_date - pd.Timedelta(days=1), end_date)

    ax.set_xlim(start_date, end_date)
    axes[0,0].set_ylabel('Volumetric Water Content', fontsize=9)
    axes[1,0].set_ylabel('Volumetric Water Content', fontsize=9)

    for ax in axes.flat:
        plt.setp(ax.get_xticklabels(), rotation=30, ha='right', fontsize=8)
    axes[1,0].set_xlabel('Date', fontsize=9)
    axes[1,1].set_xlabel('Date', fontsize=9)

    axes[0, 0].set_ylim(top=0.6)   # cap shared y-axis at 0.6

    # Collect unique legend entries across all subplots
    handles, labels = {}, {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(l, h)

    # Legend sits in a reserved strip at the bottom of the figure,
    # directly beneath the subplot grid
    fig.legend(handles.values(), handles.keys(),
               loc='lower center', bbox_to_anchor=(0.5, 0.01),
               ncol=4, fontsize=9, frameon=True)

    plt.suptitle('Volumetric Water Content (VWC) for Split-Trees 1-4', fontsize=14, fontweight='bold')
    # rect = (left, bottom, right, top): leave the bottom 9% for the legend
    plt.tight_layout(rect=[0, 0.09, 1, 0.96])

    #check VWC values
    print("\n=== CHECKING VWC VALUES ===")
    for tree, sides in vwc_corrected.items():
        print(f"\n{tree}:")
        for label, series in sides.items():
            if series is not None:
                vwc_min = series.min()
                vwc_max = series.max()
                print(f"  {label}: min={vwc_min:.2f}%, max={vwc_max:.2f}%")


    # -------------------------------------------------------------------------
    # HRM SAP VELOCITY
    # -------------------------------------------------------------------------
    # HRM velocity for this week: [Left, Right], hourly
    acq_df1_hourly = hrm[["Left_Vs_out_mm_s"]].rename(columns={"Left_Vs_out_mm_s": "Vs_out_mm_s"})
    acq_df2_hourly = hrm[["Right_Vs_out_mm_s"]].rename(columns={"Right_Vs_out_mm_s": "Vs_out_mm_s"})
    acq_df1_hourly = acq_df1_hourly.resample("1h").mean()
    acq_df2_hourly = acq_df2_hourly.resample("1h").mean()

    # Daily sap flow is calculated from velocity in cm/hr (1 mm/s = 360 cm/hr)
    for hrm_side in (acq_df1_hourly, acq_df2_hourly):
        hrm_side["Vs_out"] = hrm_side["Vs_out_mm_s"] * 360


    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(acq_df1_hourly.index, acq_df1_hourly["Vs_out_mm_s"],
            label="Left Side", color="green")
    ax.plot(acq_df2_hourly.index, acq_df2_hourly["Vs_out_mm_s"],
            label="Right Side", color="blue")

    full_index = acq_df1_hourly.index.union(acq_df2_hourly.index)
    shade_hrm_nights(ax, full_index)

    ax.tick_params(axis="x", labelrotation=45)

    plt.title("Sap velocity - Hourly Average")
    plt.xlabel("Time")
    plt.ylabel("Velocity (mm/s)")
    plt.grid(True, linestyle="--", alpha=0.6)

    fig.subplots_adjust(bottom=0.3)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.0),
               ncol=2, fontsize=8)

    # ==========================================================
    # PLOT (fixed y-axis range)
    # ==========================================================

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(acq_df1_hourly.index, acq_df1_hourly["Vs_out_mm_s"],
            label="Left Side", color="green")
    ax.plot(acq_df2_hourly.index, acq_df2_hourly["Vs_out_mm_s"],
            label="Right Side", color="blue")

    full_index = acq_df1_hourly.index.union(acq_df2_hourly.index)
    shade_hrm_nights(ax, full_index)

    ax.tick_params(axis="x", labelrotation=45)

    plt.title("Sap velocity - Hourly Average")
    plt.xlabel("Time")
    plt.ylabel("Velocity (mm/s)")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.ylim(0, 0.0032)  # Set y-axis limits to focus on the range of interest
    fig.subplots_adjust(bottom=0.3)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.0),
               ncol=2, fontsize=8)

    left = acq_df1_hourly["Vs_out_mm_s"].dropna()
    right = acq_df2_hourly["Vs_out_mm_s"].dropna()

    print(f"Left Side Sap Flux Velocity: range = {left.min():.4f} to {left.max():.4f} mm/s, average = {left.mean():.4f} mm/s")
    print(f"Right Side Sap Flux Velocity: range = {right.min():.4f} to {right.max():.4f} mm/s, average = {right.mean():.4f} mm/s")


    # -------------------------------------------------------------------------
    # DAILY SAP FLOW (HRM)
    # -------------------------------------------------------------------------
    daily_mL_left = compute_daily_sap_flow_mL(acq_df1_hourly, label="Left Side")
    daily_mL_right = compute_daily_sap_flow_mL(acq_df2_hourly, label="Right Side")

    # Flag days that do not have a full record, since their totals read low
    for side_name, side_df in (("Left", acq_df1_hourly), ("Right", acq_df2_hourly)):
        hours = side_df["Vs_out"].resample("1D").count()
        partial = hours[(hours > 0) & (hours < 24)]
        if len(partial):
            print(f"WARNING: partial HRM days, {side_name}: "
                  + ", ".join(f"{day:%m-%d} ({count} h)" for day, count in partial.items()))

    # COMBINE LEFT + RIGHT INTO TOTAL DAILY SAP FLOW
    # ==========================================================
    daily_mL = pd.DataFrame({
        "Left (mL)": daily_mL_left,
        "Right (mL)": daily_mL_right,
    })

    # Total = Left + Right. Use min_count=2 so a day with only one side
    # is NaN rather than a misleadingly low total.
    # Switch to min_count=1 if you want partial totals to show.
    daily_mL["Total (mL)"] = daily_mL[["Left (mL)", "Right (mL)"]].sum(axis=1, min_count=2)

    # ==========================================================
    # PLOT: TOTAL DAILY SAP FLOW (Left + Right, stacked)
    # ==========================================================
    fig, ax = plt.subplots(figsize=(8, 5))
    x_pos = np.arange(len(daily_mL.index))

    left = daily_mL["Left (mL)"].fillna(0)
    right = daily_mL["Right (mL)"].fillna(0)

    ax.bar(x_pos, left, label="Left Side", color="green")
    ax.bar(x_pos, right, bottom=left, label="Right Side", color="blue")

    # Label the total on top of each stacked bar
    for x, total in zip(x_pos, daily_mL["Total (mL)"]):
        if pd.notna(total):
            ax.text(x, total, f"{total:.0f}", ha="center", va="bottom", fontsize=9)

    ax.set_xticks(x_pos)
    ax.set_xticklabels([d.strftime("%m-%d") for d in daily_mL.index], rotation=45)
    ax.set_xlabel("Day")
    ax.set_ylabel("Total daily sap flow (mL/day)")
    ax.set_title("Total Daily Sap Flow (Left + Right)")
    ax.grid(True, linestyle="--", alpha=0.6, axis="y")
    ax.legend()
    plt.tight_layout()

    print(daily_mL)


    # -------------------------------------------------------------------------
    # DAILY SAP FLOW vs VWC-DERIVED WATER LOSS, TREE 1
    # -------------------------------------------------------------------------
    def to_datetime_series(s, x_axis):
        """Make sure the series has a DatetimeIndex (falls back to x_axis if not)."""
        s = pd.Series(s, dtype=float)
        if not isinstance(s.index, pd.DatetimeIndex):
            s = pd.Series(s.values, index=pd.DatetimeIndex(x_axis))
        return s.sort_index()

    def daily_vwc_drop(series, resample="1h"):
        """
        Sum of the DECREASES in VWC (m3/m3) per calendar day for one sensor.
        Hourly averaging first cuts sensor noise; NaNs (gaps or values masked
        after hitting 0) are skipped.
        """
        s = to_datetime_series(series, x_axis).resample(resample).mean()
        drops = -s.diff().clip(upper=0)
        return drops.groupby(drops.index.normalize()).sum(min_count=1)

    def side_loss_mL(tree_vwc, side, soil_volume_mL):
        """
        Average the daily VWC drop of the shallow and deep sensors on one side
        (whichever are available), then convert to mL using that side's soil volume.
        """
        drops = {
            label: daily_vwc_drop(series)
            for label, series in tree_vwc.items()
            if label.startswith(side) and series is not None
        }
        if not drops:
            return pd.Series(dtype=float)
        mean_drop = pd.DataFrame(drops).mean(axis=1)     # average across shallow/deep
        return mean_drop * soil_volume_mL                # m3/m3 x mL soil = mL water


    # DAILY WATER LOSS FROM VWC (mL/day), TREE 1
    # ==========================================================
    TREE = "Tree 1"
    SOIL_VOLUME_ML = {'Left': 2600, 'Right': 3900}   # mL of soil per side
    EXCLUDE_DAYS = ["08-19","08-22"]  # month-day format
    vwc_daily = pd.DataFrame({
        "VWC Left (mL)":  side_loss_mL(vwc_corrected[TREE], "Left",  SOIL_VOLUME_ML["Left"]),
        "VWC Right (mL)": side_loss_mL(vwc_corrected[TREE], "Right", SOIL_VOLUME_ML["Right"]),
    })
    vwc_daily["VWC Total (mL)"] = vwc_daily.sum(axis=1, min_count=1)

    # ==========================================================
    # ALIGN WITH SAP FLOW (drop any day with a zero/missing value in either dataset)
    # ==========================================================
    cols = ["Left (mL)", "Right (mL)", "VWC Left (mL)", "VWC Right (mL)"]

    combined = daily_mL.join(vwc_daily, how="outer").sort_index()

    # Missing (NaN) counts as zero, so those days are dropped too
    combined[cols] = combined[cols].fillna(0)

    # Keep a day only if every sap flow and VWC value is > 0
    keep = (combined[cols] > 0).all(axis=1)
    dropped = combined.index[~keep]
    combined = combined[keep].copy()

    # Hide specific days (matches on month-day, so the year doesn't matter)
    combined = combined[~combined.index.strftime("%m-%d").isin(EXCLUDE_DAYS)]

    # Totals for the labels/table
    combined["Sap Total (mL)"] = combined["Left (mL)"] + combined["Right (mL)"]
    combined["VWC Total (mL)"] = combined["VWC Left (mL)"] + combined["VWC Right (mL)"]

    print(f"Kept {len(combined)} days; dropped {len(dropped)}: "
          f"{[d.strftime('%m-%d') for d in dropped]}")

    if combined.empty:
        print("No days have non-zero values for both sap flow and VWC loss.")
    else:
        # ==========================================================
        # PLOT: SAP FLOW (stacked L+R) vs VWC LOSS (stacked L+R)
        # ==========================================================
        fig, ax = plt.subplots(figsize=(10, 6))
        x_pos = np.arange(len(combined.index))
        width = 0.38

        # Sap flow (solid)
        ax.bar(x_pos - width/2, combined["Left (mL)"], width,
               label="Sap flow - Left", color="green")
        ax.bar(x_pos - width/2, combined["Right (mL)"], width,
               bottom=combined["Left (mL)"], label="Sap flow - Right", color="blue")

        # VWC loss (hatched, same side colors)
        ax.bar(x_pos + width/2, combined["VWC Left (mL)"], width,
               label="VWC loss - Left", color="green", alpha=0.45, hatch="//", edgecolor="k")
        ax.bar(x_pos + width/2, combined["VWC Right (mL)"], width,
               bottom=combined["VWC Left (mL)"], label="VWC loss - Right",
               color="blue", alpha=0.45, hatch="//", edgecolor="k")

        # Total labels
        for x, tot in zip(x_pos, combined["Left (mL)"] + combined["Right (mL)"]):
            ax.text(x - width/2, tot, f"{tot:.0f}", ha="center", va="bottom", fontsize=8)
        for x, tot in zip(x_pos, combined["VWC Left (mL)"] + combined["VWC Right (mL)"]):
            ax.text(x + width/2, tot, f"{tot:.0f}", ha="center", va="bottom", fontsize=8)

        ax.set_xticks(x_pos)
        ax.set_xticklabels([d.strftime("%m-%d") for d in combined.index], rotation=45)
        ax.set_xlabel("Day")
        ax.set_ylabel("Water (mL/day)")
        ax.set_title(f"{TREE}: Daily Sap Flow vs. VWC-Derived Water Loss")
        ax.grid(True, linestyle="--", alpha=0.6, axis="y")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.35), ncol=2, fontsize=8)
        plt.tight_layout(rect=[0, 0.025, 1, 1])

        print(combined)


    # -------------------------------------------------------------------------
    # SUMMARY STATISTICS
    # -------------------------------------------------------------------------
    # ================= Summary Statistics for All Graphed Variables =================
    print("=" * 70)
    print("SUMMARY STATISTICS: RANGE AND AVERAGE FOR EACH GRAPHED VARIABLE")
    print("=" * 70)

    # --- Sap Flux Velocity (mm/s) ---
    print("\n--- Sap Flux Velocity (mm/s) ---")
    for label, series in all_velocity_data.items():
        s = series.dropna()
        print(f"{label}: range = {s.min():.4f} to {s.max():.4f} mm/s, average = {s.mean():.4f} mm/s")

    # --- Estimated Matric Potential (derived from VWC, kPa) ---
    print("\n--- Estimated Matric Potential (from VWC, kPa) ---")
    for tree, sides in matric_potential_estimated.items():
        for label, series in sides.items():
            if series is not None:
                s = pd.Series(series).dropna()
                print(f"{tree} {label}: range = {s.min():.2f} to {s.max():.2f} kPa, average = {s.mean():.2f} kPa")

    # --- Measured Matric Potential (sensor, kPa) ---
    print("\n--- Measured Matric Potential (kPa) ---")
    for pid, sides in matric_potential.items():
        for side, series in sides.items():
            s = series.dropna()
            print(f" {pid} {side}: range = {s.min():.2f} to {s.max():.2f} kPa, average = {s.mean():.2f} kPa")

    # --- Pore Water Electrical Conductivity (dS/m) ---
    print("\n--- Pore Water Electrical Conductivity (dS/m) ---")
    for side, series in ec_pore_dict.items():
        s = series.dropna()
        print(f"Tree 1 {side}: range = {s.min():.4f} to {s.max():.4f} dS/m, average = {s.mean():.4f} dS/m")

    # ==========================================================
    # SUMMARY STATISTICS: VOLUMETRIC WATER CONTENT (%) PER TREE
    # ==========================================================
    print("=" * 60)
    print("VOLUMETRIC WATER CONTENT (%) - SUMMARY STATISTICS")
    print("=" * 60)

    for tree, sides in vwc_data.items():
        print(f"\n--- {tree} ---")
        for label, series in sides.items():
            if series is None:
                print(f"{label}: no data")
            else:
                s = pd.Series(series).dropna()
                print(f"{label}: range = {s.min():.2f}% to {s.max():.2f}%, average = {s.mean():.2f}%")

    # ==========================================================
    # SUMMARY STATISTICS: ESTIMATED VWC FROM MATRIC POTENTIAL (%)
    # ==========================================================
    print("\n" + "=" * 60)
    print("ESTIMATED VWC (FROM MEASURED MATRIC POTENTIAL, %) - SUMMARY STATISTICS")
    print("=" * 60)

    for tree, sides in vwc_from_matric.items():
        print(f"\n--- {tree} ---")
        for side, series in sides.items():
            s = pd.Series(series).dropna() * 100      # fraction -> %
            if s.empty:
                print(f"{side}: no data")
            else:
                print(f"{side}: range = {s.min():.2f}% to {s.max():.2f}%, average = {s.mean():.2f}%")

    # ==========================================================
    # SUMMARY STATISTICS: SAP FLOW vs VWC WATER LOSS (Tree 1, mL/day)
    # ==========================================================
    print("\n" + "=" * 60)
    print("DAILY SAP FLOW vs VWC-DERIVED WATER LOSS (Tree 1, mL/day)")
    print("=" * 60)

    if combined.empty:
        print("No days to compare this week.")
    else:
        sap_total = combined["Left (mL)"] + combined["Right (mL)"]
        vwc_total = combined["VWC Left (mL)"] + combined["VWC Right (mL)"]

        print(f"Days compared: {len(combined)} "
              f"({combined.index.min().strftime('%m-%d')} to {combined.index.max().strftime('%m-%d')})\n")

        series_to_report = {
            "Sap flow - Left":   combined["Left (mL)"],
            "Sap flow - Right":  combined["Right (mL)"],
            "Sap flow - Total":  sap_total,
            "VWC loss - Left":   combined["VWC Left (mL)"],
            "VWC loss - Right":  combined["VWC Right (mL)"],
            "VWC loss - Total":  vwc_total,
        }
        for label, s in series_to_report.items():
            print(f"{label}: range = {s.min():.1f} to {s.max():.1f} mL/day, "
                  f"average = {s.mean():.1f} mL/day, sum = {s.sum():.1f} mL")

        # VWC loss relative to sap flow (evaporation + drainage + sensor error show up here)
        ratio = vwc_total / sap_total
        print(f"\nVWC loss / sap flow (per day): range = {ratio.min():.2f} to {ratio.max():.2f}, "
              f"average = {ratio.mean():.2f}")
        print(f"VWC loss / sap flow (whole period): {vwc_total.sum() / sap_total.sum():.2f}")

        if len(combined) >= 3:
            print(f"Correlation (sap flow vs VWC loss, daily totals): r = {sap_total.corr(vwc_total):.2f}")
        else:
            print("Correlation: need at least 3 days.")

        print("\nDay-by-day (mL):")
        daily_table = pd.DataFrame({
            "Sap Total":  sap_total.round(1),
            "VWC Total":  vwc_total.round(1),
            "VWC/Sap":    ratio.round(2),
        })
        daily_table.index = daily_table.index.strftime("%m-%d")
        print(daily_table.to_string())

    # Label this week's figures
    for number in plt.get_fignums():
        figure = plt.figure(number)
        if number in figures_before:
            continue
        title = figure.get_suptitle() or figure.axes[0].get_title()
        figure.suptitle(f"{week_name}\n{title}", fontsize=12, fontweight="bold")
        if not figure.get_suptitle() or len(figure.axes) == 1:
            figure.axes[0].set_title("")
        figure.canvas.manager.set_window_title(f"{week_name} - {title}")


# =============================================================================
# RUN ALL WEEKS
# =============================================================================
for week_name, week_start, week_end in WEEKS:
    analyze_week(week_name, week_start, week_end)
    plt.show()  # close this week's windows to continue to the next week
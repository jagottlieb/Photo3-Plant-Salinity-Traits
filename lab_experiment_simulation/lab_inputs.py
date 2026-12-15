"""
Lab data inputs for the lab experiment simulation.

Turns the processed lab data into model inputs: effective compartment depth,
initial relative soil moisture and salinity, irrigation and salt pulses, and
sap flux on a ground-area basis for comparison with root water uptake.

Units: water fluxes in um/s (model ``qs``), salt mass in mol/m2 of ground
(model ``SaltySoilMultiple.MS``), concentrations in mM (= mol/m3).

Effective rooting depth
-----------------------
The soil model keeps salt as an area density ``MS`` (mol/m2) and updates
concentration as ``cs = MS / (s * N * ZR)``. Lab pots have a measured soil
volume ``V`` and ground area ``A``, so I set an effective depth

    ZR_eff = V / A

per compartment. Then ``cs = MS / (s * N * ZR_eff)`` is the same as
``cs = M_total / (V * N * s)`` with the pot moles, without changing the
ground-area bookkeeping used by uptake and plant salt pools. Sensitivity
runs keep a uniform species rooting depth (0.2 m for Pecan) instead.
"""

from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
CM2_TO_M2 = 1e-4
ML_TO_M3 = 1e-6
L_TO_M3 = 1e-3


def _read_csv(lab: Dict[str, Any], key: str, time_col: str) -> pd.DataFrame:
    """Read a lab data CSV from ``lab[key]`` (repo-relative), indexed by its datetime column."""
    return pd.read_csv(REPO_ROOT / lab[key], parse_dates=[time_col]).set_index(time_col).sort_index()


def first_pulse_on_day(lab: Dict[str, Any], date: pd.Timestamp) -> pd.Timestamp | None:
    """Timestamp of the first water or salt pulse on the calendar day of ``date``."""
    df = _read_csv(lab, "irrigation_file", "timestamp")
    day = df[df.index.normalize() == pd.Timestamp(date).normalize()]
    prefix = f"tree{lab['tree']}"
    amount_cols = [f"{prefix}_{side}_{kind}" for side in lab["sides"] for kind in ("vol_liters", "moles")]
    active = day[day[amount_cols].fillna(0).sum(axis=1) > 0]
    if active.empty:
        return None
    return pd.Timestamp(active.index[0])


def initial_cutoff(lab: Dict[str, Any], date: pd.Timestamp) -> tuple[pd.Timestamp | None, pd.Timestamp | None]:
    """``(before, after)`` bounds for the start-date mean used as initial soil state.

    ``initial_before_pulses``: mean stops before the first same-day pulse (pulse still
    applied by the model). ``initial_after_pulses``: mean uses only samples after that
    pulse; set ``start_date`` at or after the pulse so it is not applied again.
    """
    before_flag = bool(lab.get("initial_before_pulses"))
    after_flag = bool(lab.get("initial_after_pulses"))
    if before_flag and after_flag:
        raise ValueError("Set only one of lab.initial_before_pulses and lab.initial_after_pulses")
    pulse = first_pulse_on_day(lab, date)
    if before_flag:
        return pulse, None
    if after_flag:
        return None, pulse
    return None, None


def _day_mean(
    series: pd.Series,
    date: pd.Timestamp,
    label: str,
    before: pd.Timestamp | None = None,
    after: pd.Timestamp | None = None,
) -> float:
    """Mean of ``series`` over one calendar day; error if that window is empty.

    ``before`` drops samples at or after that time; ``after`` drops samples at or
    before that time (for post-irrigation initials on the start date).
    """
    day = series[series.index.normalize() == pd.Timestamp(date).normalize()].dropna()
    if before is not None:
        day = day[day.index < before]
    if after is not None:
        day = day[day.index > after]
    if day.empty:
        when = ""
        if before is not None:
            when += f" before {before}"
        if after is not None:
            when += f" after {after}"
        raise ValueError(f"No {label} data on {pd.Timestamp(date).date()}{when}")
    return float(day.mean())


def container_volumes_mL(lab: Dict[str, Any]) -> List[float]:
    """Soil volume (mL) per compartment from ``lab["container_volume_mL"]``.

    Accepts a per-side dict (e.g. ``{left: 2600, right: 3900}``) or a scalar
    applied to every side.
    """
    vol = lab["container_volume_mL"]
    if isinstance(vol, dict):
        return [float(vol[side]) for side in lab["sides"]]
    return [float(vol)] * len(lab["sides"])


def effective_zr_m(lab: Dict[str, Any]) -> List[float]:
    """Effective compartment depths ZR_eff = V / A_ground (m), one per side.

    Matches pot salt mass balance to the model's ``MS`` (mol/m2) form:
    ``cs = MS / (s * N * ZR_eff)`` equals ``M_total / (V * N * s)``.
    """
    area_m2 = lab["ground_area_cm2"] * CM2_TO_M2
    return [vol_mL * ML_TO_M3 / area_m2 for vol_mL in container_volumes_mL(lab)]


def compartment_depth(lab: Dict[str, Any]) -> float:
    """Scalar ZR_eff (m) when ``container_volume_mL`` is a single value.

    Prefer ``effective_zr_m`` for lab runs (supports per-side volumes).
    """
    depths = effective_zr_m(lab)
    if len(set(round(z, 12) for z in depths)) != 1:
        raise TypeError(
            "container_volume_mL differs by side; use effective_zr_m() for ZR_eff"
        )
    return depths[0]


def _vwc_depths_for_side(lab: Dict[str, Any], side: str) -> List[str]:
    """Probe depths used for initial s on one side.

    ``lab["vwc_depths"]`` may be a shared list (e.g. ``[shallow]``), a per-side
    dict (e.g. ``{left: deep, right: shallow}`` or ``{left: [deep], ...}``), or
    omitted (default both shallow and deep).
    """
    depths = lab.get("vwc_depths", ["shallow", "deep"])
    if isinstance(depths, dict):
        side_depths = depths[side]
        if isinstance(side_depths, str):
            return [side_depths]
        return list(side_depths)
    return list(depths)


def initial_s(lab: Dict[str, Any], date: pd.Timestamp, porosity: float) -> List[float]:
    """Relative soil moisture per compartment from the start-date mean probe series.

    Probe calibrations used here report relative water content ``s`` directly, so
    the day-mean is used as ``s_init`` without dividing by ``porosity``. (``porosity``
    is kept for call-site compatibility; irrigation ``ds`` still uses pore volume.)
    When multiple depths are requested, ``lab["vwc_require_all_depths"]`` (default
    true) keeps only start-date hours where every depth is present (the overlap
    window), so the mean is a true shallow+deep midpoint; set it false to average
    whatever probes are online that day (skipna), matching the older deep-dominated
    12 Aug initials. With ``initial_before_pulses`` / ``initial_after_pulses``,
    the mean is clipped around the first same-day pulse (see ``initial_cutoff``).
    """
    del porosity  # probe series is already s; N still used in pulse_schedule / water mass
    df = _read_csv(lab, "vwc_file", "datetime")
    before, after = initial_cutoff(lab, date)
    require_all = bool(lab.get("vwc_require_all_depths", True))
    s = []
    for side in lab["sides"]:
        depths = _vwc_depths_for_side(lab, side)
        cols = [f"tree{lab['tree']}_{side}_{depth}" for depth in depths]
        if require_all:
            mid = df[cols].dropna(how="any").mean(axis=1)
        else:
            mid = df[cols].mean(axis=1, skipna=True)
        # Probe day-mean is already relative water content s (do not divide by N).
        # s.append(vwc / porosity)
        s.append(_day_mean(mid, date, f"{side} s", before=before, after=after))
    return s


def initial_cs(lab: Dict[str, Any], date: pd.Timestamp) -> List[float]:
    """Soil salinity (mM) per compartment: start-date mean of each side's conductivity probe.

    Honors ``initial_before_pulses`` / ``initial_after_pulses`` like ``initial_s``.
    """
    df = _read_csv(lab, "conductivity_file", "datetime")
    before, after = initial_cutoff(lab, date)
    return [
        _day_mean(
            df[lab["conductivity_cols"][side]], date, f"{side} conductivity",
            before=before, after=after,
        )
        for side in lab["sides"]
    ]


def pulse_schedule(lab: Dict[str, Any], start: pd.Timestamp, end: pd.Timestamp, porosity: float,
                   step_times: pd.DatetimeIndex) -> Dict[int, Dict[str, np.ndarray]]:
    """Irrigation and salt pulses between ``start`` and ``end``, keyed by model step.

    Each pulse is applied at the start of the first model step beginning at or
    after the irrigation timestamp. Water is converted to relative moisture as
    ``V_irr / (V_container * porosity)``; salt to mol per m2 of ground.
    Set ``lab["apply_salt_moles"]`` to false to keep water pulses but zero all
    salt additions (moisture dynamics unchanged).

    Args:
        lab: The config ``lab`` section.
        start, end: Window in which pulses are applied.
        porosity: Soil porosity N (-).
        step_times: Start time of each model step.

    Returns:
        ``{step: {"ds": [...], "dms": [...], "time": Timestamp}}`` with one value per compartment.
    """
    df = _read_csv(lab, "irrigation_file", "timestamp")
    df = df[(df.index >= start) & (df.index < end)]
    prefix = f"tree{lab['tree']}"
    vol = df[[f"{prefix}_{side}_vol_liters" for side in lab["sides"]]].to_numpy(dtype=float)
    mol = df[[f"{prefix}_{side}_moles" for side in lab["sides"]]].to_numpy(dtype=float)
    if not lab.get("apply_salt_moles", True):
        mol = np.zeros_like(mol)
    pore_volume = np.array(container_volumes_mL(lab), dtype=float) * ML_TO_M3 * porosity
    ground_area = lab["ground_area_cm2"] * CM2_TO_M2

    pulses = {}
    for t, v, m in zip(df.index, vol, mol):
        if not (v.any() or m.any()):
            continue
        step = int(np.searchsorted(step_times, t))
        pulses[step] = {"ds": v * L_TO_M3 / pore_volume, "dms": m / ground_area, "time": t}
    return pulses


def apply_pulse(soil: Any, ds: np.ndarray, dms: np.ndarray) -> None:
    """Add water (relative moisture) and salt (mol/m2) to each soil compartment.

    Moisture is capped at saturation; all added salt stays in the soil.
    """
    soil.s = np.minimum(soil.s + ds, 1.0)
    soil.MS = soil.MS + dms
    soil.cs = soil.MS / (soil.s * soil.N * soil.ZR)


def sap_flux_ground_basis(lab: Dict[str, Any]) -> pd.DataFrame:
    """Sap flux per side converted to a ground-area basis (um/s, same units as ``qs``).

    Sap velocity (mm/s) is multiplied by ``root_area_cm2`` / ground area.
    """
    df = _read_csv(lab, "sap_flux_file", "datetime")
    out = pd.DataFrame(index=df.index)
    areas = lab.get("root_area_cm2")
    if not areas:
        raise KeyError("lab.root_area_cm2 is required (cm2 per side)")
    for side in lab["sides"]:
        sapwood_cm2 = areas[side]
        out[side] = df[f"tree{lab['tree']}_{side}_vs"] * sapwood_cm2 / lab["ground_area_cm2"] * 1000
    return out

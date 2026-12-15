"""One-off: compare current midnight VWC depletion vs Berger_Soil daily totals."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
VWC_PATH = ROOT / "data/soil_data/vwc_data/vwc_processed.csv"
CAMPBELL_PATH = ROOT / "data/soil_data/QC/Combined_Data/Berger Hourly_Campbell_EC5_data_combined.csv"
BOARD9_PATH = ROOT / "data/soil_data/QC/Combined_Data/Berger Hourly Data Collection_Board_ID_9_combined.csv"

VOL = {"left": 2600.0, "right": 3900.0}
AREA_CM2 = 210.0
SHALLOW_VWC_CAL = (2.138593e-9, -1.486886e-5, 3.461576e-2, -2.669084e1)
ALT_D = -26.669084
LO, HI = pd.Timestamp("2026-07-20"), pd.Timestamp("2026-08-26")


def mv_to_vwc(mv: pd.Series, d: float | None = None) -> pd.Series:
    a, b, c, d0 = SHALLOW_VWC_CAL
    intercept = d0 if d is None else d
    return a * mv**3 + b * mv**2 + c * mv + intercept


def piecewise_vwc_graph(mv: np.ndarray | pd.Series) -> np.ndarray:
    mv = np.asarray(mv, dtype=float)
    return np.where(mv < 311, 0.0, 0.81 * ((4.5e-6 * mv**2) - (0.0028 * mv) + 0.43556))


def mask_after_zero(series: pd.Series, threshold: float = 0.0) -> pd.Series:
    s = pd.Series(series, dtype=float)
    return s.mask((s <= threshold).cummax())


def daily_vwc_depletion_mm(theta: pd.Series, volume_mL: float) -> pd.Series:
    at = theta.dropna().sort_index()
    at = at.loc[at.index == at.index.normalize()]
    at = at[~at.index.duplicated(keep="first")]
    if len(at) < 2:
        return pd.Series(dtype=float)
    scale = float(volume_mL) * 1e-6 / (AREA_CM2 * 1e-4) * 1000.0
    out: dict[pd.Timestamp, float] = {}
    for t0, v0 in at.items():
        t1 = t0 + pd.Timedelta(days=1)
        if t1 not in at.index:
            continue
        out[t0] = -float(at[t1] - v0) * scale
    return pd.Series(out, dtype=float)


def mm_to_mL(mm: pd.Series) -> pd.Series:
    return mm * AREA_CM2 * 0.1


def daily_vwc_drop(series: pd.Series) -> pd.Series:
    s = series.dropna().astype(float).sort_index().resample("1h").mean()
    drops = -s.diff().clip(upper=0)
    return drops.groupby(drops.index.normalize()).sum(min_count=1)


def side_loss_mL(df: pd.DataFrame, cols: list[str], volume_mL: float) -> pd.Series:
    drops = {c: daily_vwc_drop(df[c]) for c in cols if c in df.columns}
    drops = {k: v for k, v in drops.items() if len(v)}
    if not drops:
        return pd.Series(dtype=float)
    return pd.DataFrame(drops).mean(axis=1) * volume_mL


def summarize(a: pd.Series, b: pd.Series, name: str) -> None:
    both = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
    if both.empty:
        print(f"{name}: no overlap")
        return
    diff = both["b"] - both["a"]
    ratio = both["b"] / both["a"].replace(0, np.nan)
    print(f"\n=== {name} (n={len(both)} days) ===")
    print(f"  A mean={both['a'].mean():.1f}  B mean={both['b'].mean():.1f}")
    print(
        f"  B-A: mean={diff.mean():.1f}, median={diff.median():.1f}, "
        f"RMSE={np.sqrt((diff**2).mean()):.1f}"
    )
    print(f"  B/A: mean={ratio.mean():.3f}, median={ratio.median():.3f}")
    print(
        f"  period sum A={both['a'].sum():.0f}, B={both['b'].sum():.0f}, "
        f"B/A={both['b'].sum() / both['a'].sum():.3f}"
    )


def main() -> None:
    vwc = pd.read_csv(VWC_PATH, parse_dates=["datetime"]).set_index("datetime").sort_index()
    camp = pd.read_csv(CAMPBELL_PATH, encoding="cp1252")
    camp.columns = [re.sub(r"\s*(\[.*?\]|%)\s*$", "", c).strip() for c in camp.columns]
    camp["timestamp"] = pd.to_datetime(camp["timestamp"], format="%m/%d/%Y %H:%M")
    camp = camp.set_index("timestamp").sort_index().groupby(level=0).mean(numeric_only=True)
    board9 = pd.read_csv(BOARD9_PATH, encoding="cp1252")
    board9["datetime"] = pd.to_datetime(board9["datetime"], format="%m/%d/%Y %H:%M")
    board9 = board9.set_index("datetime").sort_index()
    board9 = board9.groupby(level=0).mean(numeric_only=True)

    vwc_berger = vwc.copy()
    mv_map = {"left": "soil2_vwc", "right": "soil3_vwc"}
    for side, mvcol in mv_map.items():
        mv = board9[mvcol].reindex(vwc.index)
        # Berger_Soil tree-1 shallow: 0.81 * cubic with intercept -26.66908
        vwc_berger[f"tree1_{side}_shallow"] = 0.81 * mv_to_vwc(mv, d=ALT_D)

    for side, col in (("left", "plant_1_left_deep"), ("right", "plant_1_right_deep")):
        raw = camp[col].reindex(vwc.index)
        mv = (raw - 19.53) / 0.035958
        vwc_berger[f"tree1_{side}_deep"] = pd.Series(piecewise_vwc_graph(mv), index=vwc.index)

    for col in (
        "tree1_left_shallow",
        "tree1_right_shallow",
        "tree1_left_deep",
        "tree1_right_deep",
    ):
        vwc_berger[col] = mask_after_zero(vwc_berger[col])

    vwc_w = vwc.loc[LO:HI]
    vwc_b = vwc_berger.loc[LO:HI]

    print(f"Window {LO.date()} to {HI.date()}")
    for side, depth in (
        ("left", "shallow"),
        ("left", "deep"),
        ("right", "shallow"),
        ("right", "deep"),
    ):
        c = f"tree1_{side}_{depth}"
        both = pd.concat([vwc_w[c], vwc_b[c]], axis=1).dropna()
        both.columns = ["cur", "berg"]
        print(
            f"{c}: cur mean={both.cur.mean():.3f}, berg mean={both.berg.mean():.3f}, "
            f"berg/cur={both.berg.mean() / both.cur.mean():.3f}, corr={both.cur.corr(both.berg):.3f}"
        )

    rows: list[dict] = []
    for side in ("left", "right"):
        vol = VOL[side]
        shallow_c = f"tree1_{side}_shallow"
        deep_c = f"tree1_{side}_deep"

        cur_sh_mL = mm_to_mL(daily_vwc_depletion_mm(vwc_w[shallow_c], vol))
        cur_dp_mL = mm_to_mL(daily_vwc_depletion_mm(vwc_w[deep_c], vol))
        cur_side_avg = pd.concat([cur_sh_mL, cur_dp_mL], axis=1).mean(axis=1)

        berg_agg_on_cur = side_loss_mL(vwc_w, [shallow_c, deep_c], vol)
        berg_full = side_loss_mL(vwc_b, [shallow_c, deep_c], vol)
        b_sh = mm_to_mL(daily_vwc_depletion_mm(vwc_b[shallow_c], vol))
        b_dp = mm_to_mL(daily_vwc_depletion_mm(vwc_b[deep_c], vol))
        berg_calib_cur_agg = pd.concat([b_sh, b_dp], axis=1).mean(axis=1)

        for day in cur_side_avg.index.union(berg_full.index).sort_values():
            rows.append(
                {
                    "date": day,
                    "side": side,
                    "current_side_avg_mL": cur_side_avg.get(day, np.nan),
                    "current_shallow_mL": cur_sh_mL.get(day, np.nan),
                    "berger_agg_on_current_theta_mL": berg_agg_on_cur.get(day, np.nan),
                    "berger_calib_current_agg_mL": berg_calib_cur_agg.get(day, np.nan),
                    "berger_full_mL": berg_full.get(day, np.nan),
                }
            )

    cmp = pd.DataFrame(rows)
    tot = cmp.groupby("date")[
        [
            "current_side_avg_mL",
            "current_shallow_mL",
            "berger_agg_on_current_theta_mL",
            "berger_calib_current_agg_mL",
            "berger_full_mL",
        ]
    ].sum(min_count=1)

    summarize(
        tot["current_side_avg_mL"],
        tot["berger_agg_on_current_theta_mL"],
        "Aggregation only (Berger hourly-drop sum on current theta)",
    )
    summarize(
        tot["current_side_avg_mL"],
        tot["berger_calib_current_agg_mL"],
        "Calibration only (Berger theta + midnight net)",
    )
    summarize(
        tot["current_side_avg_mL"],
        tot["berger_full_mL"],
        "Full Berger (calib + hourly drops) vs current side-avg midnight",
    )
    summarize(
        tot["current_shallow_mL"],
        tot["berger_full_mL"],
        "Full Berger vs current SHALLOW-only midnight",
    )

    sample = tot.dropna(subset=["current_side_avg_mL", "berger_full_mL"]).copy()
    sample["ratio_full"] = sample["berger_full_mL"] / sample["current_side_avg_mL"]
    sample["ratio_agg"] = sample["berger_agg_on_current_theta_mL"] / sample["current_side_avg_mL"]
    print("\nDaily L+R totals (mL):")
    print(sample.round(1).to_string())

    pos = sample[(sample["current_side_avg_mL"] > 0) & (sample["berger_full_mL"] > 0)]
    print(
        f"\nPositive days n={len(pos)}: mean full/current={pos['ratio_full'].mean():.3f}, "
        f"median={pos['ratio_full'].median():.3f}"
    )
    print(
        f"Agg-only on positive days: mean={pos['ratio_agg'].mean():.3f}, "
        f"median={pos['ratio_agg'].median():.3f}"
    )

    # Drydown-ish: skip irrigation/rewetting (midnight net <= 20 mL) and Aug-17 spike.
    clean = sample[
        (sample["current_side_avg_mL"] > 20)
        & (sample["berger_full_mL"] > 0)
        & (sample.index != pd.Timestamp("2026-08-17"))
    ].copy()
    print(f"\nClean drydown-ish days n={len(clean)}")
    print(
        f"  full/current: median={clean['ratio_full'].median():.2f}, "
        f"mean={clean['ratio_full'].mean():.2f}, "
        f"IQR={clean['ratio_full'].quantile(0.25):.2f}-{clean['ratio_full'].quantile(0.75):.2f}"
    )
    print(
        f"  agg-only/current: median={clean['ratio_agg'].median():.2f}, "
        f"mean={clean['ratio_agg'].mean():.2f}"
    )
    print(
        f"  period sum current={clean['current_side_avg_mL'].sum():.0f} mL, "
        f"Berger={clean['berger_full_mL'].sum():.0f} mL, "
        f"ratio={clean['berger_full_mL'].sum() / clean['current_side_avg_mL'].sum():.2f}"
    )
    calib_ratio = (
        clean["berger_calib_current_agg_mL"] / clean["current_side_avg_mL"]
    )
    print(
        f"  calib-only/current: median={calib_ratio.median():.2f}, "
        f"mean={calib_ratio.mean():.2f}"
    )


if __name__ == "__main__":
    main()

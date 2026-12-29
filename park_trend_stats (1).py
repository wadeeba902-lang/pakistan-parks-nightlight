"""
Trend statistics for the park night-light table exported from Earth Engine.

Google Colab steps:
  1. !pip install pymannkendall
  2. Upload the CSV exported by the Earth Engine script (Files panel on the left).
  3. Set CSV_PATH below (or the CSV_PATH environment variable) and run the cell.

Outputs (in OUT_DIR): trend_results.csv, ring_ranking.csv, one line chart per park,
and a bar chart ranking the parks.
"""
import glob
import os
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pymannkendall as mk
from scipy import stats

# One file, or a pattern that matches several (one CSV per park), e.g. "park_nightlight_zones_*.csv"
CSV_PATH = os.environ.get("CSV_PATH", "park_nightlight_zones_*.csv")
OUT_DIR = os.environ.get("OUT_DIR", "results")
MIN_YEARS = 8      # fewer yearly values than this gives an unreliable trend test
MIN_PIXELS = 4     # a zone with fewer valid pixels than this is too small for 500 m data
ALPHA = 0.05

# The VIIRS day/night band has a documented jump from January 2017, caused by a change in how
# NASA corrected for airglow (Coesfeld et al. 2020, Sensors 20(11):3287). That paper subtracts
# 0.15 nW/cm2/sr from data from 2017 onward. Set APPLY_STEP_CORRECTION = False to see the raw data.
APPLY_STEP_CORRECTION = True
STEP_YEAR = 2017
STEP_OFFSET = 0.15

ZONE_LABELS = {"0_inside": "Inside park", "1_0-5km": "0-5 km outside", "2_5-10km": "5-10 km outside"}
os.makedirs(OUT_DIR, exist_ok=True)

# 1. LOAD ---------------------------------------------------------------
frames = []
for path in sorted(glob.glob(CSV_PATH)):          # CSV_PATH may be a pattern such as "park_nightlight_zones_*.csv"
    frames.append(pd.read_csv(path).rename(columns={"mean": "radiance", "count": "pixels", "park_id": "wdpaid"}))
if not frames:
    raise SystemExit(f"No file matches CSV_PATH = {CSV_PATH!r}. Upload the CSV(s) and check the name.")
df = pd.concat(frames, ignore_index=True).drop_duplicates()
print(f"Read {len(frames)} file(s).")
if "park_id" in df.columns:                      # newer exports call the id column park_id
    df = df.rename(columns={"park_id": "wdpaid"})
if "wdpaid" not in df.columns:
    df["wdpaid"] = np.nan
# A blank id would make pandas silently drop every row when grouping, so fill it.
df["wdpaid"] = df["wdpaid"].astype("string").fillna("NA")
df["year"] = df["year"].astype(int)
if APPLY_STEP_CORRECTION:
    df["radiance"] = (df["radiance"] - STEP_OFFSET * (df["year"] >= STEP_YEAR)).clip(lower=0)
    print(f"Applied the {STEP_OFFSET} nW/cm2/sr correction to years >= {STEP_YEAR}.")
df = df.dropna(subset=["radiance"]).sort_values(["park", "wdpaid", "zone", "year"])
print(f"Loaded {len(df)} rows: {df['park'].nunique()} park(s), years {df['year'].min()}-{df['year'].max()}")


# 2. MANN-KENDALL + SEN'S SLOPE for every park x zone ----------------------
def bh_adjust(p):
    """Benjamini-Hochberg false-discovery-rate adjustment."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


rows = []
for (park, wid, zone), g in df.groupby(["park", "wdpaid", "zone"]):
    y = g.sort_values("year")["radiance"].to_numpy()
    row = {
        "park": park, "wdpaid": wid, "zone": zone, "years": len(y),
        "pixels": int(g["pixels"].max()), "mean_radiance": y.mean(),
        "first_year_radiance": y[0], "last_year_radiance": y[-1],
    }
    notes = []
    if row["pixels"] < MIN_PIXELS:
        notes.append("few pixels")
    if len(y) < MIN_YEARS:
        notes.append("too few years")
    elif np.ptp(y) == 0:
        notes.append("no variation (constant, probably dark)")
    else:
        r = mk.original_test(y)
        row.update(trend=r.trend, tau=r.Tau, p=r.p, sen_slope=r.slope)
        # percent per year makes dark and bright parks comparable
        row["pct_per_year"] = r.slope / y.mean() * 100 if y.mean() > 0.05 else np.nan
    row["note"] = "; ".join(notes)
    rows.append(row)

res = pd.DataFrame(rows)
if "p" in res:
    ok = res["p"].notna()
    res.loc[ok, "p_adj"] = bh_adjust(res.loc[ok, "p"])
    res["significant"] = res["p_adj"] < ALPHA
res.to_csv(os.path.join(OUT_DIR, "trend_results.csv"), index=False)

# 3. ARE THE RINGS BRIGHTENING FASTER THAN THE PARK INTERIOR? ------------------
comp = []
for (park, wid), g in df.groupby(["park", "wdpaid"]):
    wide = g.pivot_table(index="year", columns="zone", values="radiance")
    entry = {"park": park, "wdpaid": wid}
    if {"0_inside", "1_0-5km"}.issubset(wide.columns):
        d = wide.diff().dropna()
        try:
            entry["wilcoxon_p_ring1_vs_inside"] = stats.wilcoxon(d["1_0-5km"], d["0_inside"]).pvalue
        except ValueError:      # identical or empty differences
            entry["wilcoxon_p_ring1_vs_inside"] = np.nan
    comp.append(entry)
comp = pd.DataFrame(comp)

slopes = res.pivot_table(index=["park", "wdpaid"], columns="zone", values="sen_slope").reset_index()
ranking = slopes.merge(comp, on=["park", "wdpaid"], how="left")
if {"0_inside", "1_0-5km", "2_5-10km"}.issubset(ranking.columns):
    ranking["gradient_ring1>ring2>inside"] = (
        (ranking["1_0-5km"] > ranking["2_5-10km"]) & (ranking["2_5-10km"] > ranking["0_inside"])
    )
ranking = ranking.sort_values("1_0-5km", ascending=False) if "1_0-5km" in ranking else ranking
ranking.to_csv(os.path.join(OUT_DIR, "ring_ranking.csv"), index=False)

# 4. CHARTS ---------------------------------------------------------------
colors = {"0_inside": "#2e7d32", "1_0-5km": "#e65100", "2_5-10km": "#6a1b9a"}
for (park, wid), g in df.groupby(["park", "wdpaid"]):
    fig, ax = plt.subplots(figsize=(7, 4))
    for zone, gz in g.groupby("zone"):
        ax.plot(gz["year"], gz["radiance"], marker="o", label=ZONE_LABELS.get(zone, zone), color=colors.get(zone))
    ax.set_title(f"{park}: mean night-time radiance")
    ax.set_xlabel("Year")
    ax.set_ylabel("Radiance (nW/cm²/sr)")
    ax.legend()
    fig.tight_layout()
    slug = re.sub(r"\W+", "_", f"{park}_{wid}").strip("_")
    fig.savefig(os.path.join(OUT_DIR, f"timeseries_{slug}.png"), dpi=200)
    plt.close(fig)

if "1_0-5km" in ranking:
    top = ranking.dropna(subset=["1_0-5km"]).sort_values("1_0-5km")
    fig, ax = plt.subplots(figsize=(7, max(3, 0.4 * len(top))))
    ax.barh(top["park"], top["1_0-5km"], color="#e65100")
    ax.set_xlabel("Sen's slope in the 0-5 km ring (radiance per year)")
    ax.set_title("Which parks are brightening fastest at their edge?")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "ranking_ring1.png"), dpi=200)
    plt.close(fig)

# 5. SUMMARY ---------------------------------------------------------------
cols = [c for c in ["park", "zone", "trend", "tau", "sen_slope", "pct_per_year", "p", "p_adj", "note"] if c in res]
print(res[cols].round(3).to_string(index=False))
print(f"\nSaved results and charts to: {os.path.abspath(OUT_DIR)}")

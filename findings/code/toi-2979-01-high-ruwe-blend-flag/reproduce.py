#!/usr/bin/env python3
"""Standalone deterministic audit for TOI-2979.01 (TIC 311252710).
Recomputes risk flags strictly from results.json (no local paths, stdlib only).
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "results.json").read_text(encoding="utf-8"))

depth_ppm = float(DATA["depth_ppm"])
depth_pct = depth_ppm / 1e4
rp_over_rs = math.sqrt(depth_ppm / 1e6)
dur_per_pct = (float(DATA["duration_hours"]) / 24.0) / float(DATA["period_days"]) * 100.0
ruwe = float(DATA["gaia_ruwe"])
aen_mas = float(DATA["gaia_aen_mas"])
rv_err = float(DATA["gaia_rv_err_kms"])
n_bright = int(DATA["n_bright_neighbors_15arcsec_dg5"])

flags = []
if ruwe > 1.4:
    flags.append("EXTREME_GAIA_RUWE" if ruwe > 5.0 else "ELEVATED_GAIA_RUWE")
if aen_mas > 1.0:
    flags.append("HIGH_ASTROMETRIC_EXCESS_NOISE")
if rv_err > 2.0:
    flags.append("ELEVATED_GAIA_RV_ERR")
if rp_over_rs > 0.15:
    flags.append("DEEP_TRANSIT_OR_EB_SCALE")
if n_bright > 0:
    flags.append("BRIGHT_NEIGHBOR_IN_15ARCSEC")

out = {
    "target": DATA["target"],
    "depth_pct": round(depth_pct, 4),
    "rp_over_rs": round(rp_over_rs, 4),
    "duration_to_period_pct": round(dur_per_pct, 3),
    "ruwe": ruwe,
    "aen_mas": aen_mas,
    "rv_err_kms": rv_err,
    "n_bright_neighbors_15arcsec_dg5": n_bright,
    "risk_flags": flags,
    "verdict": "HIGH_BINARY_OR_BLEND_RISK" if len(flags) >= 3 else "MONITOR",
}
print(json.dumps(out, indent=2))

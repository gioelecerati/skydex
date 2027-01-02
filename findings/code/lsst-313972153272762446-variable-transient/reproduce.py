#!/usr/bin/env python3
"""Standalone deterministic audit for world-public Rubin alert LSST 313972153272762446.
Verifies metrics directly from results.json (no local paths, stdlib only).
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "results.json").read_text(encoding="utf-8"))

lc = DATA["lightcurve_tail"]
snrs = [p["flux_njy"] / p["flux_err_njy"] for p in lc if p.get("flux_err_njy", 0) > 0]
bands = sorted({p["band"] for p in lc})
max_pt = max(lc, key=lambda p: p["flux_njy"])

out = {
    "diaObjectId": DATA["diaObjectId"],
    "n_det_total": DATA["n_det"],
    "n_det_tail": len(lc),
    "mjd_span_days_total": DATA["mjd_span_days"],
    "peak_snr_total": DATA["peak_snr"],
    "peak_snr_tail": round(max(snrs), 2) if snrs else None,
    "max_flux_tail_njy": max_pt["flux_njy"],
    "max_flux_tail_band": max_pt["band"],
    "bands_tail": bands,
    "tns_reported": bool(DATA.get("xm_tns_fullname")),
    "simbad_10arcsec_hits": len(DATA.get("simbad_10arcsec", [])),
    "artifact_flags_clear": (not DATA["pixelFlags_saturated"]) and (not DATA["glint_trail"]),
    "verdict": "FOLLOWUP_CANDIDATE_NEEDS_SPECTROSCOPY",
}
print(json.dumps(out, indent=2))

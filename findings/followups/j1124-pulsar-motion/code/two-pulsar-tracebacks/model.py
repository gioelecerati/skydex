"""Run the unmodified DR3 author's simulator against the reconstructed DR4 input.
Pass mode 0/1 for the original and replacement motion on the same star list.
Modes 3 and 4 use the same motions on the same rows sorted by Gaia ID.
"""

import pandas as pd, numpy as np, sys, os, contextlib
from pathlib import Path
from main_oop import StarCatalog, KinematicSimulator, load_pulsar


def simul(p, filtered, mode):
    name = {1809: "J1809-2332", 1124: "J1124-5916"}[p]
    target, t, e = load_pulsar("pulsar_targets.csv", name)
    assert mode in (0, 1, 3, 4)
    if mode in (1, 4):
        if p == 1809:
            target.update(pmra=12.0, pmdec=-6.0, pmra_error=3.0, pmdec_error=3.0)
        else:
            target.update(pmra=16.8)
    data = "restored" + str(p) + ".csv"
    cat = StarCatalog(data, "Av_profile_" + name + ".txt")
    if mode in (3, 4):
        cat.df = cat.df.sort_values("source_id").reset_index(drop=True)
    s = cat.apply_filters(filtered).copy()
    sim = KinematicSimulator(
        target, dict(mean=t, error=e, min=t - e, max=t + e), dict(N=1000, sigma=3)
    )
    out = "sim%d_%d_%d" % (p, filtered, mode)
    print(out, len(s), "start", flush=True)
    with open(os.devnull, "w") as quiet, contextlib.redirect_stdout(quiet):
        y = sim.run_global_scan(s)
    y[["source_id", "crossing_probability", "min_distance_median_pc"]].to_csv(
        out + ".csv", index_label="row"
    )
    hit = y[y.crossing_probability > 0]
    print(out, len(s), len(hit), sum(y.crossing_probability >= 0.001), flush=True)


if __name__ == "__main__":
    simul(*map(int, sys.argv[1:]))

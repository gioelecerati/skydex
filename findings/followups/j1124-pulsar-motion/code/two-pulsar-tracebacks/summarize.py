"""Tabulate predecessor results separately from the 10 pc test."""

from pathlib import Path
import pandas as pd

rows = []
for i in sorted(Path(".").glob("sim*_?_?.csv")):
    p, filtered, mode = map(int, i.stem[3:].split("_"))
    s = pd.read_csv(i)
    tag = "archive" if mode in (0, 1) else "sorted"
    update = mode in (1, 4)
    hit = s.crossing_probability
    rows.append([p, filtered, tag, update, len(s), sum(hit > 0), sum(hit >= 0.001)])
pd.DataFrame(
    rows, columns="field filtered order updated n nonzero at_least_0p1pct".split()
).to_csv("legacy.csv", index=False)
results = []
for mode in (0, 1, 3, 4):
    s = pd.read_csv(f"peaks{mode}.csv")
    ids = [int(x) for x in Path("fig4ids.txt").read_text().split()]
    for i in ids:
        v = s.loc[s.source_id == i].iloc[0]
        results.append(
            [
                mode,
                i,
                v.crossing_probability,
                v.peak_probability,
                v.kinematic_age,
                v.at67900,
            ]
        )
pd.DataFrame(
    results, columns="mode source_id initial_fraction peak peak_years at67900".split()
).to_csv("legacy-ten.csv", index=False)

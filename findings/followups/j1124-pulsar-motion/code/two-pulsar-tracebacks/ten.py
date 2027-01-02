"""Independent follow-up of every J1809-2332 source printed in Bravo et al. Figure 4."""

from paths import *
from pathlib import Path


def compare():
    s = pd.read_csv("figure4.csv")
    assert s.source_id.tolist() == list(
        map(int, Path("fig4ids.txt").read_text().split())
    )
    assert s.passed.all() and len(s) == 10 and (s.rho1 <= 0.5).all()
    assert round(s.abs_G.iloc[0], 2) == 1.79 and round(s.color.iloc[0], 2) == -0.17
    p = 1809
    center, (t, dt), (d, sd), _, pms = P[p]
    result = nominal(s, p)
    z = normal(15, 991)
    X, V = star(s, center, z)
    for m, pm in zip(["old", "new"], pms):
        result[m + "_fraction"] = score(
            X, V, z, np.maximum(t + dt * z[9], 0), pm, d, sd
        ).mean(axis=1)
    return result


if __name__ == "__main__":
    a = compare()
    print(
        a[
            ["source_id", "old_proj", "new_proj", "old_fraction", "new_fraction"]
        ].to_string(index=False)
    )
    a.to_csv("ten_results.csv", index=False)

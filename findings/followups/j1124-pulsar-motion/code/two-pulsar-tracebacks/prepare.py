"""Join the reconstructed cones to Gaia and repeat the color and magnitude cuts.
Run from this script's directory after fetching the two cone and two restored inputs."""

from pathlib import Path
import numpy as np, pandas as pd, extinction
from astropy.coordinates import SkyCoord
import hashlib
import astropy.units as u

root = Path(".")
names = {1809: "J1809-2332", 1124: "J1124-5916"}
coords = {
    1809: (272.210935, -23.084226, 272.212348, -23.426106, 1.756995),
    1124: (171.180763, -59.265272, 171.144237, -59.265272, 1.181033),
}


def apply(s, name):
    d, av = np.loadtxt(root / f"Av_profile_{name}.txt").T
    A = np.interp(1 / s.parallax, d, av)
    g, b, r = extinction.fitzpatrick99(np.array([5822.39, 5035.75, 7619.96]), 1.0, 3.1)
    s["Av"] = A
    s["abs_G"] = s.phot_g_mean_mag - 10 + 5 * np.log10(s.parallax) - g * A
    bp_rp = s.bp_rp if "bp_rp" in s else s.phot_bp_mean_mag - s.phot_rp_mean_mag
    s["color"] = bp_rp - (b - r) * A
    s["passed"] = (s.abs_G < 5) & (s.color < 1)
    return s


def checksum(a):
    return hashlib.sha256(
        "".join(f"{i}\n" for i in sorted(a.source_id)).encode()
    ).hexdigest()


def run(p):
    name = names[p]
    ra, dec, ra1, dec1, upper = coords[p]
    wide = pd.read_csv("cone%d.csv" % p)
    # The wide download gives BP minus RP directly. Only the difference enters the color calculation.
    s = apply(pd.read_csv("restored%d.csv" % p), name)
    pos = SkyCoord(s.ra, s.dec, unit="deg")
    s["rho0"] = pos.separation(SkyCoord(ra, dec, unit="deg")).deg
    s["rho1"] = pos.separation(SkyCoord(ra1, dec1, unit="deg")).deg
    assert s.rho0.max() <= 0.5 and s.parallax.max() <= upper and s.source_id.is_unique
    assert (s.parallax / s.parallax_error).min() > 5
    keep = (
        SkyCoord(wide.ra, wide.dec, unit="deg")
        .separation(SkyCoord(ra1, dec1, unit="deg"))
        .deg
        <= 0.5
    )
    m = apply(
        wide[keep & (wide.parallax <= upper)].copy().sort_values("source_id"), name
    )
    m.to_csv("recentered%d.csv" % p, index=False)
    common = s[s.source_id.isin(m.source_id)]
    assert set(common[common.passed].source_id) == (
        set(s[s.passed].source_id) & set(m[m.passed].source_id)
    )
    if p == 1809:
        ids = [int(i) for i in Path("fig4ids.txt").read_text().split()]
        f = s.set_index("source_id").loc[ids].reset_index()
        assert f.passed.all()
        f.to_csv("figure4.csv", index=False)
        print(
            f[["source_id", "rho0", "rho1", "abs_G", "color"]]
            .round(5)
            .to_string(index=False)
        )
    print(
        name,
        len(s),
        s.passed.sum(),
        len(m),
        m.passed.sum(),
        len(common),
        common.passed.sum(),
    )
    return [
        [name, k, len(j), j.passed.sum(), checksum(j), checksum(j[j.passed])]
        for k, j in [("earlier", s), ("recentered", m), ("shared", common)]
    ]


if __name__ == "__main__":
    rows = run(1809) + run(1124)
    r = apply(pd.read_csv("third.csv"), "J1809-1943")
    rows.append(
        [
            "J1809-1943",
            "earlier",
            len(r),
            r.passed.sum(),
            checksum(r),
            checksum(r[r.passed]),
        ]
    )
    pd.DataFrame(
        rows, columns="pulsar center rows filtered rows_sha256 filtered_sha256".split()
    ).to_csv("selection.csv", index=False)

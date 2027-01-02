"""Replay the central calculation from the two supplied Gaia rows and verify field summaries."""

from pathlib import Path
import os

os.chdir(Path(__file__).resolve().parent)
from paths import *
from astropy.coordinates import SkyCoord
import astropy.units as u

pair = pd.read_csv("pair.csv")
assert list(pair.source_id) == [4066590282746401152, 5339170881903707136]
f = pd.read_csv("focus.csv")
for i, p in enumerate([1809, 1124]):
    s = pair.iloc[[i]]
    c, (age, dt), (d, sd), _, pms = P[p]
    z = normal(16, 8013)
    X, V = star(s, c, z)
    out = []
    for label, m in zip(["old", "new"], pms):
        a = score(X, V, z, np.maximum(0, age + dt * z[9]), m, d, sd).mean()
        records = f[
            (f.pulsar == p)
            & (f.center == "Table1")
            & (f.motion == label)
            & (f.age == "age_draw")
            & (f.model == "d")
        ]
        assert len(records) == 1 and np.isclose(
            a, records["mean"].item(), atol=5e-6, rtol=0.003
        )
        out.append(a)
    print(p, "age-marginalized geometric overlap (%)", np.round(np.array(out) * 100, 6))
    print(
        "Change in projected center (pc)",
        np.linalg.norm(np.subtract(pms[0][:2], pms[1][:2])) * AS * age * d,
    )
    if i == 0:
        # Independent sky geometry with Astropy rectilinear space motion.
        def sky(r, b, e, n, dist):
            x = SkyCoord(
                ra=r * u.deg,
                dec=b * u.deg,
                pm_ra_cosdec=e * u.mas / u.yr,
                pm_dec=n * u.mas / u.yr,
                distance=dist * u.pc,
                radial_velocity=0 * u.km / u.s,
            )
            return SkyCoord(
                x.cartesian.without_differentials()
                - (x.velocity * (67900 * u.yr)).to_cartesian(),
                frame="icrs",
            )

        q = s.iloc[0]
        target = sky(q.ra, q.dec, q.pmra, q.pmdec, 1000 / q.parallax)
        rr = np.array([target.separation(sky(*c, *m[:2], d)).radian * d for m in pms])
        print("Fixed peak epoch projected separations (pc)", rr)
        assert np.allclose(rr, [1.94132, 11.90957], atol=0.001)
        assert 8 < out[0] / out[1] < 8.5
a = pd.read_csv("summary.csv")
b = pd.read_csv("turnover.csv")
for r in b.itertuples():
    g = a[
        (a.field == r.field)
        & (a.radius == r.radius)
        & (a.selection == r.selection)
        & (a.rotation == 0)
    ]
    assert g[g.motion == "old"].above_0p1pct.item() == r.both + r.lose
    assert g[g.motion == "new"].above_0p1pct.item() == r.both + r.gain
assert (
    a[
        (a.radius == 1)
        & (a.motion == "old")
        & (a.selection == "all")
        & (a.rotation == 0)
    ].n.sum()
    == 236373
)
print("Summary arithmetic and paired check passed")

from ten import compare

ten = compare()
stored = pd.read_csv("ten_results.csv")
assert np.array_equal(ten.source_id, stored.source_id)
assert np.allclose(ten.new_fraction, stored.new_fraction, rtol=0.001)
assert np.allclose(ten.old_fraction, stored.old_fraction, rtol=0.001)
assert (ten.new_fraction < ten.old_fraction).all()
assert (ten.old_proj < 10).all() and (ten.new_proj > 10).sum() == 7
a = pd.read_csv("selection.csv").set_index(["pulsar", "center"])
for p, n, k in [
    ("J1809-2332", 24131, 18810),
    ("J1124-5916", 30529, 19163),
    ("J1809-1943", 19940, 14788),
]:
    assert tuple(a.loc[(p, "earlier"), ["rows", "filtered"]]) == (n, k)
    if p != "J1809-1943":
        rank = pd.read_csv("order" + p[1:5] + ".csv").zero_based_rank
        assert np.array_equal(np.sort(rank), np.arange(n))
        common = a.at[(p, "shared"), "filtered"]
        print(
            p,
            "exit and enter",
            k - common,
            a.at[(p, "recentered"), "filtered"] - common,
        )
print("Ten-source check and selection table accounting passed")

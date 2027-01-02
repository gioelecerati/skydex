"""Cross-check the J1809 result by a direct 11-variate brute-force draw, no quadrature."""

import numpy as np, pandas as pd
from itertools import combinations
from scipy.special import ndtr
from paths import P, AS, K, score
from astropy.coordinates import SkyCoord
import astropy.units as u

s = pd.read_csv("pair.csv").iloc[0]
names = "ra dec parallax pmra pmdec".split()
err = np.array([s[k + "_error"] for k in names])
matrix = np.eye(5)
for i, j in combinations(range(5), 2):
    matrix[i, j] = matrix[j, i] = s[names[i] + "_" + names[j] + "_corr"]
L = np.linalg.cholesky(err[:, None] * err * matrix)


def vec(ra, dec, dist, pmra, pmdec, vr, t):
    a = np.radians(ra)
    b = np.radians(dec)
    x = dist - vr * t * K
    y = -dist * pmra * t * AS
    z = -dist * pmdec * t * AS
    return np.array(
        [
            (x * np.cos(b) - z * np.sin(b)) * np.cos(a) - np.sin(a) * y,
            (x * np.cos(b) - z * np.sin(b)) * np.sin(a) + np.cos(a) * y,
            x * np.sin(b) + z * np.cos(b),
        ]
    )


rng = np.random.default_rng(81663)
count = np.zeros(2, dtype=int)
n = 0
for run in range(40):
    z = rng.normal(size=(11, 100000))
    a, b, c, e, f = L @ z[:5]
    dt = 68 + z[9] * 5
    D = 1700 + 430 * z[10]
    good = (D > 0) & (s.parallax + c > 0) & (dt > 0)
    n += good.sum()
    x = vec(
        s.ra + a / 3.6e6 / np.cos(np.radians(s.dec)),
        s.dec + b / 3.6e6,
        1000 / (s.parallax + c),
        s.pmra + e,
        s.pmdec + f,
        30 * z[5],
        dt,
    )
    for i, (mu, nu, se, sn) in enumerate(P[1809][-1]):
        y = vec(*P[1809][0], D, mu + se * z[6], nu + sn * z[7], 100 * z[8], dt)
        count[i] += np.sum(good & (np.sum((x - y) ** 2, axis=0) <= 100))
a = pd.read_csv("focus.csv")
for i, m in enumerate(["old", "new"]):
    frac = count[i] / n
    p = a[
        (a.pulsar == 1809)
        & (a.center == "Table1")
        & (a.model == "d")
        & (a.motion == m)
        & (a.age == "age_draw")
    ]["mean"].iloc[0]
    print(m, n, count[i], frac, p, (frac - p) / np.sqrt(p * (1 - p) / n))
    assert abs(p - frac) < 4 * np.sqrt(p * (1 - p) / n)
# Exact centered stationary test
p = score(
    np.array([[[1700.0]], [[0.0]], [[0.0]]]),
    np.zeros((3, 1, 1)),
    np.zeros((10, 1)),
    0,
    (0, 0, 0, 0),
    1700,
    430,
)
assert abs(p.item() - (2 * ndtr(10 / 430) - 1) / ndtr(1700 / 430)) < 1.0e-12
print("Stationary test passed")

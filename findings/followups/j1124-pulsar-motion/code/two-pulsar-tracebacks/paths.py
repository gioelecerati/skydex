"""Trace Gaia sources and two pulsars in right-handed Cartesian ICRS. pc, kyr, mas/yr."""

import numpy as np, pandas as pd
from scipy.special import ndtr, ndtri
from scipy.stats import qmc
from itertools import combinations

AS = np.deg2rad(1 / 3600)
K = 1.0227121650537077e-3  # pc per kyr per km/s
# Table 1 coordinates, nominal age, d in pc, parallax mas and proper motion pairs (east,north,sigma e,sigma n).
P = {
    1809: (
        (272.46, -23.54),
        (68.0, 5.0),
        (1700, 430),
        (0.59, 0.15),
        ((12.1, -24.1, 2.2, 4.5), (12.0, -6.0, 3.0, 3.0)),
    ),
    1124: (
        (171.16, -59.27),
        (2.0, 0.5),
        (6250, 780),
        (0.16, 0.02),
        ((-16.8, -12.0, 5.2, 3.2), (16.8, -12.0, 5.2, 3.2)),
    ),
}


def basis(ra, dec):
    a, b = np.deg2rad(ra), np.deg2rad(dec)
    ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    return np.array(
        [[ca * cb, sa * cb, sb], [-sa, ca, 0 * ca], [-ca * sb, -sa * sb, cb]]
    )


def star(s, center, z):
    # Shape 3 by n by samples, finally in the pulsar's local (line of sight,east,north) basis.
    cols = "ra dec parallax pmra pmdec".split()
    err = np.stack([s[c + "_error"].values for c in cols], axis=-1)
    R = np.tile(np.eye(5), (len(s), 1, 1))
    for i, j in combinations(range(5), 2):
        R[:, i, j] = R[:, j, i] = s[cols[i] + "_" + cols[j] + "_corr"]
    L = np.linalg.cholesky(R) * err[:, :, None]
    dra, ddec, dp, dpmra, dpmdec = np.moveaxis(L @ z[:5], 1, 0)
    ra = s.ra.values[:, None]
    dec = s.dec.values[:, None]
    u, v, w = basis(ra, dec)
    d = 1000 / np.maximum(s.parallax.values[:, None] + dp, 1.0e-8)
    # sky errors in mas, tangential basis rotates with RA and Dec. First-order position shift (<1 mas typical)
    u = u + (v * dra + w * ddec) * AS / 1000
    vel = (s.pmra.values[:, None] + dpmra) * v + (s.pmdec.values[:, None] + dpmdec) * w
    vr = (
        s.radial_velocity.fillna(0).values[:, None]
        + s.radial_velocity_error.fillna(30).values[:, None] * z[5]
    )
    project = lambda x: np.einsum("ij,jkm->ikm", basis(*center), x)
    return project(u * d), project(vel * d * AS + u * vr * K)


def score(X, V, z, t, pm, d0, sd, rot=0, model="d", R=10.0):
    # Integrate out the unknown pulsar distance exactly within the encounter sphere.
    a, b = pm[0] + pm[2] * z[6], pm[1] + pm[3] * z[7]
    for _ in range(rot):
        a, b = -b, a
    x, y, zs = X - V * t
    x = x + 100 * K * z[8] * t
    j, k = -a * AS * t, -b * AS * t
    A = 1 + j * j + k * k
    D = (x + j * y + k * zs) / A
    h2 = R**2 - ((x - D) ** 2 + (y - j * D) ** 2 + (zs - k * D) ** 2)
    r = np.sqrt(np.maximum(h2, 0) / A)
    lo = np.maximum(D - r, 1e-12)
    hi = np.maximum(D + r, 1e-12)
    if model == "plx":
        lo, hi = 1000 / hi, 1000 / lo
    return (ndtr((hi - d0) / sd) - ndtr((lo - d0) / sd)) / ndtr(d0 / sd)


def normal(power, seed):
    return ndtri(qmc.Sobol(10, scramble=True, seed=seed).random_base2(power).T)


def nominal(s, pid):
    center, (age, _), (distance, _), _, pms = P[pid]
    X, V = star(s, center, np.zeros((10, 1)))
    x, y, z = (X - V * age)[:, :, 0]
    result = {
        "source_id": s.source_id.values,
        "theta": np.rad2deg(np.arctan2(np.hypot(X[1], X[2]), X[0]))[:, 0],
    }
    for name, pm in zip(["old", "new"], pms):
        j, k = -pm[0] * AS * age, -pm[1] * AS * age
        result[name + "_proj"] = 1000 * np.hypot(y / x - j, z / x - k) * distance / 1000
        result[name + "_sep3d"] = np.sqrt(
            (x - distance) ** 2 + (y - j * distance) ** 2 + (z - k * distance) ** 2
        )
    return pd.DataFrame(result)

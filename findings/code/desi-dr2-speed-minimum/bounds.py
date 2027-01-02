"""Python 3.10+ and NumPy. Optional argument: directory with both original txt files."""
from pathlib import Path
from statistics import NormalDist
from urllib.request import urlopen
import hashlib
import io
import sys
import numpy as np

BASE = "https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/"
def read(part, digest):
    name = "desi_gaussian_bao_ALL_GCcomb_" + part + ".txt"
    if len(sys.argv) > 1 and sys.argv[1] != "--chart":
        raw = (Path(sys.argv[1]) / name).read_bytes()
    else:
        with urlopen(BASE + name, timeout=30) as response:
            raw = response.read()
    assert hashlib.sha256(raw.strip()).hexdigest() == digest
    return io.BytesIO(raw.strip())

table = np.loadtxt(read("mean", "3b83e5ac3a34d857bf3b08379be42b7fea5c4724a578093df19617d2f1518692"), dtype=str, skiprows=1)
C = np.loadtxt(read("cov", "026c799b3e8897f21c4650efc8178b210045703b260e9441fbbe7ced78adbdd4"))
# Select by label because the last pair is reversed.
ix = [0] + np.flatnonzero(table[:, 2] == "DH_over_rs").tolist()
z, d = table[ix, :2].astype(float).T
assert table[0, 2] == "DV_over_rs"
assert np.allclose(z, [.295, .51, .706, .934, 1.321, 1.484, 2.33])
scale = 1 + z
scale[0] = (z[0] * np.log1p(z[0])**2 / (1 + z[0]))**(-1/3)
y = d * scale
V = C[np.ix_(ix, ix)] * np.outer(scale, scale)
v = V.diagonal()
assert (v > 0).all() and np.array_equal(V, np.diag(v))
print("z, normalized BAO, sigma")
print(np.c_[z, y, np.sqrt(v)])
if "--chart" in sys.argv:
    np.savetxt("radial.csv", np.c_[z[1:], y[1:], np.sqrt(v[1:])],
               delimiter=",", header="z,U,sigma", comments="", fmt="%.8f")
critical = NormalDist().inv_cdf(.975)  # two one-sided limits
def lower(m, s2, b, t2):
    # Invert the normal pivot (m - r*b)/sqrt(s2 + r^2*t2).
    k = critical**2
    assert b > critical*np.sqrt(t2)
    r = (m*b - critical*np.sqrt(s2*b*b + t2*m*m - k*s2*t2))/(b*b - k*t2)
    assert abs((m-r*b)/np.sqrt(s2+r*r*t2)-critical) < 1e-10
    return r

rows = []
weights = []
print("omit, pooled, SE, middle/low-z-anchor test Z (M-B), M/B lower, M/U_high lower")
for omit in range(6):
    w = 1/v
    w[[0, -1, omit]] = 0
    w /= w.sum()
    weights.append(w)
    m, s2 = w@y, w@V@w
    limits = [lower(m, s2, y[j], v[j]) for j in (0,-1)]
    rows.append(limits)
    print(z[omit] if omit else "none", m, np.sqrt(s2), (m-y[0])/np.sqrt(s2+v[0]), *limits)
print("one arbitrary middle bin, simultaneous lower limits", np.min(rows[1:], axis=0))
# Independent null check: coasting, constant U. Insert a spurious high value
# in the most heavily weighted bin. The deletion minimum should control size.
rng = np.random.default_rng(20270102)
W = np.array(weights)
for shift in (0, 10):
    sample = rng.normal(33., np.sqrt(v), size=(100000, 7))
    sample[:, 3] += shift*np.sqrt(v[3])
    pooled = sample @ W.T
    var = (W**2)@v
    reject = np.stack([(pooled-sample[:, [j]]) > critical*np.sqrt(var+v[j])
                       for j in (0,6)], axis=2)
    print("shift, either naive, either robust", shift, reject[:,0].any(1).mean(),
          reject[:,1:].all(1).any(1).mean())

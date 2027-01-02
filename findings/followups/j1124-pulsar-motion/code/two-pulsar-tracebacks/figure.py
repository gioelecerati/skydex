from paths import *
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Circle
from matplotlib.ticker import PercentFormatter
from pathlib import Path
import os

os.chdir(Path(__file__).resolve().parent)
p = pd.read_csv("pair.csv")
s = p.loc[p.source_id == 4066590282746401152]
pos, vel = star(s, P[1809][0], np.zeros((10, 1)))
t = 67.9
d = 1700
r = pos[:, 0, 0] - t * vel[:, 0, 0]
q = d * r[1:] / r[0]
old, new = [-d * AS * t * np.array(pm[:2]) for pm in P[1809][-1]]
a = pd.read_csv("scan.csv")
b = a.pivot(index="kyr", columns="motion", values="mean").reset_index() * [1, 100, 100]
b.round(6).to_csv("age-profile.csv", index=False)
ink = "#112C43"
sub = "#455C70"
orange = "#AE480B"
blue = "#006D7F"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": sub,
        "ytick.color": sub,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#adc0cb",
    }
)
fig = plt.figure(figsize=(12, 6.6), facecolor="white")
fig.text(
    0.055,
    0.913,
    "J1809−2332  |  The published stellar alignment weakens",
    fontsize=20,
    weight="bold",
)
fig.text(
    0.055,
    0.85,
    "Tracing Gaia DR4 4066590282746401152 back toward the supernova site",
    fontsize=13,
    color=sub,
)
ax = fig.add_axes([0.07, 0.205, 0.38, 0.54])
bx = fig.add_axes([0.578, 0.205, 0.38, 0.54])
ax.set_title(
    "Sky projection at 67,900 years", loc="left", fontsize=13, weight="bold", pad=14
)
ax.set_aspect("equal")
ax.set_xlim(8, -21)
ax.set_ylim(-8, 25)
ax.set_xlabel("East offset (pc)")
ax.set_ylabel("North offset (pc)")
for c, m in [(orange, old), (blue, new)]:
    ax.add_patch(Circle(m, 10, facecolor=c, alpha=0.072, linewidth=0))
    ax.add_patch(Circle(m, 10, facecolor="none", ec=c, lw=1.65))
    ax.scatter(*m, c=c, s=42, zorder=4)
ax.scatter(*q, marker="*", s=165, c=ink, zorder=6)
ax.annotate(
    "Star",
    q,
    xytext=(2, 19.6),
    ha="center",
    weight="bold",
    arrowprops=dict(arrowstyle="-", color=ink, shrinkB=6),
)
ax.annotate(
    "Earlier",
    old,
    xytext=(-11, 17.1),
    color=orange,
    ha="center",
    weight="bold",
    arrowprops=dict(arrowstyle="-", color=orange, shrinkB=5),
)
ax.annotate(
    "Updated",
    new,
    xytext=(-11, -1),
    color=blue,
    ha="center",
    weight="bold",
    arrowprops=dict(arrowstyle="-", color=blue, shrinkB=5),
)
ax.plot([0], [0], marker="+", ms=9, color=ink)
ax.text(-2.1, -3, "Pulsar\ntoday", ha="center", fontsize=9)
bx.set_title(
    "Modeled chance of a 3D pass within 10 pc",
    loc="left",
    fontsize=13,
    weight="bold",
    pad=14,
)
bx.set_xlim(63, 73)
bx.set_ylim(0, 1.62)
bx.set_xticks(np.arange(63, 74, 2))
bx.set_yticks(np.arange(0, 1.6, 0.3))
bx.yaxis.set_major_formatter(PercentFormatter(100, decimals=1))
bx.set_xlabel("Lookback time (thousand years)")
bx.grid(axis="y", color="#dde7ed", lw=0.7)
bx.axvline(67.9, ls=":", color=sub, lw=1)
for c, m, l, off in [
    (orange, "old", "Earlier", 0.073),
    (blue, "new", "Updated", 0.105),
]:
    bx.plot(b.kyr, b[m], lw=2.7, color=c)
    val = b[m][np.isclose(b.kyr, 67.9)].iloc[0]
    bx.scatter(67.9, val, s=38, color=c, zorder=4)
    bx.text(68.18, val + off, l + "  %.2f%%" % val, color=c, weight="bold")
fig.text(
    0.055,
    0.083,
    "The circles have 10 pc radii at 1.70 kpc. The 3D calculation includes distance and velocity uncertainties.",
    color=sub,
    fontsize=10.4,
)
fig.text(
    0.055,
    0.042,
    "Independent sensitivity test using Gaia DR4, Bravo et al. Table 1 and Dinsmore & Romani (2026). A close pass alone cannot establish companionship.",
    color=sub,
    fontsize=9.1,
)
fig.savefig("alignment.png", dpi=145)

"""Three figures, drawn only from the attached CSV and JSON files."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parent
read = lambda n: pd.read_csv(R / (n + '.csv'))
blue, orange, ink, soft = '#257de0', '#f47230', '#1f2a33', '#66737d'
plt.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#b9c3ca', 'text.color': ink,
                     'axes.labelcolor': ink, 'xtick.color': soft, 'ytick.color': soft, 'axes.titleweight': 'bold', 'axes.titlesize': 11,
                     'axes.axisbelow': True, 'legend.frameon': False, 'legend.fontsize': 9})


def panels(title, ratios=(1, 1)):
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.6), layout='constrained', gridspec_kw=dict(width_ratios=ratios))
    fig.suptitle('TIC 102075319: ' + title, fontsize=14, fontweight='bold')
    for a in axs:
        a.grid(axis='y', color='#e8ecef')
    return axs


def save(name):
    plt.savefig(R / (name + '.webp'), dpi=126, pil_kwargs={'quality': 90})
    plt.close()


e, c, g, r = read('events'), read('curve'), read('forecast'), json.loads((R / 'results.json').read_text())
po = r['mean_outer_period_d']['map_0']
a, b = panels('eclipses run early and late every 45.6 days')
for k, color, mark, label in [(0, blue, 'o', 'Primary'), (1, orange, 's', 'Secondary')]:
    x = e[e.secondary == k]
    a.scatter(x.outer_phase, x.linear_oc_min, color=color, marker=mark, s=13, alpha=.7, linewidths=0, label=label, zorder=2)
a.plot(c.outer_phase, c.triple_min, color=ink, lw=1.8, label='Triple, best draw', zorder=3)
a.plot(c.outer_phase, c.dynamical_min, color=soft, lw=1.5, ls='--', label='Pull of the third star alone', zorder=3)
a.set(title='300 TESS eclipses, 2019–2026, folded', xlabel=f'Outer orbit, in turns of {po:.2f} days', ylabel='Offset from linear clock (min)', ylim=(e.linear_oc_min.min() - .2, e.linear_oc_min.max() + 1.2), xlim=(0, 1))
a.legend(ncol=2, loc='upper center', columnspacing=1.2, handletextpad=.5)
s = g[g.map_btjd < g.map_btjd.iloc[0] + 240]
b.fill_between(s.map_btjd, s.draws16_minus_linear_min, s.draws84_minus_linear_min, color=blue, alpha=.3, lw=0, label='Middle 68% of 128 draws')
b.plot(s.map_btjd, s.map_minus_linear_min, color=ink, lw=1.3, label='Best draw (MAP)')
b.axhline(0, color=soft, lw=1, ls=':', label='Linear clock')
b.set(title='Primary eclipse forecast, January to August 2027', xlabel='BTJD (days)', ylabel='Offset from linear clock (min)', ylim=(s.draws16_minus_linear_min.min() - .2, s.draws84_minus_linear_min.max() + .9))
b.legend(ncol=2, loc='upper center')
save('clock')

v, k, V = read('velocities'), read('velocity_curve'), r['rvs']
v = v[v.valid == 1]
lit = read('literature_rv').iloc[0]
a, b = panels('velocities the fit never used', (1.6, 1))
a.fill_between(k.outer_phase, k.draws16, k.draws84, color=blue, alpha=.3, lw=0, label='Middle 68% of 128 draws')
a.plot(k.outer_phase, k.map_star_C, color=blue, lw=1.5, label='Bright third star, best draw')
a.plot(k.outer_phase, k.mirror_pair_centre, color=soft, lw=1.3, ls='--', label='If the third star were dark')
a.errorbar(v.outer_phase, v.radial_velocity, v.radial_velocity_error, fmt='o', color=ink, ms=4, lw=1, label='39 Gaia visits')
a.errorbar(((lit.btjd_start + lit.btjd_end) / 2 - 2980.259685508685) / po % 1, lit.radial_velocity, lit.radial_velocity_error, fmt='D', color=orange, ms=8, mec='white', label='GALAH, 2015', zorder=4)
a.set(title='Measured against predicted velocity', xlabel=f'Outer orbit, in turns of {po:.2f} days', ylabel='Velocity (km/s)', ylim=(-105, 155), xlim=(0, 1))
a.legend(ncol=2, loc='upper center')
bars = [('Third star dark\n(mirror orbit)', V['dark_tertiary_mirror']['chi2'], soft), ('Constant velocity', V['constant']['chi2'], soft), ('Pair runs backward\n(retrograde)', V['retrograde']['chi2'], orange),
        ('Bright third star,\nbest draw', V['triple_map_0']['chi2'], blue)]
y = np.arange(4)[::-1]
b.grid(False)
b.barh(y, [x[1] for x in bars], color=[x[2] for x in bars], height=.6)
for i, x in zip(y, bars):
    b.text(x[1] * 1.1, i, f'{x[1]:,.0f}', va='center', fontweight='bold')
b.axvline(38, color=ink, lw=1.3, ls=':')
b.text(40, 3.48, 'perfect: about 38', fontsize=9, color=soft)
b.set_yticks(y, [x[0] for x in bars])
b.set(xscale='log', xlim=(25, 20000), ylim=(-.5, 3.8), title='Misfit of 39 visits (lower is better)', xlabel='χ², log scale')
save('velocities')

s, q = read('period_scan'), read('qlp_clock')
a, b = panels('three data sets, one period, and a clock error', (1.25, 1))
for name, color, label, lw in [('eclipses_qlp_clock', '#b9c3ca', 'Eclipses with the wrong QLP clocks', 1.2), ('eclipses', blue, 'Eclipse times', 1.2), ('astrometry', orange, 'Gaia positions', 1.2), ('velocities', ink, 'Gaia velocities (withheld)', 1.2)]:
    a.plot(s.P_out, s[name] / s[name].median(), color=color, lw=lw, label=label)
a.axvline(po, color=soft, lw=1, ls=':')
a.set(xscale='log', yscale='log', ylim=(.04, 5), xlim=(20, 200), title='Outer period, each data set on its own', xlabel='Trial period (days)', ylabel='Misfit (1 = typical period)')
a.set_xticks([20, 30, 45.6, 80, 120, 200], ['20', '30', '45.6', '80', '120', '200'])
a.set_yticks([.05, .1, .2, .5, 1], ['0.05', '0.1', '0.2', '0.5', '1'])
a.minorticks_off()
a.legend(loc='upper center', ncol=2, columnspacing=1.2)
for n, color in ((100, blue), (101, orange)):
    x = q[q.sector == n]
    b.scatter(x.t_mid_btjd, x.qlp_minus_rebuilt_s, color=color, s=22, edgecolors='white', linewidths=.5, label=f'Sector {n}')
b.axhline(0, color=soft, lw=1, ls=':')
b.set(title='QLP eclipse times run early', xlabel='BTJD (days)', ylabel='QLP time minus rebuilt time (s)', ylim=(-280, 30))
b.legend(loc='lower left')
save('periods')

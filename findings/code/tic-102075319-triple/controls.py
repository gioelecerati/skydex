"""Refit the comparison models. Same priors, noise terms and data as the sampler. About ten minutes on 6 cores. Results: controls.json, period_scan.csv.
Name one model on the command line to redo only that one."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import audit as a
from audit import R, f, IX

MODEL = dict(triple_polished=f.orbit, retrograde_refitted=f.orbit, ltte_refitted=a.ltte_orbit, linear_clock=a.straight_clock)
CLOCK = a.JITTERS
# Least-squares solutions with the pair running backwards: M_A to h_in, in the order of fit_triple.NAMES,
# but with the photocenter size as a share of the outer orbit and the full inner inclination. Six noise and node values are added below.
BACKWARD = [[.7512, .6424, .9695, .3256, 3.8230, -.1242, -.1442, -67.6606, 89.2316, 121.4701, -179.0149, 91.6178, -.0002, -.0005],
            [.6841, .5939, .9421, .3330, 3.8229, -.1119, -.1492, -67.4872, 88.7670, 121.5380, -179.4712, 91.6930, -.0002, -.0005],
            [.5885, .5193, .8292, .3470, 3.8231, -.1483, -.0867, -70.6003, 90.1451, 121.1385, 178.9589, 89.0830, -.0002, -.0004]]


def search(job):
    """Simplex search along the principal axes of the posterior, restarted until it stops improving."""
    name, p, free, rounds, evals = job
    f.setup(R)
    k = [IX[x] for x in free]
    d = pd.concat([pd.read_csv(R / f'draws{i}.csv') for i in range(2)])
    d = d[d.node == 0][f.names].to_numpy()[:, k]
    L = np.linalg.cholesky(np.cov(d.T) + 1e-14 * np.eye(len(k))) if len(k) > 3 else np.diag([.3] * len(k))

    def cost(x):
        q = p.copy()
        q[k] = p[k] + L @ x
        if not np.isfinite(f.log_prior(q)):
            return 1e9
        try:
            sky, mids, sep = MODEL[name](q)
            if np.max(sep) > q[0] + q[1]:
                return 1e9
            v = -a.split(q, sky, mids, sep)[0]['lnP']
        except (ValueError, f.rebound.Escape, f.rebound.Encounter, f.rebound.Collision):
            return 1e9
        return v if np.isfinite(v) else 1e9
    x, last = np.zeros(len(k)), np.inf
    for i in range(rounds):
        simplex = np.vstack([x, x + np.diag(np.full(len(k), .8 if i % 2 == 0 else -.5))])
        o = minimize(cost, x, method='Nelder-Mead', options=dict(initial_simplex=simplex, maxfev=evals, xatol=1e-4, fatol=1e-4, adaptive=True))
        x = o.x
        if last - o.fun < .01:
            break
        last = o.fun
    q = p.copy()
    q[k] = p[k] + L @ x
    return name, -o.fun, q


def scan(periods):
    f.setup(R)
    return a.period_scan(periods)


def main():
    f.setup(R)
    diag = json.loads((R / 'diagnostics.json').read_text())
    p = a.vector(diag['modes']['0']['MAP'])
    free = [k for k in f.names if k != 'node_u']
    jobs = [('triple_polished', p, free, 4, 2000)]
    for x in BACKWARD:
        q = np.r_[x, .03, .05, .1, .0009, .03, .25]
        q[IX['di_in']] = x[IX['di_in']] - x[IX['i_out']]
        q[IX['photo_AU']] *= f.outer_axis(q)
        jobs.append(('retrograde_refitted', q, free, 4, 2000))
    loose = p.copy()
    loose[[IX[k] for k in CLOCK]] = .6, .3, .3
    jobs.append(('linear_clock', loose, CLOCK, 8, 800))
    # The plain Kepler orbit needs the mean outer period.
    for po in (45.60, 45.634, 45.67):
        for c in (.65, .85):
            q = p.copy()
            q[IX['lnP_out']], q[IX['M_C']] = np.log(po), c
            jobs.append(('ltte_refitted', q, free, 25, 5000))
    if len(sys.argv) > 1:
        jobs = [j for j in jobs if j[0] == sys.argv[1]]
    best = {}
    with ProcessPoolExecutor(6) as pool:
        work = [pool.submit(search, j) for j in jobs]
        base = 2815.
        grid = np.unique(np.r_[1 / np.arange(1 / 200, 1 / 10, 1 / (8 * base)), np.arange(45.2, 46.1, .005)])
        table = pd.concat(pool.map(scan, np.array_split(grid, 12)), ignore_index=True)
        table.to_csv(R / 'period_scan.csv', index=False, lineterminator='\n')
        print([(k, round(table.P_out[table[k].idxmin()], 3), round(table[k].min(), 1), round(table[k].median(), 1)) for k in table if k != 'P_out'], flush=True)
        for w in work:
            name, value, q = w.result()
            print(name, round(value, 3), {k: round(float(x), 4) for k, x in zip(f.names, q)}, flush=True)
            if name not in best or value > best[name][0]:
                best[name] = (value, q)
    file = R / 'controls.json'
    data = json.loads(file.read_text())
    data.update({k: dict(zip(f.names, map(float, q))) for k, (_, q) in best.items()})
    file.write_text(json.dumps(data, indent=2) + '\n', newline='\n')


if __name__ == '__main__':
    sys.dont_write_bytecode = True
    main()

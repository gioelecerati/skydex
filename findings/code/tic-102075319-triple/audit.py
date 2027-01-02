"""Recompute every headline number from the measurements, saved draws and saved control fits. No sampling."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.optimize import minimize_scalar
import fit_triple as f

R = Path(__file__).resolve().parent
KMS = 149597870.7 / 86400
LIGHT = 499.004784 / 86400   # days per AU
FIRST, LAST = 1320, 2342     # primary cycles that cover 2027 to 2029
N_DRAWS = 64                 # posterior draws per ensemble in the forecast and velocity spreads
IX = f.IX
JITTERS = ['jitter_min', 'sector_min', 'split_min']


def vector(d):
    """Sampled parameters from a saved draw. Angles go back into the prior's ranges, because the run stored them unwrapped."""
    p = np.array([d[k] for k in f.names], float)
    for k, low in (('Omega_fold', 32.), ('lambda_mid', -243.), ('dnode', -180.)):
        p[IX[k]] = low + (p[IX[k]] - low) % 360
    return p


def count(h):
    """Cycle number, with the secondary half a cycle later, as in the fit."""
    h = np.asarray(h)
    return h // 2 + (h % 2) * f.PHASE


def terms(h):
    h = np.asarray(h)
    return np.c_[np.ones(len(h)), count(h) - f.shape, h % 2]


def predict(p, halfcycles, light=True, accurate=False):
    """The fit's own eclipse integration for any half-cycles: times (days from T, no clock terms) and separations (solar radii).
    light=False leaves out the light travel time of the pair, so only the gravitational effect of the third star remains."""
    keep = {k: getattr(f, k) for k in ('tg', 'u', 'v', 'cycles', 'sec', 'obs', 'passes', 'LIGHT_MIN')}
    h = np.asarray(halfcycles)
    when = h * f.P / 2
    order = np.argsort(when)
    try:
        f.tg, f.u, f.v = np.array([]), np.array([]), np.array([])
        f.cycles, f.sec, f.obs = h, h % 2, np.zeros(len(h))
        f.passes = [order[when[order] < 0][::-1], order[when[order] >= 0]]
        f.LIGHT_MIN = f.LIGHT_MIN if light else 0.
        return f.orbit(p, accurate)[1:]
    finally:
        for k, x in keep.items():
            setattr(f, k, x)


def plain_fit(y, X=None):
    """Least squares with the formal errors only. Minutes in, chi-square, rms (s), coefficients and residuals out."""
    X = f.norm_t if X is None else X
    w = 1 / f.errt
    b = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
    r = y - X @ b
    return dict(chi2=float(np.sum((r * w)**2)), rms_s=float(60 * np.mean(r * r)**.5), coefficients=b.tolist()), r


def flat(y):
    """A prediction (minutes) with its own best clock removed."""
    return plain_fit(y)[1]


# ---- Light travel time only: two fixed Kepler orbits, no perturbation of the pair by the third star ----
def kepler(t, po, e, w, i, node, M0, t0, a):
    """Relative position (north, east, receding) in AU. Angles in radians."""
    M = M0 + 2 * np.pi * (np.asarray(t) - t0) / po
    E = M + e * np.sin(M)
    for _ in range(12):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    X, Y = x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)
    return np.array([X * np.cos(node) - Y * np.sin(node) * np.cos(i), X * np.sin(node) + Y * np.cos(node) * np.cos(i), Y * np.sin(i)])


def ltte_orbit(p):
    """Same parameters and light shares as the fit, but both orbits stay fixed. The outer period is then the plain mean period,
    about 0.09 d shorter than the osculating period of the three-body fit. Separations are constant."""
    a, b, c = p[:3]
    M = a + b + c
    beta, node, _ = f.sky_node(p)
    po, e, w, _, M0 = f.elements(p)
    io, dn, di = [np.radians(p[IX[k]]) for k in ('i_out', 'dnode', 'di_in')]
    node, ii = np.radians(node), io + di
    ei, wi = f.inner(p)
    size = (a + b + c)**(1 / 3) * (po / 365.2568983)**(2 / 3)
    outer = lambda t: kepler(t, po, e, np.radians(w), io, node, M0, f.TMID, size)
    small = ((a + b) * (f.P / 365.2568983)**2)**(1 / 3)
    fE = -np.pi / 2 - wi
    E0 = 2 * np.arctan(np.sqrt((1 - ei) / (1 + ei)) * np.tan(fE / 2))
    near = kepler(f.tg, f.P, ei, wi, ii, node + dn, E0 - ei * np.sin(E0), f.T, small)
    far = outer(f.tg)
    AB = -c / M * far
    fb = (1 - beta) * b**4 / (a**4 + b**4)
    photo = (1 - beta - fb) * (AB - b / (a + b) * near) + fb * (AB + a / (a + b) * near) + beta * (a + b) / M * far
    sky = f.v * photo[0] + f.u * photo[1]
    t = count(f.cycles) * f.P
    mids = t - c / M * outer(f.T + t)[2] * LIGHT
    return sky, mids, np.full(len(t), small * abs(np.cos(ii)) / f.RSUN)


def straight_clock(p):
    """No third star in the timing at all. The sky orbit stays."""
    sky, _, sep = ltte_orbit(p)
    return f.orbit(p)[0], count(f.cycles) * f.P, sep


def split(p, sky, mids, sep):
    """ln L of times, sky and depths, and ln prior. The sum is the quantity the sampler used."""
    jit = [p[IX[k]] for k in JITTERS]
    ct, chi, _, _ = f.timing_cost(mids, *jit)
    ca, chi_a, _, _, res = f.astro_cost(sky, p)
    depth, pair = f.depth_term(sep, p)
    prior = f.log_prior(p) + f.log_jacobian(p) - .5 * (max(0, f.sky_node(p)[0] - (1 - f.COLOUR * pair)) / .04)**2
    y = (f.obs - f.T - mids) * 1440
    plain = plain_fit(y)[0]
    L = -.5 * (ct + ca) + depth
    return dict(P_out=float(np.exp(p[IX['lnP_out']])), lnL_timing=-.5 * ct, lnL_sky=-.5 * ca, lnL_depth=depth, lnL=L, ln_prior=prior, lnP=L + prior,
                timing_chi2=plain['chi2'], timing_rms_s=plain['rms_s'], timing_chi2_model_weighted=chi, sky_chi2=chi_a, sky_rms_mas=res.std(),
                jitter_min=jit[0], sector_min=jit[1], split_min=jit[2]), y, res


def light_only(p):
    """The light delay of the three-body orbit itself on a straight clock: the same path of the third star, no gravitational shifts."""
    sky, mids, sep = f.orbit(p)
    return sky, count(f.cycles) * f.P + mids - predict(p, f.cycles, light=False)[0], sep


def gravity_only(p):
    sky, _, sep = f.orbit(p)
    return sky, predict(p, f.cycles, light=False)[0], sep


def period_scan(periods):
    """Chi-square of a free circular orbit at each trial period, for each data set on its own. Formal errors. 'qlp_clock' repeats the
    eclipse test with the original QLP time stamps in sectors 100 and 101."""
    rv = pd.read_csv(R / 'rvs_check.csv')
    rv = rv[rv.valid == 1]
    q = pd.read_csv(R / 'qlp_clock.csv').set_index('halfcycle').qlp_minus_rebuilt_s
    raw = (f.obs - f.T - count(f.cycles) * f.P) * 1440
    shifted = raw + pd.Series(f.cycles).map(q).fillna(0).values / 60
    cs = lambda t, P: np.c_[np.cos(2 * np.pi * (t - f.T) / P), np.sin(2 * np.pi * (t - f.T) / P)]

    def chi(y, X, e):
        r = y / e - (X / e[:, None]) @ np.linalg.lstsq(X / e[:, None], y / e, rcond=None)[0]
        return float(r @ r)
    rows = []
    for P in periods:
        k, g, v = cs(f.obs, P), cs(f.tg, P), cs(rv.btjd_tdb.values, P)
        rows.append((P, chi(raw, np.c_[f.norm_t, k], f.errt), chi(shifted, np.c_[f.norm_t, k], f.errt),
                     chi(f.y, np.c_[f.D, f.pf, f.u[:, None] * g, f.v[:, None] * g], f.err),
                     chi(rv.radial_velocity.values, np.c_[np.ones(len(v)), v], rv.radial_velocity_error.values)))
    return pd.DataFrame(rows, columns=['P_out', 'eclipses', 'eclipses_qlp_clock', 'astrometry', 'velocities'])


# ---- Withheld velocities ----
def velocities(p, t):
    """Receding velocities (km/s) of A, B, C and of the pair's centre, from the three-body integration."""
    t = np.asarray(t)
    out = np.empty((len(t), 4))
    a, b, c = p[:3]
    _, node, _ = f.sky_node(p)
    po, e, w, _, M0 = f.elements(p)
    io, dn, di = [np.radians(p[IX[k]]) for k in ('i_out', 'dnode', 'di_in')]
    ei, wi = f.inner(p)

    def start(sign, pin):
        s = f.rebound.Simulation()
        s.units = ('day', 'AU', 'Msun')
        s.integrator = 'whfast'
        s.dt = sign * pin / f.STEPS
        s.ri_whfast.corrector = f.CORR
        s.ri_whfast.safe_mode = 0
        s.add(m=a)
        s.add(m=b, e=ei, omega=wi, P=pin, inc=io + di, Omega=np.radians(node) + dn, f=-np.pi / 2 - wi)
        s.add(m=c, P=po, e=e, inc=io, Omega=np.radians(node), omega=np.radians(w), M=M0 + 2 * np.pi * (f.T - f.TMID) / po)
        s.move_to_com()
        return s
    pin = f.calibrate(start, a, b, po)
    for side in (-1, 1):
        s = start(side, pin)
        ids = np.flatnonzero((t - f.T) * side >= 0)
        for k in ids[np.argsort(abs(t[ids] - f.T))]:
            s.integrate(t[k] - f.T)
            s.synchronize()
            A, B, C = [q.vz * KMS for q in s.particles]
            out[k] = A, B, C, (a * A + b * B) / (a + b)
    return out.T


def fixed_orbit_velocity(p, t):
    """Receding velocity (km/s) of the third star on the fixed Kepler orbit of ltte_orbit."""
    a, b, c = p[:3]
    po, e, w, _, M0 = f.elements(p)
    z = lambda x: kepler(x, po, e, np.radians(w), np.radians(p[IX['i_out']]), 0., M0, f.TMID, f.outer_axis(p))[2]
    t = np.asarray(t)
    return (a + b) / (a + b + c) * (z(t + .01) - z(t - .01)) / .02 * KMS


def mean_period(p):
    """Mean outer period (days) of the three-body orbit over the data range, from the repeat of the third star's velocity."""
    t = np.linspace(f.tg.min(), f.obs.max(), 1500)
    v = velocities(p, t)[2]

    def misfit(P):
        x = 2 * np.pi * (t - f.T) / P
        X = np.c_[np.ones(len(t)), np.cos(x), np.sin(x), np.cos(2 * x), np.sin(2 * x)]
        r = v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
        return r @ r
    grid = np.linspace(45.4, 45.9, 51)
    best = grid[np.argmin([misfit(P) for P in grid])]
    return float(minimize_scalar(misfit, bounds=(best - .02, best + .02), method='bounded', options=dict(xatol=1e-7)).x)


def score(y, e, pred, scale=False):
    """Chi-square and ln L with a free constant offset, formal errors. With noise, one extra Gaussian scatter term is fitted as well."""
    X = np.c_[np.ones(len(y)), pred] if scale else np.ones((len(y), 1))
    target = y if scale else y - pred

    def fit(s):
        w = 1 / np.sqrt(e**2 + s * s)
        b = np.linalg.lstsq(X * w[:, None], target * w, rcond=None)[0]
        r = (target - X @ b) * w
        return float(r @ r), float(-.5 * (r @ r) + np.log(w).sum() - .5 * len(y) * np.log(2 * np.pi)), b
    chi, lnL, b = fit(0.)
    s = np.r_[0., np.geomspace(.1, 60, 600)]
    best = max(s, key=lambda k: fit(k)[1])
    out = dict(chi2=chi, dof=len(y) - X.shape[1], chi2_per_dof=chi / (len(y) - X.shape[1]), lnL=lnL, offset_km_s=float(b[0]), rms_km_s=float(np.std(target - X @ b)),
               extra_noise_km_s=float(best), lnL_with_extra_noise=fit(best)[1])
    if scale:
        out['scale'] = float(b[1])
    return out


def rv_audit(maps, mirror, retro, ltte, draws):
    rv = pd.read_csv(R / 'rvs_check.csv')
    assert len(rv) == 40 and int(rv.valid.sum()) == 39
    ok = rv.valid.values == 1
    t, y, e = rv.btjd_tdb.values, rv.radial_velocity.values, rv.radial_velocity_error.values
    test = lambda v, **k: score(y[ok], e[ok], v[ok], **k)
    v0, v1, vm, vr = [velocities(p, t) for p in (*maps, mirror, retro)]
    out = dict(epochs=40, valid=39, constant=test(0 * y), triple_map_0=test(v0[2]), triple_map_1=test(v1[2]), triple_map_0_free_size=test(v0[2], scale=True),
               dark_tertiary_mirror=test(vm[3]), retrograde=test(vr[2]))
    vl = fixed_orbit_velocity(ltte, t)
    out['ltte_refitted'] = test(vl)
    many = [velocities(p, t)[2] for p in draws]
    chi = [test(v)['chi2'] for v in many]
    out['triple_draws_chi2'] = dict(zip(('q16', 'q50', 'q84'), np.percentile(chi, [16, 50, 84]).tolist()))
    out['triple_draws_size'] = dict(zip(('q16', 'q50', 'q84'), np.percentile([test(v, scale=True)['scale'] for v in many], [16, 50, 84]).tolist()))
    # Do the leftovers follow the 1.08 d motion of the pair, as blended lines would make them?
    r = (y - v0[2] - out['triple_map_0']['offset_km_s'])[ok]
    swing = (v0[0] - v0[3])[ok]
    X = np.c_[np.ones(len(r)), swing] / e[ok][:, None]
    b = np.linalg.lstsq(X, r / e[ok], rcond=None)[0]
    out['blend_test'] = dict(chi2=float(np.sum((r / e[ok] - X @ b)**2)), share_of_star_A_motion=float(b[1]), worst_visit_chi2=float(np.max((r / e[ok])**2)))
    keep = np.argsort(-(r / e[ok])**2)[1:]
    out['without_worst_visit'] = score(y[ok][keep], e[ok][keep], v0[2][ok][keep])
    for k, v in (('map_star_C', v0[2]), ('map_pair_centre', v0[3]), ('map_star_A', v0[0]), ('map_star_B', v0[1]), ('mirror_pair_centre', vm[3]), ('retrograde_star_C', vr[2]), ('ltte_star_C', vl)):
        rv[k] = v
    # Archival GALAH velocity. Only the date is public in the table we read, so the whole UT day is allowed.
    g = pd.read_csv(R / 'literature_rv.csv').iloc[0]
    day = np.linspace(g.btjd_start, g.btjd_end, 9)
    offset = lambda v: out_offset(v, t, y, e, ok)
    pred = np.array([velocities(p, day)[2] + offset(v) for p, v in zip([maps[0], *draws], [v0[2], *many])])
    out['galah'] = dict(measured=float(g.radial_velocity), error=float(g.radial_velocity_error), map_range=[float(pred[0].min()), float(pred[0].max())],
                        draws16=float(np.percentile(pred[1:], 16)), draws84=float(np.percentile(pred[1:], 84)), constant_from_gaia=out['constant']['offset_km_s'],
                        mirror_range=(lambda v: [float(v.min()), float(v.max())])(velocities(mirror, day)[3] + offset(vm[3])))
    return out, rv


def out_offset(v, t, y, e, ok):
    w = 1 / e[ok]**2
    return float(np.sum(w * (y[ok] - v[ok])) / w.sum())


def sample(i, n=N_DRAWS):
    c = pd.read_csv(R / f'draws{i}.csv')
    return c.iloc[np.linspace(0, len(c) - 1, n, dtype=int)]


def compute():
    f.setup(R)
    diag = json.loads((R / 'diagnostics.json').read_text())
    saved = {k: vector(v) for k, v in json.loads((R / 'controls.json').read_text()).items()}
    maps = [vector(diag['modes'][i]['MAP']) for i in '01']
    for i, p in enumerate(maps):
        assert abs(f.posterior(p)[0] - diag['modes'][str(i)]['MAP_logp']) < 1e-4
    p = maps[0]
    S = {}
    whole = f.orbit(p)
    S['triple_map_0'], y_triple, al = split(p, *whole)
    S['triple_map_1'] = split(maps[1], *f.orbit(maps[1]))[0]
    for k, model in (('triple_polished', f.orbit), ('mirror_best_draw', f.orbit), ('retrograde_refitted', f.orbit), ('ltte_refitted', ltte_orbit), ('linear_clock', straight_clock)):
        S[k] = split(saved[k], *model(saved[k]))[0]
    light, gravity = light_only(p), gravity_only(p)
    S['light_delay_only_same_orbit'] = split(p, *light)[0]
    S['gravity_only_same_orbit'] = split(p, *gravity)[0]

    raw = (f.obs - f.T - count(f.cycles) * f.P) * 1440
    line, lin_r = plain_fit(raw)
    scan = pd.read_csv(R / 'period_scan.csv')
    best = {k: dict(P_out=float(scan.P_out[scan[k].idxmin()]), chi2=float(scan[k].min()), typical_chi2=float(scan[k].median())) for k in scan if k != 'P_out'}
    for k, x in best.items():
        assert abs(period_scan([x['P_out']])[k].iloc[0] / x['chi2'] - 1) < 1e-6
    shifts = pd.read_csv(R / 'qlp_clock.csv').groupby('sector').qlp_minus_rebuilt_s
    clock = {str(s): dict(eclipses=len(x), first_s=float(x.iloc[:4].median()), last_s=float(x.iloc[-4:].median()), median_s=float(x.median())) for s, x in shifts}

    # Size of each effect at the measured eclipses, with its own best clock removed
    n = count(f.cycles) * f.P
    parts = {k: flat(x * 1440) for k, x in dict(light_travel=light[1] - n, dynamical=gravity[1] - n, together=whole[1] - n).items()}
    size = {k: dict(peak_to_peak_s=60 * np.ptp(x), rms_s=60 * x.std()) for k, x in parts.items()}

    events = pd.read_csv(R / 'eclipses.csv').sort_values('halfcycle').reset_index(drop=True)
    events['err_min'] = f.errt
    events['linear_oc_min'] = lin_r
    events['triple_residual_min'] = plain_fit(y_triple)[1]
    events['ltte_refitted_residual_min'] = plain_fit((f.obs - f.T - ltte_orbit(saved['ltte_refitted'])[1]) * 1440)[1]
    for k, x in parts.items():
        events[k + '_min'] = x
    events['separation_Rsun'] = whole[2]
    gaia = pd.read_csv(R / 'gaia_transits.csv')
    err = np.sqrt(f.err**2 + p[IX['AL_jitter_mas']]**2)
    X = np.c_[f.D, f.pf]
    none = f.y - X @ np.linalg.lstsq(X / err[:, None], f.y / err, rcond=None)[0]
    sky = pd.DataFrame(dict(transit_id=gaia.transit_id, btjd=f.tg, err=f.err, no_orbit_residual_mas=none, triple_residual_mas=al))

    # Calendar: the best clock of the best draw, and every other draw with its own stored clock terms
    b = line['coefficients']
    mean = f.timing_cost(whole[1], *[p[IX[k]] for k in JITTERS])[2]

    def calendar(h):
        lin = f.T + count(h) * f.P + terms(h) @ b / 1440
        mids, sep = predict(p, h)
        best_t = f.T + mids + terms(h) @ mean / 1440
        return pd.DataFrame(dict(halfcycle=h, linear_btjd=lin, map_btjd=best_t, map_minus_linear_min=(best_t - lin) * 1440, map_separation_Rsun=sep))
    forecast = calendar(2 * np.arange(FIRST, LAST))
    date = Time(forecast.map_btjd.values + 2457000, format='jd', scale='tdb').iso
    forecast.insert(0, 'cycle', forecast.halfcycle // 2)
    forecast.insert(1, 'date_tdb', [x[:16] for x in date])
    forecast = forecast[np.isin([x[:4] for x in date], ['2027', '2028', '2029'])].drop(columns='halfcycle').reset_index(drop=True)
    hp = 2 * forecast.cycle.values
    rows = [r for i in range(2) for _, r in sample(i).iterrows()]
    draws, seps = [], []
    for r in rows:
        a, s = predict(vector(r), hp)
        draws.append(r.T0_btjd + a + count(hp) * (r.P_in - f.P))
        seps.append(s / (r.M_A + r.M_B))
    for k, x in zip((16, 50, 84), np.percentile((np.array(draws) - forecast.linear_btjd.values) * 1440, [16, 50, 84], axis=0)):
        forecast[f'draws{k}_minus_linear_min'] = x
    limit = dict(map_first=float(forecast.map_separation_Rsun.iloc[0]), map_last=float(forecast.map_separation_Rsun.iloc[-1]),
                 largest_over_mass_sum=float(np.max(seps)), measured_max=float(events.separation_Rsun.max()))

    # One smooth curve over outer phase for the figure and the interactive chart
    phase = np.linspace(0, 1, 81)
    po = mean_period(p)
    fold = lambda t: ((np.asarray(t) - f.T) / po) % 1
    near = np.arange(-4 * 43, 4 * 43)
    c = calendar(near)
    smooth = lambda x: np.array([np.average(x, weights=np.exp(-.5 * (((fold(c.map_btjd) - q + .5) % 1 - .5) / .012)**2)) for q in phase])
    whole_near, dyn_near = [flat_like((predict(p, near, light=k)[0] - count(near) * f.P) * 1440, near) for k in (True, False)]
    curve = pd.DataFrame(dict(outer_phase=phase, triple_min=smooth(whole_near), dynamical_min=smooth(dyn_near)))
    events['outer_phase'] = fold(events.t_mid_btjd)
    chart = pd.concat([pd.DataFrame(dict(outer_phase=events.outer_phase, primary_oc_min=events.linear_oc_min.where(events.secondary == 0),
                                         secondary_oc_min=events.linear_oc_min.where(events.secondary == 1), err_min=events.err_min)),
                       curve[['outer_phase', 'triple_min']]], ignore_index=True).round(6)

    every = [vector(r) for r in rows]
    rvs, vel = rv_audit(maps, saved['mirror_best_draw'], saved['retrograde_refitted'], saved['ltte_refitted'], every)
    off = rvs['triple_map_0']['offset_km_s']
    day = f.T - 46 * po + np.linspace(0, 1, 121) * po
    shape = np.array([velocities(q, day)[2] for q in every])
    vcurve = pd.DataFrame(dict(outer_phase=(day - day[0]) / po, map_star_C=velocities(p, day)[2] + off, draws16=np.percentile(shape, 16, axis=0) + off, draws84=np.percentile(shape, 84, axis=0) + off,
                               mirror_pair_centre=velocities(saved['mirror_best_draw'], day)[3] + rvs['dark_tertiary_mirror']['offset_km_s']))
    vel['outer_phase'] = fold(vel.btjd_tdb)
    ias = f.orbit(p, True)[1]
    periods = dict(map_0=po, map_1=mean_period(maps[1]), **dict(zip(('draws16', 'draws50', 'draws84'), np.percentile([mean_period(q) for q in every[::4]], [16, 50, 84]).tolist())))
    stats = dict(scores=S, mean_outer_period_d=periods, effect_size=size, linear_clock=dict(chi2=line['chi2'], rms_s=line['rms_s'], period_d=f.P + b[1] / 1440), qlp_clock=clock, period_scan=best, rvs=rvs, separation=limit,
                 mutual_deg=dict(map_0=float(f.mutual(p)), retrograde_refitted=float(f.mutual(saved['retrograde_refitted']))), whfast_vs_ias15_s=float(86400 * abs(ias - whole[1]).max()),
                 primary_forecast_rows=len(forecast), sky_rms_no_orbit_mas=float(none.std()))
    return stats, dict(events=events, sky=sky, velocities=vel, velocity_curve=vcurve, forecast=forecast, curve=curve, chart=chart)


def flat_like(y, h):
    """Remove a straight clock with a free secondary offset, equal weights."""
    X = terms(h)
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def plain(x):
    if isinstance(x, dict):
        return {k: plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    return x.item() if isinstance(x, np.generic) else x


if __name__ == '__main__':
    stats, tables = compute()
    (R / 'results.json').write_text(json.dumps(plain(stats), indent=2, allow_nan=False) + '\n', newline='\n')
    for k, t in tables.items():
        t.to_csv(R / (k + '.csv'), index=False, lineterminator='\n')

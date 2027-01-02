"""Offline checks of files, convergence, scores, controls, withheld velocities and forecasts. Needs no network and runs no sampling."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
source = Path(__file__).resolve().parent / 'zenodo'
if source.is_dir():
    sys.path.insert(0, str(source))
import hashlib
from audit import R, compute, plain, vector, np, pd, json, f
from chains import extract

assert __debug__ and f.rebound.__version__ == '4.4.10' and f.emcee.__version__ == '3.1.6'
manifest = json.loads((R / 'checksums.json').read_text())
for name, digest in manifest.items():
    assert hashlib.sha256((R / name).read_bytes()).hexdigest() == digest, name
for x in R.iterdir():
    if x.suffix in ('.py', '.md', '.csv', '.json'):
        raw = x.read_bytes()
        assert b'\r' not in raw and b'\xef\xbb\xbf' not in raw, x.name
full = (R / 'README.md').exists()
if full:
    from PIL import Image
    extract()
    for name in ('clock', 'velocities', 'periods'):
        assert (R / (name + '.webp')).stat().st_size < 150000
        with Image.open(R / (name + '.webp')) as im:
            assert im.format == 'WEBP' and im.width >= 1000
            im.load()

# Convergence exactly as the documents state it
diag = json.loads((R / 'diagnostics.json').read_text())
assert diag['converged'] is False and diag['cross_ensemble_converged'] is True
assert [diag['modes'][i]['converged'] for i in '01'] == [True, False]
a = pd.read_csv(R / 'agreement.csv').set_index('parameter')
assert len(a) == 38 and a.index[a.sampled].tolist() == f.names
over = lambda k: {i: round(v, 3) for i, v in a[k].items() if v >= 1.05}
assert over('cross_rhat') == {} and a.cross_rhat.idxmax() == 'sector_min' and round(a.cross_rhat.max(), 4) == 1.0495
assert over('walker_split_rhat_0') == {} and a.walker_split_rhat_0.idxmax() == 'node' and round(a.walker_split_rhat_0.max(), 3) == 1.035
assert over('walker_split_rhat_1') == dict(sector_min=1.079)
assert 86 < a[['tau_steps_0', 'tau_steps_1']].max().max() < 87
f.setup(R)
for i in range(2):
    d = pd.read_csv(R / f'draws{i}.csv')
    assert abs(d.logp.max() - diag['modes'][str(i)]['MAP_logp']) < 1e-9
    for _, r in d.iloc[::200].iterrows():
        assert abs(f.posterior(vector(r))[0] - r.logp) < 2e-4


def check(x, y, where=''):
    if isinstance(x, dict):
        assert x.keys() == y.keys(), where
        for k in x:
            check(x[k], y[k], where + '/' + k)
    elif isinstance(x, list):
        assert len(x) == len(y), where
        for i, j in zip(x, y):
            check(i, j, where)
    else:
        np.testing.assert_allclose(x, y, rtol=1e-4, atol=2e-3, err_msg=where)


stats, tables = compute()
check(plain(stats), json.loads((R / 'results.json').read_text()))
assert len(f.obs) == 300 and len(f.y) == 79 and tables['events'].sector.nunique() == 7 and int(tables['velocities'].valid.sum()) == 39
s, v = stats['scores'], stats['rvs']
assert round(s['triple_map_0']['lnP'], 2) == 2081.85 and round(s['triple_map_1']['lnP'], 2) == 2081.29
best = s['triple_polished']['lnP']
assert 10 < best - s['ltte_refitted']['lnP'] < 12 and 11 < best - s['retrograde_refitted']['lnP'] < 14 and best - s['linear_clock']['lnP'] > 280
assert 4.7 < v['triple_map_0']['chi2_per_dof'] < 4.8 and v['constant']['chi2'] > 1900 and v['dark_tertiary_mirror']['chi2'] > 4900
assert abs(v['retrograde']['chi2'] - v['triple_map_0']['chi2']) < 5
assert stats['whfast_vs_ias15_s'] < .5 and set(tables['forecast'].date_tdb.str[:4]) == {'2027', '2028', '2029'}
assert not [k for k in tables['forecast'] if 'mirror' in k or 'node' in k]
for k, x in tables.items():
    y = pd.read_csv(R / (k + '.csv'))
    assert list(x) == list(y) and len(x) == len(y), k
    for name in x:
        if name != 'date_tdb':
            np.testing.assert_allclose(x[name], y[name], rtol=1e-8, atol=1e-3, err_msg=k + ' ' + name)
print('PASS TIC 102075319,', 'complete archive' if full else 'compact release', '| REBOUND', f.rebound.__version__,
      '| ln P %.2f and %.2f' % (s['triple_map_0']['lnP'], s['triple_map_1']['lnP']),
      '| withheld velocities chi2: triple %.1f, retrograde %.1f, constant %.1f, dark third star %.1f' % tuple(v[k]['chi2'] for k in ('triple_map_0', 'retrograde', 'constant', 'dark_tertiary_mirror')))

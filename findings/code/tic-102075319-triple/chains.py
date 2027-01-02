"""Extract compact samples from the full chain and recompute convergence and the mirror-node share."""
import json
import numpy as np
import pandas as pd
from audit import R, f

STEP = 107


def cross_rhat(c):
    """Each ensemble becomes one series, the mean over its 48 walkers at every saved step. Each series is cut in two, so four chains."""
    return f.rhat(c.mean(axis=2).transpose(1, 0, 2))


def extract(write=False):
    with np.load(R / 'chain.npz', allow_pickle=False) as a:
        c, l, names, thin = a['chain'], a['logp'], [str(x) for x in a['names']], int(a['thin'])
    diag = json.loads((R / 'diagnostics.json').read_text())
    nd = len(f.names)
    assert c.shape == (2, 2000, 48, 38) and names == f.labels and thin == 5 and diag['converged'] is False
    c, l = c[:, 2000 // 3:], l[:, 2000 // 3:]
    own = [f.circ(x, names) for x in c]   # the run unwrapped angles per ensemble for the split R-hat
    c = f.circ(c, names)
    np.testing.assert_allclose(cross_rhat(c), [diag['cross_ensemble_rhat'][k] for k in names], rtol=1e-8)
    for i in range(2):
        d = diag['modes'][str(i)]
        np.testing.assert_allclose(f.rhat(own[i]), [d['split_walker_rhat'][k] for k in names], rtol=1e-8)
        assert abs(l[i].max() - d['MAP_logp']) < 1e-9 and d['converged'] is (i == 0)
        x, y = c[i].reshape(-1, len(names)), l[i].ravel()
        ix = np.unique(np.r_[np.arange(0, len(y), STEP), y.argmax()])
        table = pd.DataFrame(x[ix], columns=names)
        table['logp'] = y[ix]
        if write:
            table.to_csv(R / f'draws{i}.csv', index=False, lineterminator='\n')
        else:
            np.testing.assert_allclose(table, pd.read_csv(R / f'draws{i}.csv'), rtol=1e-12, atol=1e-10)
    x, y = c.reshape(-1, len(names)), l.ravel()
    table = pd.DataFrame(dict(parameter=names, sampled=[k < nd for k in range(len(names))]))
    for i in range(2):
        table[f'map_{i}'] = [diag['modes'][str(i)]['MAP'][k] for k in names]
        table[f'median_{i}'] = np.median(c[i].reshape(-1, len(names)), axis=0)
    table[['q2_5', 'q16', 'q50', 'q84', 'q97_5']] = np.percentile(x, [2.5, 16, 50, 84, 97.5], axis=0).T
    table['cross_rhat'] = cross_rhat(c)
    for i in range(2):
        table[f'walker_split_rhat_{i}'] = f.rhat(own[i])
        table[f'tau_steps_{i}'] = [diag['modes'][str(i)]['tau_steps'].get(k, np.nan) for k in names]
    col = lambda k: x[:, names.index(k)]
    one = col('node') == 1
    best = np.where(one, y, -np.inf).argmax()
    k = names.index('node')
    nodes = dict(share_ensemble_0=float((c[0][..., k] == 1).mean()), share_ensemble_1=float((c[1][..., k] == 1).mean()),
                 share_pooled=float(one.mean()), best_lnP_node0=float(y[~one].max()), best_lnP_node1=float(y[one].max()),
                 median_beta_G_node0=float(np.median(col('beta_G')[~one])), median_beta_G_node1=float(np.median(col('beta_G')[one])),
                 retained_rows=int(len(y)), retained_saved_steps=int(c.shape[1]), retrograde=float((col('mutual_deg') > 90).mean()),
                 mutual_deg_q95=float(np.percentile(col('mutual_deg'), 95)),
                 inner_dwarf_sequence_offset_mag=dict(zip(('q16', 'q50', 'q84'), np.percentile(dwarf_offset(x, names), [16, 50, 84]).tolist())))
    if write:
        table.to_csv(R / 'agreement.csv', index=False, lineterminator='\n')
        (R / 'nodes.json').write_text(json.dumps(nodes, indent=2) + '\n', newline='\n')
        return dict(zip(f.names, x[best, :nd].tolist()))
    pd.testing.assert_frame_equal(table, pd.read_csv(R / 'agreement.csv'), rtol=1e-8)
    ref = json.loads((R / 'nodes.json').read_text())
    for k in nodes:
        a, b = nodes[k], ref[k]
        np.testing.assert_allclose(list(a.values()) if isinstance(a, dict) else a, list(b.values()) if isinstance(b, dict) else b, rtol=1e-8)


def dwarf_offset(x, names):
    """How far the pair sits from the assumed dwarf sequence, in magnitudes. The prior on this number has a width of 0.4."""
    a, b, beta = [x[:, names.index(k)] for k in ('M_A', 'M_B', 'beta_G')]
    pair = -2.5 * np.log10(sum(10**(-.4 * np.interp(m, f.MASS, f.MG)) for m in (a, b)))
    return pair - f.MG_TOTAL + 2.5 * np.log10(1 - beta)


if __name__ == '__main__':
    mirror = extract(True)
    file = R / 'controls.json'
    data = json.loads(file.read_text()) if file.exists() else {}
    data['mirror_best_draw'] = mirror
    file.write_text(json.dumps(data, indent=2) + '\n', newline='\n')
    t = pd.read_csv(R / 'agreement.csv')
    for k in ('cross_rhat', 'walker_split_rhat_0', 'walker_split_rhat_1'):
        print(k, int((t[k] >= 1.05).sum()), 'of', len(t), t.loc[t[k].idxmax(), 'parameter'], round(t[k].max(), 4), t.parameter[t[k] >= 1.05].tolist())
    print((R / 'nodes.json').read_text())

import numpy as np, pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
from dustmaps3d import core


# Load the exact Wang map sightlines used in the sample via memory mapping to save RAM.
def run(p):
    s = pd.read_csv("cone%d.csv" % p).sort_values("source_id").reset_index(drop=True)
    coords = SkyCoord(s.ra, s.dec, unit="deg").galactic
    pix = core._HEALPIX.lonlat_to_healpix(coords.l, coords.b)
    ix, back = np.unique(pix, return_inverse=True)
    with fits.open(core.LOCAL_DATA_PATH, memmap=True) as f:
        map_data = Table(f[1].data[ix]).to_pandas()
    d = 1 / s.parallax
    fg = map_data.iloc[back].copy().reset_index(drop=True)
    fg["distance"] = np.minimum(np.minimum(4.0, fg.max_distance), d)
    E, dust, sigma, reach = core.read_map(fg)
    a = s[["source_id", "phot_g_mean_mag", "bp_rp", "parallax", "ruwe"]].copy()
    a["ebv"] = np.asarray(E)
    a["clipped"] = fg.distance < d
    a["distance_used_kpc"] = fg.distance
    a["MG_obs"] = s.phot_g_mean_mag - 10 - 5 * np.log10(d)
    a["MG"] = a.MG_obs - 2.74 * a.ebv
    a["color"] = a.bp_rp - 1.34 * a.ebv
    print(
        p,
        len(a),
        len(ix),
        a.clipped.sum(),
        a.ebv.describe(),
        a[a.source_id.isin(pd.read_csv("pair.csv").source_id)].to_string(index=False),
        flush=True,
    )
    a.to_csv("photo%d.csv" % p, index=False)


if __name__ == "__main__":
    for p in [1809, 1124]:
        run(p)

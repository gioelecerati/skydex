from fetch import *
from paths import *
import astropy_healpix as ah
import astropy.units as u


def cones(pid, r=1.0):
    ra, dec = P[pid][0]
    h = ah.HEALPix(nside=128, order="nested")
    pixels = sorted(
        int(i) for i in h.cone_search_lonlat(ra * u.deg, dec * u.deg, r * u.deg)
    )
    scale = 2**45
    ranges = []
    for i in pixels:
        if ranges and ranges[-1][1] + 1 == i:
            ranges[-1][1] = i
        else:
            ranges.append([i, i])
    # Gaia source id level 12 nested pixel * 2^35
    pred = " OR ".join(
        f"(source_id BETWEEN {a*scale} AND {(b+1)*scale-1})" for a, b in ranges
    )
    geom = f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r}))"
    return f"SELECT {cols} FROM gaiadr4.gaia_source WHERE ({pred}) AND {geom} AND parallax_over_error>5"


if __name__ == "__main__":
    for i in [1809, 1124]:
        try:
            job("cone" + str(i), cones(i))
        except SystemExit:
            pass

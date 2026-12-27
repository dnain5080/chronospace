"""Real background stars for the 3D view: Gaia DR3 stars brighter than G = 5,
from IRSA. Gaia misses some of the very brightest stars, so a few familiar ones
are absent."""
import json
from pathlib import Path

import numpy as np
from astroquery.ipac.irsa import Irsa


def main():
    t = Irsa.query_tap("SELECT ra, dec, phot_g_mean_mag FROM gaia_dr3_source WHERE phot_g_mean_mag < 5").to_table()
    ra, dec, mag = (np.array(t[c], float) for c in ("ra", "dec", "phot_g_mean_mag"))
    a, d, eps = np.radians(ra), np.radians(dec), np.radians(23.4392911)
    x, y, z = np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)
    ecliptic = np.c_[x, y * np.cos(eps) + z * np.sin(eps), -y * np.sin(eps) + z * np.cos(eps), mag]
    out = Path("web/public/data/stars.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(np.round(ecliptic, 4).tolist(), separators=(",", ":")))
    print(len(ecliptic), "stars")


if __name__ == "__main__":
    main()

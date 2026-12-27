"""Ask JPL Horizons where an object was, as seen from the SPHEREx spacecraft.

Horizons knows SPHEREx as body -163182, so no Earth-centre approximation is
needed. Observer tables use UT, which matches the UTC mid-times in SPHEREx
headers. Requests go one at a time: parallel requests get a 503 error.
"""
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from astroquery.jplhorizons import Horizons

SPHEREX = "500@-163182"
CACHE = Path(__file__).parent.parent / "data/raw/horizons"
CHUNK = 40  # times per request, to keep the URL short


def ephemeris(target, mjd_utc, location=SPHEREX):
    """Return dict of arrays: ra, dec (deg, ICRF), ra_rate, dec_rate (arcsec/hr,
    ra_rate includes cos(dec)), sun_au, observer_au. Order matches mjd_utc."""
    mjd = np.atleast_1d(np.asarray(mjd_utc, float))
    key = hashlib.sha1(json.dumps([target, location, mjd.tolist()]).encode()).hexdigest()[:16]
    path = CACHE / f"{key}.json"
    if path.exists():
        return {k: np.array(v) for k, v in json.loads(path.read_text()).items()}
    order = np.argsort(mjd)
    rows = []
    for i in range(0, len(mjd), CHUNK):
        epochs = (mjd[order][i:i + CHUNK] + 2400000.5).tolist()
        for attempt in range(4):
            try:
                t = Horizons(id=target, location=location, epochs=epochs).ephemerides(
                    quantities="1,3,19,20", extra_precision=True)
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 * (attempt + 1))
        if len(t) != len(epochs):
            raise RuntimeError(f"Horizons returned {len(t)} rows for {len(epochs)} times")
        rows += [[float(r[c]) for c in ("RA", "DEC", "RA_rate", "DEC_rate", "r", "delta")] for r in t]
    out = np.empty((len(mjd), 6))
    out[order] = rows
    result = dict(zip(("ra", "dec", "ra_rate", "dec_rate", "sun_au", "observer_au"), out.T))
    CACHE.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({k: v.tolist() for k, v in result.items()}))
    return result

"""Rank 3I/ATLAS observations and find comparison images of the same sky.

The comparison must be the same detector, at least 2 days away in time (so the
comet has left) and close in wavelength at the comet's position.
"""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.table import Table

from pipeline import irsa, wavelength
from pipeline.horizons import ephemeris

DET = 5
TABLE = Path("data/raw/obscore_3I_Atlas.vot")
TABLE_URL = "https://irsa.ipac.caltech.edu/data/SPHEREx/docs/comet3iatlas/obscore_3I_Atlas.vot"
MIN_GAP_DAYS = 2


def main():
    if not TABLE.exists():
        TABLE.parent.mkdir(parents=True, exist_ok=True)
        r = requests.get(TABLE_URL, timeout=60)
        r.raise_for_status()
        TABLE.write_bytes(r.content)
    t = Table.read(TABLE, format="votable")
    t = t[[str(x) == f"D{DET}" for x in t["spherex_detector"]]]
    mjd = (np.array(t["t_min"], float) + np.array(t["t_max"], float)) / 2
    ids = [str(x) for x in t["obs_id"]]
    eph = ephemeris("C/2025 N1", mjd)
    sample = next(irsa.CUTOUTS.glob(f"*D{DET}_spx*"), None)  # any one file holds the lookup table
    if sample is None:
        ra0, dec0 = float(eph["ra"][0]), float(eph["dec"][0])
        sample = irsa.download(irsa.search(ra0, dec0, DET)[0]["url"], ra0, dec0, 0.05)
    with fits.open(sample) as h:
        table = wavelength.lookup(h)
    groups = {}
    for i, name in enumerate(ids):
        groups.setdefault(name.rsplit("_", 1)[0], []).append(i)
    firsts = [g[0] for g in groups.values()]
    with ThreadPoolExecutor(3) as pool:
        found = dict(zip(groups, pool.map(
            lambda i: irsa.search(eph["ra"][i], eph["dec"][i], DET), firsts)))
    out = []
    for g, members in groups.items():
        for i in members:
            ra, dec = float(eph["ra"][i]), float(eph["dec"][i])
            own = [r for r in found[g] if r["obs_id"] == ids[i]]
            if not own:
                print("not in DR1/QR3 at this position:", ids[i]); continue
            w = wavelength.estimate(table, own[0]["region"], ra, dec)
            if w is None:
                continue
            refs = []
            for r in found[g]:
                wr = wavelength.estimate(table, r["region"], ra, dec)
                if wr and abs(r["mjd_mid"] - mjd[i]) > MIN_GAP_DAYS:
                    refs.append(dict(r, est_um=round(wr, 4), dwave=round(abs(wr - w), 4)))
            refs.sort(key=lambda r: r["dwave"])
            out.append(dict(obs_id=ids[i], mjd_mid=float(own[0]["mjd_mid"]), ra=ra, dec=dec,
                            est_um=round(w, 4), collection=own[0]["collection"],
                            url=own[0]["url"], refs=refs[:5]))
    out.sort(key=lambda o: abs(o["est_um"] - 4.26))
    json.dump(out, open("data/raw/phase1_candidates.json", "w"), indent=1)
    for o in out:
        print(o["obs_id"], o["est_um"], "refs:", [(r["est_um"], r["dwave"], round(r["mjd_mid"] - o["mjd_mid"])) for r in o["refs"][:3]])


if __name__ == "__main__":
    main()

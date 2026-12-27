"""Score the detector against Horizons: misses, false alarms, known asteroids.

Runs after detection. Nothing here feeds back into the detector.
"""
import json

import numpy as np
import requests
from astropy.coordinates import Angle
from astroquery.jplhorizons import Horizons

from pathlib import Path

from pipeline import wavelength
from pipeline.cutout import Cutout
from pipeline.detect import offsets, subtract, matched_snr
from pipeline.fields import FIELDS, choose, paths
from pipeline.horizons import ephemeris

MATCH = 12.3     # arcsec: 2 pixels
VMAG = 21


def known_bodies(name, mjd):
    """Known asteroids/comets in the patch, from JPL, as seen from SPHEREx."""
    f = FIELDS[name]
    path = Path(f"data/raw/known_{name}_{mjd:.4f}.json")
    if not path.exists():
        v = Horizons(id="-163182", location="500@399", epochs=mjd + 2400000.5 + 69.184 / 86400).vectors(refplane="earth")[0]
        km, kms = 149597870.7, 149597870.7 / 86400
        state = [float(v[k]) * km for k in "xyz"] + [float(v["v" + k]) * kms for k in "xyz"]
        sex = lambda val, unit: Angle(val, "deg").to_string(unit=unit, sep="-", precision=2, pad=True)
        r = requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api", timeout=100, params={
            "xobs": ",".join(f"{s:.9E}" for s in state), "obs-time": f"{mjd + 2400000.5:.5f}",
            "fov-ra-center": sex(f["ra"], "hourangle"), "fov-dec-center": sex(f["dec"], "deg"),
            "fov-ra-hwidth": 0.25 / np.cos(np.radians(f["dec"])), "fov-dec-hwidth": 0.25,
            "vmag-lim": VMAG, "two-pass": "true", "suppress-first-pass": "true"})
        r.raise_for_status()
        path.write_text(r.text)
    j = json.loads(path.read_text())
    return j.get("fields_second", []), j.get("data_second_pass") or []


def score(name):
    dets = json.load(open(f"results/detections_{name}.json"))
    f = FIELDS[name]
    rows, used = [], set()
    if name == "comet":
        mjd = np.array([p["science"]["mjd_mid"] for p in choose(name)])
        e = ephemeris("C/2025 N1", mjd)
        east, north = offsets(e["ra"], e["dec"], f["ra"], f["dec"])
        for k in range(len(mjd)):
            near = [(np.hypot(d["east"] - east[k], d["north"] - north[k]), i) for i, d in enumerate(dets) if d["image"] == k]
            gap, i = min(near, default=(np.inf, None))
            hit = gap < MATCH
            used |= {i} if hit else set()
            rows.append(dict(image=k, found=bool(hit), gap_arcsec=round(float(gap), 2) if hit else None,
                             snr=round(dets[i]["snr"], 1) if hit else None, ra=float(e["ra"][k]), dec=float(e["dec"][k])))
    others = [d for i, d in enumerate(dets) if i not in used]
    return rows, others


if __name__ == "__main__":
    summary = {}
    for name in ("comet", "control"):
        rows, others = score(name)
        mids = [p["science"]["mjd_mid"] for p in choose(name)]
        fields, bodies = known_bodies(name, mids[5])
        summary[name] = dict(images=len(mids), comet_per_image=rows, not_the_comet=len(others),
                             not_the_comet_snr=sorted((round(d["snr"], 1) for d in others), reverse=True),
                             known_bodies_brighter_than_V21=len(bodies))
        print(name, "found in", sum(r["found"] for r in rows), "of", len(rows), "| gaps", [r["gap_arcsec"] for r in rows])
        print("  other detections:", len(others), summary[name]["not_the_comet_snr"])
        print("  known bodies:", fields, *[b for b in bodies], sep="\n    ")
    json.dump(summary, open("results/phase2_score.json", "w"), indent=1)

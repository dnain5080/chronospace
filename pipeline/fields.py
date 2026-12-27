"""The two sky patches used in Phase 2, and which images to compare in each.

"comet"   A patch we know the comet crossed. Its centre is NOT the comet's
          position, and the detector is never told where the comet is.
"control" A patch far from the asteroid belt's plane with the same rhythm
          (12 images in about 3.4 hours). It was the first one found with that
          rhythm, and was chosen before running any detection on it.
"""
import json
from pathlib import Path

from astropy.io import fits

from pipeline import irsa, wavelength

FIELDS = {
    "comet": dict(ra=167.25, dec=5.10, start=61023.18, end=61023.33),
    "control": dict(ra=4.03, dec=52.13, start=61238.26, end=61238.42),
}
DETECTOR = 5
SIZE = 0.5            # degrees
MIN_GAP_DAYS = 2      # reference must be at least this far away in time


def choose(name):
    """Science images in the time window, each with the reference image closest
    in wavelength at the patch centre. Saved so later steps agree."""
    path = Path(f"data/raw/field_{name}.json")
    if path.exists():
        return json.loads(path.read_text())
    f = FIELDS[name]
    sample = next(irsa.CUTOUTS.glob(f"*D{DETECTOR}_spx*"))
    with fits.open(sample) as h:
        table = wavelength.lookup(h)
    images = irsa.search(f["ra"], f["dec"], DETECTOR)
    for r in images:
        r["um"] = wavelength.estimate(table, r["region"], f["ra"], f["dec"])
    images = [r for r in images if r["um"]]
    pairs = []
    for s in images:
        if f["start"] <= s["mjd_mid"] <= f["end"]:
            others = [r for r in images if abs(r["mjd_mid"] - s["mjd_mid"]) > MIN_GAP_DAYS]
            pairs.append(dict(science=s, reference=min(others, key=lambda r: abs(r["um"] - s["um"]))))
    path.write_text(json.dumps(pairs, indent=1))
    return pairs


def paths(name):
    """[(science path, reference path)], downloading anything missing."""
    f, pairs = FIELDS[name], choose(name)
    urls = [p[k]["url"] for p in pairs for k in ("science", "reference")]
    unique = list(dict.fromkeys(urls))
    got = dict(zip(unique, irsa.download_many([(u, f["ra"], f["dec"], SIZE) for u in unique], workers=6)))
    return [(got[p["science"]["url"]], got[p["reference"]["url"]]) for p in pairs]


if __name__ == "__main__":
    import sys
    for name in sys.argv[1:] or FIELDS:
        for p in choose(name):
            s, r = p["science"], p["reference"]
            print(name, s["obs_id"], round(s["mjd_mid"], 4), round(s["um"], 3), "| ref", r["obs_id"],
                  f"{r['mjd_mid'] - s['mjd_mid']:+.0f} d", f"dwave {abs(r['um'] - s['um']):.4f}")
        got = paths(name)
        files = {q for p in got for q in p}
        print(name, len(got), "pairs,", len(files), "files,", round(sum(q.stat().st_size for q in files) / 1e6), "MB")

"""The sky patches used in Phases 2 and 3, and which images to compare in each.

"comet"   A patch we know the comet crossed. Its centre is NOT the comet's
          position, and the detector is never told where the comet is.
"control" A patch far from the asteroid belt's plane with the same rhythm
          (12 images in about 3.4 hours). It was the first one found with that
          rhythm, and was chosen before running any detection on it.
"""
import json
from pathlib import Path

from pipeline import irsa, wavelength

FIELDS = {
    "comet": dict(target="C/2025 N1", label="3I/ATLAS", ra=167.25, dec=5.10, start=61023.18, end=61023.33, size=0.5),
    # Short August visits of the comet: too few images for a track, so detection only.
    "comet-aug01": dict(target="C/2025 N1", label="3I/ATLAS", ra=252.45, dec=-17.45, start=60888.67, end=60888.68, size=0.25),
    "comet-aug08": dict(target="C/2025 N1", label="3I/ATLAS", ra=247.70, dec=-16.90, start=60895.53, end=60895.54, size=0.25),
    "comet-aug13": dict(target="C/2025 N1", label="3I/ATLAS", ra=244.55, dec=-16.50, start=60900.15, end=60900.16, size=0.25),
    "control": dict(target=None, label=None, ra=4.03, dec=52.13, start=61238.26, end=61238.42, size=0.5),
    # Asteroids: visits with 6 or more detector-5 images within a day, from IRSA's MOST
    # search. Patch centres are rounded to 0.05 degrees, so they are not the
    # asteroid's position.
    "ceres": dict(target="1;", label="Ceres", ra=109.90, dec=23.40, start=61323.98, end=61324.21, size=0.25),
    "vesta": dict(target="4;", label="Vesta", ra=23.00, dec=1.45, start=61236.35, end=61236.58, size=0.25),
    "juno": dict(target="3;", label="Juno", ra=305.85, dec=-6.60, start=61157.54, end=61157.77, size=0.25),
    "hygiea": dict(target="10;", label="Hygiea", ra=95.60, dec=25.05, start=60948.34, end=60948.50, size=0.25),
    "psyche": dict(target="16;", label="Psyche", ra=75.60, dec=19.50, start=60924.77, end=60925.20, size=0.25),
}
DETECTOR = 5
MIN_GAP_DAYS = 2      # reference must be at least this far away in time


def choose(name):
    """Science images in the time window, each with the reference image closest
    in wavelength at the patch centre. Saved so later steps agree."""
    path = Path(f"data/raw/field_{name}.json")
    if path.exists():
        return json.loads(path.read_text())
    f = FIELDS[name]
    images = irsa.search(f["ra"], f["dec"], DETECTOR)
    for r in images:
        r["um"] = wavelength.estimate(DETECTOR, r["region"], f["ra"], f["dec"])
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
    got = dict(zip(unique, irsa.download_many([(u, f["ra"], f["dec"], f["size"]) for u in unique], workers=6)))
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

"""Link detections into tracks, then (only afterwards) compare with Horizons."""
import json

import numpy as np

from pipeline.detect import offsets
from pipeline.fields import FIELDS, choose
from pipeline.horizons import ephemeris
from pipeline.link import link_detections
from pipeline.track import fit_track

MIN_SPEED = 5.0  # arcsec/hour. Main-belt asteroids can appear slower than the linker's default of 20.


def load(name):
    d = json.load(open(f"results/detections_{name}.json"))
    return d, {k: np.array([x[k] for x in d]) for k in ("hours", "east", "north", "image", "mjd")}


def compare(name, linker=link_detections, **settings):
    target, label = FIELDS[name]["target"], FIELDS[name]["label"]
    dets, a = load(name)
    out = []
    for idx in linker(a["hours"], a["east"], a["north"], a["image"], **settings):
        r = dict(images=[int(a["image"][i]) for i in idx], indices=[int(i) for i in idx],
                 **fit_track(a["hours"][idx], a["east"][idx], a["north"][idx]))
        r["match"] = "unverified candidate"
        out.append(r)
        if target is None:
            continue
        # Same straight-line fit on Horizons positions at the same times.
        e = ephemeris(target, a["mjd"][idx])
        he, hn = map(np.array, offsets(e["ra"], e["dec"], FIELDS[name]["ra"], FIELDS[name]["dec"]))
        gap = np.hypot(a["east"][idx] - he, a["north"][idx] - hn)
        r["median_gap_to_target_arcsec"] = float(np.median(gap))
        if np.median(gap) < 12:
            h = fit_track(a["hours"][idx], he, hn)
            r.update(match=label, horizons_speed=h["speed"], horizons_direction=h["direction"],
                     speed_sigma=(r["speed"] - h["speed"]) / r["speed_err"],
                     direction_sigma=(r["direction"] - h["direction"]) / r["direction_err"])
    return out


if __name__ == "__main__":
    results = {name: compare(name, min_speed=MIN_SPEED) for name in FIELDS}
    json.dump(results, open("results/tracks.json", "w"), indent=1)
    for name, tracks in results.items():
        print(f"{name}: {len(tracks)} track(s)")
        for r in tracks:
            print(f"  {r['match']}: seen in {r['n']} of {len(choose(name))} images, speed {r['speed']:.2f} ± {r['speed_err']:.2f} "
                  f"arcsec/hour, direction {r['direction']:.2f} ± {r['direction_err']:.2f} deg")
            if "horizons_speed" in r:
                print(f"    Horizons: {r['horizons_speed']:.2f} arcsec/hour, {r['horizons_direction']:.2f} deg "
                      f"(difference {r['speed_sigma']:+.1f} and {r['direction_sigma']:+.1f} sigma)")

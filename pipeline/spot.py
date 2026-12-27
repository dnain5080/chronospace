"""A visitor saw something move between two images. How fast is it, and is it already known?"""
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from pipeline import catalog, names
from pipeline.detect import offsets

NEAR = 12.0  # arcsec, two SPHEREx pixels: nobody clicks more precisely


def motion(a, b):
    """Speed and direction from the earlier mark to the later one."""
    e, n = offsets(np.array([b["ra"]]), np.array([b["dec"]]), a["ra"], a["dec"])
    e, n, days = float(e[0]), float(n[0]), b["mjd"] - a["mjd"]
    way = np.degrees(np.arctan2(e, n)) % 360
    points = ["north", "northeast", "east", "southeast", "south", "southwest", "west", "northwest"]
    return dict(arcsec=round(float(np.hypot(e, n)), 1), days=round(days, 4), per_hour=round(float(np.hypot(e, n)) / days / 24, 4),
                per_year=round(float(np.hypot(e, n)) / days * 365.25, 2), angle=round(float(way)), toward=points[round(way / 45) % 8])


def known_star(a, b):
    """A catalogued star that was at both places on the two dates. Every star near the first
    mark is tried, because an ordinary one can lie next to the one that moved."""
    found = []
    for near in (names.gaia_near, names.catwise_near):
        for s in near(a["ra"], a["dec"], NEAR / 3600):
            off = max(names.off_by(s, p["ra"], p["dec"], p["mjd"]) for p in (a, b))
            if off < NEAR:
                found.append(dict(name=s["source"], apart=round(off, 1), mas_per_year=round(float(np.hypot(s["pmra"], s["pmdec"])))))
    return min(found, key=lambda s: s["apart"]) if found else None


def solar_system(p):
    """Known asteroids, comets and planets within the click's precision."""
    out = []
    for o in catalog.known_objects(p["ra"], p["dec"], p["mjd"], 0.05):
        gap = names.apart((o["ra"], o["dec"]), (p["ra"], p["dec"]))
        if gap < 3 * NEAR:
            out.append(dict(name=o["name"], mag=o["mag"], apart=round(gap, 1)))
    return sorted(out, key=lambda o: o["apart"])


def check(a, b):
    """a, b: dict(ra, dec, mjd), earlier first. A list that did not answer is reported, never passed off as empty."""
    jobs = dict(star=lambda: known_star(a, b), first=lambda: solar_system(a), second=lambda: solar_system(b))
    if min(a["mjd"], b["mjd"]) < 60000:  # a WISE picture: JPL's list is asked only about the SPHEREx date
        jobs.pop("first")
    got, silent = {}, []
    with ThreadPoolExecutor(1) as one, ThreadPoolExecutor(1) as two:  # JPL answers one request at a time
        running = {k: (two if k == "star" else one).submit(f) for k, f in jobs.items()}
        for k, f in running.items():
            try:
                got[k] = f.result()
            except Exception:
                silent.append("the star catalogues" if k == "star" else "JPL's list of asteroids")
    m = motion(a, b)
    here = {o["name"] for o in got.get("first", got.get("second", []))}
    bodies = [o for o in got.get("second", []) if o["name"] in here]
    still = m["arcsec"] < NEAR
    return dict(motion=m, star=got.get("star"), bodies=bodies, silent=sorted(set(silent)), still=still,
                candidate=not (silent or still or got.get("star") or bodies))

"""The spectrum of one object, followed from image to image.

SPHEREx sees each place in one narrow colour per image, so a spectrum is built from
many images taken over weeks or months. Anything that moves in between must be followed:
stars with their catalogued motion, asteroids with their orbit.
"""
import re
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from pipeline import irsa, most, names, wavelength
from pipeline.cutout import Cutout, flag_bits
from pipeline.photometry import measure

SIZE = 0.05            # degrees
STEPS = 17             # NASA divides each of the six bands into 17 steps
CELL = 0.3             # degrees, size of one neighbour-star question
FAINTEST = 17.0        # Gaia red magnitude of the faintest neighbours fitted
VISIT_GAP = 20         # days
# 2MASS All-Sky Explanatory Supplement 6.4a and WISE Explanatory Supplement 4.4h: micron, Jy at magnitude 0
ZERO = {"J": (1.235, 1594.0), "H": (1.662, 1024.0), "K": (2.159, 666.7), "W1": (3.353, 309.54), "W2": (4.603, 171.787)}
_stars, _lock = {}, threading.Lock()


def step_of(band, um):
    waves = np.array(wavelength.TABLES[str(band)]["wave"], float)
    lo, hi = waves.min(), waves.max()
    return int(np.clip((um - lo) / (hi - lo) * STEPS, 0, STEPS - 1))


def spread(images, per_step):
    """At most `per_step` images for each wavelength step, taken evenly through time."""
    groups = defaultdict(list)
    for i in images:
        groups[i["band"], i["step"]].append(i)
    out = []
    for g in groups.values():
        g.sort(key=lambda i: i["mjd"])
        keep = np.unique(np.linspace(0, len(g) - 1, min(per_step, len(g))).round().astype(int))
        out += [g[k] for k in keep]
    return sorted(out, key=lambda i: i["mjd"])


def number_visits(images):
    """Mark each image with the visit it belongs to, counting from 0."""
    n, last = -1, None
    for i in sorted(images, key=lambda i: i["mjd"]):
        n += last is None or i["mjd"] - last > VISIT_GAP
        i["visit"], last = n, i["mjd"]
    return images


def fixed_images(rows, ra, dec, star):
    out = []
    for r in rows:
        at = names.moved(star, r["mjd_mid"]) if star else (ra, dec)
        um = wavelength.estimate(r["detector"], r["region"], *at)
        if um:
            out.append(dict(id=r["obs_id"], band=r["detector"], um=round(um, 4), mjd=r["mjd_mid"], ra=round(float(at[0]), 6), dec=round(float(at[1]), 6),
                            release="DR1" if r["collection"] == "spherex_dr1" else "QR3", url=r["url"]))
    return out


def moving_images(name):
    """Every image that crossed a Solar System object's path, with its place in each."""
    body = most.identify(name)
    rows = [r for r in most.table(most.ask(body["spkid"])) if re.fullmatch(r"D[1-6]", r.get("productid", ""))]
    out = []
    for r in rows:
        band = int(r["productid"][1])
        ra, dec = float(r["ra_obj"]), float(r["dec_obj"])
        region = [float(r[f"{c}{k}"]) for k in range(1, 5) for c in ("ra", "dec")]
        um = wavelength.estimate(band, region, ra, dec)
        if um:
            url = "https://irsa.ipac.caltech.edu/" + r["uri"].lstrip("/")
            out.append(dict(id=re.match(r"level2_(.+?)D\d_spx", url.rsplit("/", 1)[-1]).group(1), band=band, um=round(um, 4),
                            mjd=(float(r["mjd_start"]) + float(r["mjd_end"])) / 2, ra=ra, dec=dec, release="DR1" if "/dr1/" in url else "QR3", url=url,
                            sun_au=float(r["sun_dist"]), earth_au=float(r["geo_dist"]), phase=float(r["phase"])))
    return body["name"], out


def published(star, ra, dec):
    """Brightness of the same star in 2MASS (about 2000) and WISE (2010), in mJy."""
    at = lambda mjd: names.moved(star, mjd) if star else (ra, dec)
    out = []
    # Each match uses the night the survey looked, because the fastest stars move arcseconds a year.
    def nearest(rows, ra, dec, mjd):
        rows = [r for r in rows if r[mjd]]
        day = lambda r: float(r[mjd]) - (2400000.5 if mjd == "jdate" else 0)
        near = [(names.apart((float(r[ra]), float(r[dec])), at(day(r))), r) for r in rows]
        near = [n for n in near if n[0] < 3]
        return min(near, key=lambda n: n[0])[1] if near else None

    with ThreadPoolExecutor(2) as pool:
        two = pool.submit(names.tap, f"SELECT ra,dec,jdate,j_m,h_m,k_m,ph_qual FROM fp_psc WHERE {names.cone(*at(51500.0), 0.006)}")
        # AllWISE and not CatWISE: the newer catalogue splits some fast stars into several false ones.
        one = pool.submit(names.tap, f"SELECT ra,dec,w1mjdmean,w1mpro,w2mpro,ph_qual FROM allwise_p3as_psd WHERE {names.cone(*at(55350.0), 0.006)}")
        two, one = nearest(two.result(), "ra", "dec", "jdate"), nearest(one.result(), "ra", "dec", "w1mjdmean")
    if two:
        out += [(b, "2MASS", float(two[f"{b.lower()}_m"])) for b, q in zip("JHK", two["ph_qual"]) if q in "ABC" and two[f"{b.lower()}_m"]]
    if one:  # brighter stars overload WISE's own detectors
        out += [(b, "WISE", float(one[f"{b.lower()}mpro"])) for b, top, q in (("W1", 8, one["ph_qual"][0]), ("W2", 7, one["ph_qual"][1]))
                if q in "ABC" and one[f"{b.lower()}mpro"] and float(one[f"{b.lower()}mpro"]) > top]
    return [dict(band=b, survey=s, um=ZERO[b][0], mjy=float(f"{ZERO[b][1] * 1e3 * 10 ** (-0.4 * m):.4g}")) for b, s, m in out]


def cell(i, j):
    """Gaia stars in one square of the sky, numbered i along right ascension and j along declination."""
    wide = CELL / max(0.05, np.cos(np.radians(j * CELL)))
    return names.gaia_circle(i * wide % 360, j * CELL, CELL * 0.75, FAINTEST)


ask_cell = cell  # a web host replaces this with one that shares the answers


def neighbours(ra, dec, mjd, itself=None):
    """Known stars within an arcminute on this date, leaving out the target itself."""
    d0 = round(dec / CELL) * CELL
    wide = CELL / max(0.05, np.cos(np.radians(d0)))
    key = (round(ra / wide), round(dec / CELL))
    with _lock:
        if key not in _stars:
            _stars[key] = ask_cell(*key)
    out = []
    for source, *numbers in _stars[key]:
        if itself == f"Gaia DR3 {source}":
            continue
        s = dict(zip(("ra", "dec", "pmra", "pmdec"), numbers), epoch=57388.5)
        if abs(s["dec"] - dec) < 0.02:
            at = names.moved(s, mjd)
            if names.apart(at, (ra, dec)) < 60:
                out.append((float(at[0]), float(at[1])))
    return out


def flux(image, itself=None, centre=None):
    """Measure the target in one image. centre: patch to download, if it differs from the target's place."""
    ra, dec = image["ra"], image["dec"]
    path = irsa.have(image["url"], ra, dec) or irsa.download(image["url"], *(centre or (round(ra, 4), round(dec, 4))), SIZE)
    cut = Cutout(path)
    x, y = cut.pixel(ra, dec)
    base = dict(id=image["id"], band=image["band"])
    if not (np.isfinite(x + y) and 0 <= x < cut.image.shape[1] and 0 <= y < cut.image.shape[0]):
        return dict(base, problem="off the edge of the image")
    um, width = wavelength.at_cutout_pixel(cut.header, x, y)
    i, j = round(x), round(y)
    core = cut.flags[max(0, j - 1):j + 2, max(0, i - 1):i + 2]
    flags = sorted(n for n, b in flag_bits(cut.flag_header).items() if ((core >> b) & 1).any() and n not in ("SOURCE", "FULLSAMPLE"))
    base |= dict(um=round(um, 4), width=round(width, 4), flags=flags, stamp=stamp(cut, i, j))
    if cut.finast != 0:
        return dict(base, problem="NASA could not fix this image's position well")
    m = measure(cut, ra, dec, neighbours(ra, dec, image["mjd"], itself))
    if m is None:
        return dict(base, problem="too bright for the detector" if {"OVERFLOW", "NONLINEAR"} & set(flags) else "the pixels here are marked as bad")
    doubts = []
    if "OVERFLOW" in flags:
        doubts.append("near the detector's limit")
    if m["blended"]:
        doubts.append("a star sits right behind it")
    elif m["near"] > 0.2:
        doubts.append("much light from a neighbour")
    if m["misfit"] > 0.35 and m["mjy"] > 5 * m["err"]:
        doubts.append("not a clean point of light")
    return dict(base, mjy=float(f"{m['mjy']:.5g}"), err=float(f"{m['err']:.3g}"), misfit=round(min(m["misfit"], 9.99), 3), near=round(m["near"], 3), shift=None if m["shift"] is None else round(m["shift"], 2), doubts=doubts)


def stamp(cut, i, j, half=5):
    """The pixels around the target, exactly as NASA delivered them, turned to neither north nor east."""
    h, w = cut.image.shape
    at = lambda y, x: round(float(cut.image[y, x]), 4) if 0 <= y < h and 0 <= x < w and np.isfinite(cut.image[y, x]) else None
    return [[at(y, x) for x in range(i - half, i + half + 1)] for y in range(j + half, j - half - 1, -1)]

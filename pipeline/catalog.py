"""Give every object in a patch of sky its own ID and follow it from image to image.

  M1, M2 ...  things that move: points that line up at a steady speed
  S1, S2 ...  things that stay still: stars and galaxies, brightest first

An ID means the same object in every image. Where an object cannot be seen, the
catalogue says so and why; it never fills in a sighting.

Finding comes first and uses only the pixels. Names from JPL are added afterwards.
"""
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.coordinates import Angle, get_body
from astropy.stats import mad_std
from astropy.time import Time
from scipy.ndimage import maximum_filter

from pipeline import irsa, wavelength
from pipeline.cutout import PIXEL_ARCSEC, Cutout, align, north_up
from pipeline.detect import detect, matched_snr, offsets, smooth_background, subtract
from pipeline.export import miss_reason, png
from pipeline.fields import DETECTOR, FIELDS, MIN_GAP_DAYS, choose, paths
from pipeline.horizons import ephemeris
from pipeline.link import link_detections
from pipeline.measure import centroid
from pipeline.most import NotFound
from pipeline.track import fit_track

MIN_SPEED, MIN_IMAGES = 5.0, 5    # arcsec/hour, images: the values tested in Phase 3
FAINT = 3.0                       # a known track may be picked up again at this signal-to-noise
STAR_SNR = 8.0                    # in all images added together
MAX_STARS = 150
VISIT_GAP_DAYS = 0.6
MAX_IMAGES = 16
NAME_ARCSEC, NAME_RATE = 25.0, 0.2  # how closely JPL's position and motion must agree
PLANETS = ["mercury", "venus", "mars", "jupiter", "saturn", "uranus", "neptune"]


def visits(rows):
    """Groups of images taken close together in time, from irsa.search rows."""
    groups = []
    for r in rows:
        if groups and r["mjd_mid"] - groups[-1][-1]["mjd_mid"] < VISIT_GAP_DAYS and r["mjd_mid"] - groups[-1][0]["mjd_mid"] < 1:
            groups[-1].append(r)
        else:
            groups.append([r])
    return groups


def pairs_for(ra, dec, at):
    """Images of the visit going on at time `at` (MJD), each with a reference image
    of the same sky from another date at the nearest wavelength."""
    rows = irsa.search(ra, dec, DETECTOR)
    for r in rows:
        r["um"] = wavelength.estimate(DETECTOR, r["region"], ra, dec)
    rows = [r for r in rows if r["um"]]
    visit = next((v for v in visits(rows) if v[0]["mjd_mid"] - 0.01 <= at <= v[-1]["mjd_mid"] + 0.01), None)
    if visit is None:
        raise NotFound("There is no visit at that time.")
    if len(visit) > MAX_IMAGES:  # keep the ones nearest the chosen time
        visit = sorted(sorted(visit, key=lambda r: abs(r["mjd_mid"] - at))[:MAX_IMAGES], key=lambda r: r["mjd_mid"])
    pairs = []
    for s in visit:
        others = [r for r in rows if abs(r["mjd_mid"] - s["mjd_mid"]) > MIN_GAP_DAYS]
        if not others:
            raise NotFound("SPHEREx has only visited this patch once, so there is nothing to compare with.")
        pairs.append(dict(science=s, reference=min(others, key=lambda r: abs(r["um"] - s["um"]))))
    return pairs


def fetch(pairs, ra, dec, size):
    urls = list(dict.fromkeys(p[k]["url"] for p in pairs for k in ("science", "reference")))
    got = dict(zip(urls, irsa.download_many([(u, ra, dec, size) for u in urls], workers=6)))
    return [(got[p["science"]["url"]], got[p["reference"]["url"]]) for p in pairs]


def _read(job):
    """Everything needed from one image, done in its own process."""
    (science, reference), ra, dec, pixels = job
    sci, ref = Cutout(science), Cutout(reference)
    diff, sigma = subtract(sci, ref)
    snr = matched_snr(diff, sigma)
    snr /= mad_std(snr[np.isfinite(diff)])
    grid, shape = north_up(ra, dec, pixels)
    flat = sci.image - smooth_background(sci.image)
    return dict(sci=sci, ref=ref, diff=diff, snr=snr, dets=detect(sci, ref),
                plain=matched_snr(flat, np.sqrt(np.where(sci.mask, np.nan, sci.variance))),
                on_grid=align(sci, grid, shape), ref_on_grid=align(ref, grid, shape))


def movers(images, ra, dec):
    """Tracks as [{image: detection}], strongest evidence first, and all detections."""
    t0 = images[0]["sci"].mjd_mid
    dets = [dict(d, image=k, hours=(im["sci"].mjd_mid - t0) * 24) for k, im in enumerate(images) for d in im["dets"]]
    for d in dets:
        d["east"], d["north"] = offsets(d["ra"], d["dec"], ra, dec)
    a = {k: np.array([d[k] for d in dets]) for k in ("hours", "east", "north", "image")}
    links = link_detections(a["hours"], a["east"], a["north"], a["image"], min_images=MIN_IMAGES, min_speed=MIN_SPEED)
    return [{dets[i]["image"]: dets[i] for i in idx} for idx in links], dets


def follow(track, images, grid, ra, dec):
    """One mover in every image: seen, seen faintly, or not seen and why."""
    seen = sorted(track)
    get = lambda k: np.array([track[i][k] for i in seen])
    fit = fit_track(get("hours"), get("east"), get("north"))
    t = get("hours")
    line = [np.polyfit(t, get(k), 1) for k in ("east", "north")]
    t0, out = images[0]["sci"].mjd_mid, []
    for k, im in enumerate(images):
        if k in track:
            d = track[k]
            out.append(place(grid, d["ra"], d["dec"], status="seen", snr=round(d["snr"], 1)))
            continue
        east, north = (np.polyval(p, (im["sci"].mjd_mid - t0) * 24) for p in line)
        gx, gy = (grid.wcs.crpix[0] - 1 - east / PIXEL_ARCSEC, grid.wcs.crpix[1] - 1 + north / PIXEL_ARCSEC)
        r, d = (float(v) for v in grid.all_pix2world(gx, gy, 0))
        x, y = im["sci"].pixel(r, d)
        i, j = round(y), round(x)
        h, w = im["snr"].shape
        if not (3 <= i < h - 3 and 3 <= j < w - 3 and 0 <= gx < grid.pixel_shape[0] and 0 <= gy < grid.pixel_shape[1]):
            out.append(place(grid, r, d, status="outside", why="It is outside this picture."))
            continue
        box = im["snr"][i - 1:i + 2, j - 1:j + 2]
        if box.max() >= FAINT and np.isfinite(im["diff"][i - 1:i + 2, j - 1:j + 2]).sum() > 6:
            c = centroid(im["diff"], *(np.array(np.unravel_index(box.argmax(), box.shape))[::-1] + (j - 1, i - 1)), half=2)
            if c and np.hypot(c[0] - x, c[1] - y) < 1.5:
                out.append(place(grid, *im["sci"].sky(*c), status="faint", snr=round(float(box.max()), 1)))
                continue
        out.append(place(grid, r, d, status="hidden", why=miss_reason(im["sci"], im["ref"], r, d)))
    return fit, out


def place(grid, ra, dec, **more):
    """Pixel position is measured from the top left, as in the PNG files."""
    x, y = grid.all_world2pix(ra, dec, 0)
    return dict(ra=round(ra, 6), dec=round(dec, 6), x=round(float(x), 2),
                y=round(float(grid.pixel_shape[1] - 1 - y), 2), **more)


def stars(images, grid, found):
    """Sources that stay put: peaks in all images added together, then measured in each."""
    stack = np.nanmedian([im["on_grid"] for im in images], axis=0)
    flat = stack - smooth_background(stack)
    snr = matched_snr(flat, np.full(flat.shape, mad_std(flat, ignore_nan=True)))
    snr /= mad_std(snr[np.isfinite(flat)])
    peak = (snr == maximum_filter(snr, 5)) & (snr > STAR_SNR) & np.isfinite(flat)
    peak[:3] = peak[-3:] = peak[:, :3] = peak[:, -3:] = False
    trail = [(p["x"], grid.pixel_shape[1] - 1 - p["y"]) for _, ps in found for p in ps]
    out = []
    for s, i, j in sorted(((snr[i, j], i, j) for i, j in zip(*np.nonzero(peak))), reverse=True):
        if any(np.hypot(j - x, i - y) < 4 for x, y in trail):
            continue  # a slow mover's own light, not a star
        if any(np.hypot(j - o["j"], i - o["i"]) < 12 and o["snr"] > 20 * s for o in out):
            continue  # diffraction spikes and glare of a much brighter star
        x, y = centroid(flat, j, i, half=2) or (j, i)
        ra, dec = (float(v) for v in grid.all_pix2world(x, y, 0))
        track = []
        for im in images:
            px, py = im["sci"].pixel(ra, dec)
            a, b = round(py), round(px)
            h, w = im["plain"].shape
            if not (2 <= a < h - 2 and 2 <= b < w - 2):
                track.append(None)
                continue
            v = float(im["plain"][a - 1:a + 2, b - 1:b + 2].max())
            c = centroid(im["sci"].image, b, a, half=2) if v >= FAINT else None
            track.append(place(grid, *im["sci"].sky(*c), snr=round(v, 1)) if c and np.hypot(c[0] - px, c[1] - py) < 1.5 else None)
        if sum(t is not None for t in track) >= max(2, len(images) // 2):
            out.append(dict(i=i, j=j, snr=s, ra=ra, dec=dec, x=x, y=y, track=track))
        if len(out) == MAX_STARS:
            break
    return [dict(id=f"S{n + 1}", kind="fixed", seen=sum(t is not None for t in o["track"]), snr=round(float(o["snr"]), 1),
                 **place(grid, o["ra"], o["dec"]), track=o["track"]) for n, o in enumerate(out)]


def known_objects(ra, dec, mjd, size):
    """Named Solar System objects near here at this moment: JPL's asteroid and comet
    list, plus the planets. Used only to put names on things already found."""
    sex = lambda v, unit: Angle(v, "deg").to_string(unit=unit, sep="-", precision=1, pad=True).replace("--", "M").removeprefix("+")
    when = Time(mjd, format="mjd")
    d = sex(abs(dec), "deg")
    r = requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api", timeout=100, params={
        "mpc-code": "500", "obs-time": f"{when.jd:.5f}", "fov-ra-center": sex(ra, "hourangle"),
        "fov-dec-center": ("M" if dec < 0 else "") + d, "fov-ra-hwidth": round(min(5, size / 2 / np.cos(np.radians(dec)) + 0.02), 4),
        "fov-dec-hwidth": size / 2 + 0.02, "vmag-lim": 18, "two-pass": "true", "suppress-first-pass": "true"})
    r.raise_for_status()
    j = r.json()
    if "n_second_pass" not in j and j.get("warning") != "no matching records":
        raise RuntimeError(f"unexpected answer from JPL: {str(j)[:200]}")
    out = []
    for name, hms, dms, *_, mag, ve, vn in j.get("data_second_pass") or []:
        sign = -1 if dms.strip().startswith("-") else 1
        g, m, s = (float(v) for v in re.findall(r"[\d.]+", dms))
        h, hm, hs = (float(v) for v in hms.split(":"))
        out.append(dict(name=re.sub(r"\s*\(.*\)$", "", name) if re.match(r"\d+ [A-Z]", name) else name, mag=float(re.sub(r"[^\d.]", "", mag) or 99),
                        ra=15 * (h + hm / 60 + hs / 3600), dec=sign * (g + m / 60 + s / 3600), rate=(float(ve), float(vn))))
    # JPL's list leaves out this comet, so ask for it by name. Its motion is averaged
    # over two of SPHEREx's 98-minute orbits, or the telescope's own movement would show.
    e = ephemeris("C/2025 N1", [mjd - 0.068, mjd, mjd + 0.068])
    east, north = offsets(e["ra"], e["dec"], e["ra"][1], e["dec"][1])
    out.append(dict(name="3I/ATLAS", mag=None, ra=float(e["ra"][1]), dec=float(e["dec"][1]),
                    rate=((east[2] - east[0]) / 3.264, (north[2] - north[0]) / 3.264)))
    for p in PLANETS:
        a, b = (get_body(p, Time(mjd + dt, format="mjd")).transform_to("icrs") for dt in (0, 1 / 24))
        e, n = offsets(b.ra.deg, b.dec.deg, a.ra.deg, a.dec.deg)
        out.append(dict(name=p.capitalize(), mag=None, ra=a.ra.deg, dec=a.dec.deg, rate=(e, n)))
    return out


def name_movers(result, known, mjd):
    """Attach a name where position AND motion both agree with JPL at time `mjd`."""
    hours = (mjd - result["images"][0]["mjd"]) * 24
    for m in result["movers"]:
        m["name"] = None
        for k in known:
            ke, kn = offsets(k["ra"], k["dec"], result["ra"], result["dec"])
            gap = np.hypot(m["east0"] + m["east_rate"] * hours - ke, m["north0"] + m["north_rate"] * hours - kn)
            rate = np.hypot(m["east_rate"] - k["rate"][0], m["north_rate"] - k["rate"][1])
            if gap < NAME_ARCSEC and rate < max(3, NAME_RATE * m["speed"]):
                m.update(name=k["name"], gap_arcsec=round(float(gap), 1), jpl_speed=round(float(np.hypot(*k["rate"])), 1))
    return result


def build(pairs, files, ra, dec, size, out, names=True):
    """Find, number and name everything; write catalog.json and the pictures to `out`."""
    pixels = int(round(size * 3600 / PIXEL_ARCSEC))
    grid, shape = north_up(ra, dec, pixels)
    grid.pixel_shape = shape
    middle = pairs[len(pairs) // 2]["science"]["mjd_mid"]
    with ThreadPoolExecutor(1) as side, ProcessPoolExecutor(4) as pool:
        asked = side.submit(known_objects, ra, dec, middle, size) if names else None
        images = list(pool.map(_read, [(f, ra, dec, pixels) for f in files]))
        tracks, dets = movers(images, ra, dec)
        found = [follow(t, images, grid, ra, dec) for t in tracks]
        fixed = stars(images, grid, found)
        try:
            known, naming = (asked.result() if asked else []), "ok" if asked else "skipped"
        except Exception as e:
            known, naming = [], f"JPL could not be reached ({type(e).__name__}), so nothing is named."
    out = Path(out)
    noise = float(np.median([mad_std(im["on_grid"], ignore_nan=True) for im in images]))
    listed = []
    for k, (im, p) in enumerate(zip(images, pairs)):
        sci = im["sci"]
        png(im["on_grid"], out / f"{k:02d}-image.png", -2 * noise, 150 * noise, 2 * noise)
        png(im["on_grid"] - im["ref_on_grid"], out / f"{k:02d}-difference.png", -12 * noise, 80 * noise, 3 * noise)
        listed.append(dict(time_utc=sci.date[:19] + "Z", mjd=round(sci.mjd_mid, 6), obs_id=p["science"]["obs_id"],
                           um=round(sci.wavelength_at(ra, dec), 3), source_url=p["science"]["url"],
                           reference_url=p["reference"]["url"], image=f"{k:02d}-image.png", difference=f"{k:02d}-difference.png"))
    moving = []
    used = 0
    for n, (track, (fit, places)) in enumerate(zip(tracks, found)):
        get = lambda k: [track[i][k] for i in sorted(track)]
        (er, e0), (nr, n0) = (np.polyfit(get("hours"), get(k), 1) for k in ("east", "north"))
        used += len(track)
        moving.append(dict(id=f"M{n + 1}", kind="moving", seen=sum(p["status"] in ("seen", "faint") for p in places),
                           speed=round(fit["speed"], 2), speed_err=round(fit["speed_err"], 2), direction=round(fit["direction"], 1),
                           scatter_arcsec=round(fit["scatter"], 2), east0=round(e0, 2), north0=round(n0, 2),
                           east_rate=round(er, 3), north_rate=round(nr, 3), track=places))
    result = dict(ra=ra, dec=dec, size=size, pixels=pixels, arcsec_per_pixel=PIXEL_ARCSEC, images=listed, movers=moving,
                  fixed=fixed, single_detections=len(dets) - used, naming=naming, enough_images=len(images) >= MIN_IMAGES)
    name_movers(result, known, middle)
    result["known_not_found"] = [dict(name=k["name"], mag=k["mag"]) for k in known if inside(k, ra, dec, size) and k["name"] not in {m["name"] for m in moving}]
    out.mkdir(parents=True, exist_ok=True)
    (out / "catalog.json").write_text(json.dumps(result, separators=(",", ":")))
    return result


def inside(k, ra, dec, size):
    e, n = offsets(k["ra"], k["dec"], ra, dec)
    return max(abs(e), abs(n)) < size * 1800


def field(name):
    f = FIELDS[name]
    return build(choose(name), paths(name), f["ra"], f["dec"], f["size"], f"web/public/data/tracks/{name}")


if __name__ == "__main__":
    for name in sys.argv[1:]:
        r = field(name)
        print(f"\n{name}: {len(r['images'])} images, {len(r['fixed'])} fixed, {r['single_detections']} single detections, naming {r['naming']}")
        for m in r["movers"]:
            print(f"  {m['id']} {m['name'] or 'unverified candidate'}: {m['seen']} of {len(r['images'])}, {m['speed']} ± {m['speed_err']} arcsec/h "
                  f"(JPL {m.get('jpl_speed')}, gap {m.get('gap_arcsec')})", [p["status"] + str(p.get("snr", "")) for p in m["track"]])
        print("  known, bright enough to list, not found:", [(k["name"], k["mag"]) for k in r["known_not_found"]])

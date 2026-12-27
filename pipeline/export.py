"""Write everything the website shows to web/public/data. Nothing is made up here:
images are SPHEREx pixels resampled north-up, positions come from Horizons, and
detections come from results/detections_*.json."""
import json
import time
from pathlib import Path

import numpy as np
from astropy.stats import mad_std
from astropy.time import Time
from astroquery.jplhorizons import Horizons
from PIL import Image

from pipeline.cutout import PIXEL_ARCSEC, Cutout, align, flag_bits, north_up
from pipeline.fields import FIELDS, choose, paths
from pipeline.horizons import CACHE, ephemeris

OUT = Path("web/public/data")
MATCH_ARCSEC = 2 * PIXEL_ARCSEC

OBJECTS = {
    "3i-atlas": dict(name="3I/ATLAS", target="C/2025 N1", kind="Interstellar comet",
                     fields=["comet-aug01", "comet-aug08", "comet-aug13", "comet"]),
    "ceres": dict(name="Ceres", target="1;", kind="Dwarf planet in the asteroid belt", fields=["ceres"]),
    "vesta": dict(name="Vesta", target="4;", kind="Asteroid", fields=["vesta"]),
    "juno": dict(name="Juno", target="3;", kind="Asteroid", fields=["juno"]),
    "hygiea": dict(name="Hygiea", target="10;", kind="Asteroid", fields=["hygiea"]),
    "psyche": dict(name="Psyche", target="16;", kind="Asteroid", fields=["psyche"]),
}
# Barycentres stand in for the planets with large moon systems; at this scale they coincide.
PLANETS = {"Mercury": ("199", 88), "Venus": ("299", 225), "Earth": ("399", 366), "Mars": ("4", 687),
           "Jupiter": ("5", 4333), "Saturn": ("6", 10759), "Uranus": ("7", 30687), "Neptune": ("8", 60190)}
T0, T1 = 60796, 61410                     # 2025-05-01 to 2027-01-06: covers every observation
CHECK_MJD = [60901.37, 61023.61, 61236.83]  # three dates off the sample grid, to test interpolation


def tdb(mjd_utc):
    return Time(mjd_utc, format="mjd", scale="utc").tdb.jd


def vectors(target, jd_tdb):
    """Heliocentric ecliptic J2000 position (AU) and velocity (AU/day) from Horizons."""
    jd = [round(float(j), 6) for j in np.atleast_1d(jd_tdb)]
    # "4;" is asteroid 4 (Vesta) but "4" is Mars, so the names must stay different.
    name = target.replace(";", "-small-body").replace("/", "_").replace(" ", "_")
    path = CACHE / f"vec_{name}_{jd[0]}_{jd[-1]}_{len(jd)}.json"
    if path.exists():
        return np.array(json.loads(path.read_text()))
    rows = []
    for i in range(0, len(jd), 40):
        for attempt in range(5):
            try:
                t = Horizons(id=target, location="500@10", epochs=jd[i:i + 40]).vectors(refplane="ecliptic")
                break
            except Exception:
                if attempt == 4:
                    raise
                time.sleep(2 * (attempt + 1))
        rows += [[float(r[k]) for k in ("x", "y", "z", "vx", "vy", "vz")] for r in t]
    if len(rows) != len(jd):
        raise RuntimeError(f"Horizons returned {len(rows)} of {len(jd)} vectors for {target}")
    path.write_text(json.dumps(rows))
    return np.array(rows)


def period_days(target):
    v = vectors(target, [tdb(61000.0)])[0]
    r, s2 = np.linalg.norm(v[:3]), v[3:] @ v[3:]
    mu = 0.01720209895**2
    a = 1 / (2 / r - s2 / mu)
    return 2 * np.pi * np.sqrt(a**3 / mu) if a > 0 else None


def body(target, period, step):
    """Dense samples over the mission (for motion) and the whole orbit (for the line)."""
    grid = np.arange(T0, T1 + step, step, dtype=float)
    path_t = np.linspace(61000 - period / 2, 61000 + period / 2, 160)
    return dict(start_mjd=T0, step_days=step,
                samples=np.round(vectors(target, tdb(grid)), 8).tolist(),
                orbit=np.round(vectors(target, tdb(path_t))[:, :3], 5).tolist())


def png(image, path, lo, hi, scale):
    """8-bit grey, asinh stretch. Masked pixels are transparent, never filled in."""
    v = (np.arcsinh(image / scale) - np.arcsinh(lo / scale)) / (np.arcsinh(hi / scale) - np.arcsinh(lo / scale))
    grey = np.nan_to_num(np.clip(v, 0, 1) * 255).astype(np.uint8)
    alpha = np.where(np.isfinite(image), 255, 0).astype(np.uint8)
    path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(np.dstack([grey, alpha])[::-1], "LA").save(path, optimize=True)  # row 0 at the top = north


def miss_reason(cut, ref, ra, dec):
    for c, words in ((cut, "this image"), (ref, "the comparison image")):
        x, y = c.pixel(ra, dec)
        i, j = round(y), round(x)
        if c.mask[i - 1:i + 2, j - 1:j + 2].any():
            bits = flag_bits(c.flag_header)
            box = c.flags[i - 1:i + 2, j - 1:j + 2]
            if c is cut and ((box >> bits["OVERFLOW"]) & 1).any():
                return "The object is so bright that it saturated the detector here."
            return f"A bad pixel in {words} sits on the object."
        box = c.image[i - 2:i + 3, j - 2:j + 3]
        if c is ref and np.nanmax(box) > 10 * mad_std(c.image, ignore_nan=True):
            return "A cosmic-ray hit in the comparison image sits on the object."
    return "Too faint to stand out from the noise."


def export_field(name, oid, first):
    f, pairs = FIELDS[name], choose(name)
    dets = json.load(open(f"results/detections_{name}.json"))
    grid, shape = north_up(f["ra"], f["dec"], int(round(f["size"] * 3600 / PIXEL_ARCSEC)))
    cuts = [(Cutout(s), Cutout(r)) for s, r in paths(name)]
    noise = float(np.median([mad_std(s.image, ignore_nan=True) for s, _ in cuts]))
    mjd = [s.mjd_mid for s, _ in cuts]
    pred, earth = ephemeris(f["target"], mjd), ephemeris(f["target"], mjd, location="500@399")
    hel = vectors(f["target"], tdb(np.array(mjd)))
    out = []
    for k, ((sci, ref), pair) in enumerate(zip(cuts, pairs)):
        stem = f"images/{oid}/{first + k:02d}"
        a, b = align(sci, grid, shape), align(ref, grid, shape)
        ra, dec = float(pred["ra"][k]), float(pred["dec"][k])
        # White is 80 times the noise, or the object's own peak if that is brighter.
        gx, gy = (round(float(v)) for v in grid.all_world2pix(ra, dec, 0))
        white = max(80 * noise, float(np.nanmax(a[max(0, gy - 4):gy + 5, max(0, gx - 4):gx + 5])))
        for im, kind in ((a, "image"), (b, "reference")):
            png(im, OUT / f"{stem}-{kind}.png", -2 * noise, white, 2 * noise)
        png(a - b, OUT / f"{stem}-difference.png", -12 * noise, white, 3 * noise)
        place = lambda r, d: (lambda x, y: dict(ra=round(r, 6), dec=round(d, 6), x=round(float(x), 2),
                                                y=round(float(shape[0] - 1 - y), 2)))(*grid.all_world2pix(r, d, 0))
        sep = lambda d: np.hypot((d["ra"] - ra) * np.cos(np.radians(dec)), d["dec"] - dec) * 3600
        near = min((d for d in dets if d["image"] == k), key=sep, default=None)
        hit = near is not None and sep(near) < MATCH_ARCSEC
        out.append(dict(
            object=OBJECTS[oid]["name"], field=name, time_utc=sci.date[:19] + "Z", mjd_utc=round(sci.mjd_mid, 6),
            patch=dict(ra=f["ra"], dec=f["dec"], pixels=shape[0], arcsec_per_pixel=PIXEL_ARCSEC),
            wavelength_um=round(sci.wavelength_at(ra, dec), 4), collection=pair["science"]["collection"],
            source_url=pair["science"]["url"], obs_id=pair["science"]["obs_id"],
            predicted=place(ra, dec),
            measured=dict(place(near["ra"], near["dec"]), offset_arcsec=round(float(sep(near)), 2)) if hit else None,
            snr=round(near["snr"], 1) if hit else None,
            miss_reason=None if hit else miss_reason(sci, ref, ra, dec),
            other_detections=sum(d["image"] == k for d in dets) - int(hit),
            earth_distance_au=round(float(earth["observer_au"][k]), 5), sun_distance_au=round(float(pred["sun_au"][k]), 5),
            speed_km_s=round(float(np.linalg.norm(hel[k][3:]) * 149597870.7 / 86400), 3),
            sky_motion_arcsec_hr=round(float(np.hypot(pred["ra_rate"][k], pred["dec_rate"][k])), 2),
            images={x: f"{stem}-{x}.png" for x in ("image", "reference", "difference")},
            reference=dict(obs_id=pair["reference"]["obs_id"], time_utc=ref.date[:19] + "Z",
                           wavelength_um=round(ref.wavelength_at(ra, dec), 4),
                           collection=pair["reference"]["collection"], source_url=pair["reference"]["url"])))
    return out


def main():
    tracks = json.load(open("results/tracks.json"))
    planets = {}
    for n, (code, period) in PLANETS.items():
        planets[n] = body(code, period, 2 if n == "Mercury" else 5)
    index = []
    checks = [dict(mjd_utc=m, positions={}) for m in CHECK_MJD]
    for oid, o in OBJECTS.items():
        obs = []
        for name in o["fields"]:
            obs += export_field(name, oid, len(obs))
        period = period_days(o["target"])
        data = dict(id=oid, name=o["name"], kind=o["kind"], observations=obs, tracks=[
            {k: t.get(k) for k in ("match", "n", "speed", "speed_err", "direction", "direction_err",
                                   "horizons_speed", "horizons_direction")} | dict(images=len(choose(name)), field=name)
            for name in o["fields"] for t in tracks.get(name, [])],
            motion=body(o["target"], period or 1400, 5), bound=period is not None)
        (OUT / f"{oid}.json").write_text(json.dumps(data, separators=(",", ":")))
        index.append(dict(id=oid, name=o["name"], kind=o["kind"], file=f"{oid}.json", observations=len(obs),
                          found=sum(x["measured"] is not None for x in obs)))
        print(oid, len(obs), "observations, found in", index[-1]["found"], [x["miss_reason"] for x in obs if x["miss_reason"]])
    targets = {n: c for n, (c, _) in PLANETS.items()} | {o["name"]: o["target"] for o in OBJECTS.values()}
    for n, t in targets.items():
        for c, v in zip(checks, vectors(t, tdb(np.array(CHECK_MJD)))):
            c["positions"][n] = [round(x, 8) for x in v[:3].tolist()]
    (OUT / "planets.json").write_text(json.dumps(planets, separators=(",", ":")))
    (OUT / "position-checks.json").write_text(json.dumps(checks))
    control = json.load(open("results/detections_control.json"))
    comet = json.load(open("results/phase2_score.json"))["comet"]
    (OUT / "index.json").write_text(json.dumps(dict(
        objects=index, control=dict(images=len(choose("control")), detections=len(control), tracks=len(tracks["control"])),
        comet_patch=dict(images=comet["images"], found=sum(r["found"] for r in comet["comet_per_image"]),
                         other_detections=comet["not_the_comet"], known_asteroids_not_found=comet["known_bodies_brighter_than_V21"]),
        pixel_arcsec=PIXEL_ARCSEC), indent=1))


if __name__ == "__main__":
    main()

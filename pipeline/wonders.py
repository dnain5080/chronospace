"""Colour pictures of galaxies and nebulae made from SPHEREx images.

SPHEREx sees infrared, which eyes cannot, so three wavelengths are shown as blue,
green and red. Several images are averaged per colour, which also fills most of the
pixels NASA flags as bad in any one image. Pixels bad in all of them stay black.

Every point of light found in a picture gets an ID (G for galaxies, S for stars and
anything unidentified) and facts from the NED and Gaia catalogues.

Run:  python -m pipeline.wonders            all scenes, photos and wonders.json
"""
import io
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.stats import mad_std
from astropy.wcs import WCS
from PIL import Image
from reproject import reproject_interp
from scipy.ndimage import maximum_filter

from pipeline import irsa, wavelength
from pipeline.catalog import place
from pipeline.cutout import PIXEL_ARCSEC, bad_pixel_mask, north_up
from pipeline.detect import matched_snr, smooth_background
from pipeline.facts import PHOTOS as BODIES
from pipeline.facts import far, identify, lookback
from pipeline.measure import centroid

OUT, PHOTOS, LOOPS, RAW = Path("web/public/data/wonders"), Path("web/public/data/photos"), Path("web/public/data/loops"), Path("data/raw")
TRACKED = ("comet", "uranus", "neptune", "ceres", "vesta", "juno", "hygiea", "psyche")
PER_COLOUR = 2
STARS = ((1, 0.95), (2, 1.40), (3, 2.10))        # detector and wavelength (micron) for blue, green, red
DUST = ((2, 1.25), (3, 2.10), (4, 3.29))         # 3.29 micron: glow of soot-like molecules where stars form
# Distances to nearby objects are quoted from NASA photo captions; `source` is the caption's ID.
# `z` marks pictures of a single nearby galaxy: see facts.identify.
SCENES = {
    "m51": dict(title="Whirlpool Galaxy", also="Messier 51", kind="Spiral galaxy with a smaller companion", ra=202.4696, dec=47.2152, size=0.2, colours=DUST,
                main=(202.4696, 47.1952), z=0.0016, distance="23 million light-years", source="PIA23128", photo="GSFC_20171208_Archive_e001925",
                line="Red marks soot-like dust along the arms, where new stars are forming. The smaller galaxy above is passing by."),
    "m82": dict(title="Cigar Galaxy", also="Messier 82", kind="Galaxy making stars unusually fast", ra=148.9685, dec=69.6797, size=0.15, colours=DUST,
                main=(148.9685, 69.6797), z=0.0006, distance="12 million light-years", source="PIA18840", photo="PIA08093",
                line="Dust is being blown out above and below the galaxy by the many stars forming inside it."),
    "sombrero": dict(title="Sombrero Galaxy", also="Messier 104", kind="Galaxy seen almost edge-on", ra=189.9976, dec=-11.6231, size=0.15, colours=STARS,
                     main=(189.9976, -11.6231), z=0.0036, distance="28 million light-years", source="PIA07899", photo="PIA15226",
                     line="The thin line is a ring of dust seen from the side. The glow around it is billions of older stars."),
    "centaurus-a": dict(title="Centaurus A", also="NGC 5128", kind="Giant galaxy that swallowed another", ra=201.3651, dec=-43.0191, size=0.2, colours=DUST,
                        main=(201.3651, -43.0191), z=0.0018, distance="11 million light-years", source="GSFC_20171208_Archive_e001893", photo="GSFC_20171208_Archive_e001893",
                        line="The orange band is dust left from a galaxy it collided with."),
    "coma": dict(title="Coma Cluster", also="Abell 1656", kind="A crowd of galaxies held together by gravity", ra=194.93, dec=27.97, size=0.2, colours=STARS,
                 cluster=0.024, photo="PIA09561", line="Nearly every yellowish dot here is a whole galaxy. Click any of them."),
    "3c273": dict(title="3C 273", also="First quasar identified", kind="Quasar", far=0.158339, ra=187.2779, dec=2.0524, size=0.1, colours=STARS,
                  line="The red dot in the middle is not a star. It is gas falling into a giant black hole in a very distant galaxy."),
    "crab": dict(title="Crab Nebula", also="Messier 1", kind="Remains of an exploded star, in our galaxy", ra=83.6331, dec=22.0145, size=0.15, colours=STARS,
                 main=(83.6331, 22.0145), distance="6,500 light-years", source="PIA21474", photo="PIA03606",
                 line="A cloud of gas thrown out when a star blew itself apart."),
    "ring": dict(title="Ring Nebula", also="Messier 57", kind="Gas shed by a dying star, in our galaxy", ra=283.3962, dec=33.0292, size=0.1, colours=DUST,
                 main=(283.3962, 33.0292), distance="2,000 light-years", source="GSFC_20171208_Archive_e001464", photo="GSFC_20171208_Archive_e001464",
                 line="A star like the Sun puffed off its outer layers at the end of its life."),
}
# Too bright for SPHEREx's detectors, or far wider than one small patch, so only NASA's photo is shown.
PHOTO_ONLY = {
    "orion": dict(title="Orion Nebula", kind="Cloud where stars are being born, in our galaxy", photo="PIA01322", distance="1,500 light-years", source="PIA01322"),
    "pleiades": dict(title="Pleiades", kind="Young star cluster in our galaxy", photo="PIA09263", distance="400 light-years", source="iss006e21378"),
    "andromeda": dict(title="Andromeda Galaxy", kind="The nearest large galaxy to our own", photo="PIA04921", distance="2.5 million light-years", source="PIA20970"),
}
MAX_IDS = 80


def choose(name):
    """The images nearest each wanted wavelength, remembered so reruns agree."""
    path = Path(f"data/raw/wonder_{name}.json")
    if path.exists():
        return json.loads(path.read_text())
    s, out = SCENES[name], []
    rows = irsa.search(s["ra"], s["dec"])
    for det, um in s["colours"]:
        near = [dict(r, um=wavelength.estimate(det, r["region"], s["ra"], s["dec"])) for r in rows if r["detector"] == det]
        near = sorted((r for r in near if r["um"]), key=lambda r: abs(r["um"] - um))[:PER_COLOUR]
        if not near:
            raise RuntimeError(f"no image near {um} micron for {name}")
        out.append(near)
    path.write_text(json.dumps(out))
    return out


def layer(path, grid, shape):
    """Sky-subtracted light on the common grid. The sky is the faintest tenth of the
    picture, because galaxies and nebulae can fill most of it."""
    with fits.open(path) as h:
        image = h["IMAGE"].data.astype(float) - h["ZODI"].data
        image[bad_pixel_mask(h["FLAGS"].data.astype(int), h["FLAGS"].header)] = np.nan
        wcs = WCS(h["IMAGE"].header)
    image -= np.nanpercentile(image, 10)
    return reproject_interp((image, wcs), grid, shape_out=shape, order="bilinear")[0]


def colour(layers, soft=6.0, white=400.0):
    """Lupton-style stretch: brightness is compressed, colour is kept."""
    scaled = []
    for im in layers:
        noise = 1.4826 * np.nanmedian(np.abs(im - np.nanmedian(im)))
        low = np.nanpercentile(im, 25)
        scaled.append((im - low) / max(noise, 1e-9))
    rgb = np.dstack(scaled)[..., ::-1]
    # Balance so that the typical bright pixel is neutral.
    total = np.nanmean(rgb, axis=2)
    bright = total > np.nanpercentile(total, 97)
    rgb = rgb / np.nanmedian(rgb[bright], axis=0) * np.nanmedian(total[bright])
    total = np.nanmean(rgb, axis=2)
    top = min(white, np.nanpercentile(total, 99.8))
    f = np.arcsinh(np.maximum(total, 0) / soft) / np.arcsinh(top / soft)
    out = rgb * (f / np.maximum(total, 1e-6))[..., None]
    out = out / np.maximum(1, np.nanmax(out, axis=2))[..., None]
    ok = np.isfinite(rgb).all(axis=2)
    return (np.where(ok[..., None], np.clip(np.nan_to_num(out), 0, 1), 0) * 255).astype(np.uint8), float(ok.mean())


def points(image, grid):
    """Every point of light in one colour, brightest first, at its sky position."""
    flat = image - smooth_background(image)
    noise = mad_std(flat, ignore_nan=True)
    snr = matched_snr(flat, np.full(flat.shape, noise))
    snr /= mad_std(snr[np.isfinite(flat)])
    peak = (snr == maximum_filter(snr, 5)) & (snr > 8) & np.isfinite(flat)
    peak[:3] = peak[-3:] = peak[:, :3] = peak[:, -3:] = False
    out = []
    for s, i, j in sorted(((snr[i, j], i, j) for i, j in zip(*np.nonzero(peak))), reverse=True):
        x, y = centroid(flat, j, i, half=2) or (j, i)
        ra, dec = (float(v) for v in grid.all_pix2world(x, y, 0))
        out.append(dict(kind="fixed", snr=round(float(s), 1), **place(grid, ra, dec)))
    return out


def nasa(id):
    return f"https://images.nasa.gov/details/{id}"


def photo(id):
    """Keep a web-sized copy of a NASA photo, and its title and credit."""
    PHOTOS.mkdir(parents=True, exist_ok=True)
    file, info = PHOTOS / f"{id}.jpg", RAW / f"photo_{id}.json"
    if not info.exists():
        r = requests.get("https://images-api.nasa.gov/search", params=dict(nasa_id=id), timeout=40)
        r.raise_for_status()
        d = r.json()["collection"]["items"][0]["data"][0]
        info.write_text(json.dumps(dict(title=d["title"], credit=d.get("secondary_creator") or "NASA Goddard")))
    if not file.exists():
        for size in ("medium", "small", "orig"):
            r = requests.get(f"https://images-assets.nasa.gov/image/{id}/{id}~{size}.jpg", timeout=60)
            if r.ok:
                im = Image.open(io.BytesIO(r.content)).convert("RGB")
                im.thumbnail((1000, 1000))
                im.save(file, quality=86)
                break
        else:
            raise RuntimeError(f"no photo {id}")
    return dict(json.loads(info.read_text()), file=f"data/photos/{id}.jpg", url=nasa(id))


def make(name):
    s, picks = SCENES[name], choose(name)
    n = int(round(s["size"] * 3600 / PIXEL_ARCSEC))
    grid, shape = north_up(s["ra"], s["dec"], n)
    grid.pixel_shape = shape
    files = irsa.download_many([(r["url"], s["ra"], s["dec"], s["size"]) for c in picks for r in c], workers=6)
    layers, i = [], 0
    for c in picks:
        layers.append(np.nanmean([layer(f, grid, shape) for f in files[i:i + len(c)]], axis=0))
        i += len(c)
    rgb, good = colour(layers)
    OUT.mkdir(parents=True, exist_ok=True)
    Image.fromarray(rgb[::-1]).save(OUT / f"{name}.png", optimize=True)
    mjd = float(np.mean([r["mjd_mid"] for c in picks for r in c]))
    found = points(layers[1], grid)
    main = None
    if "main" in s:  # the subject itself, which is much larger than a point
        is_galaxy = "z" in s
        main = dict(id="G1" if is_galaxy else "N1", kind="fixed", type="galaxy" if is_galaxy else "nebula", main=True, **place(grid, *s["main"]),
                    facts=dict(title=f"{s['title']} ({s['also']})", kind=s["kind"], groups=[dict(title="What we know", rows=[["Distance", s["distance"]]])],
                               sources=[["NASA photo caption", nasa(s["source"])]]))
        found = [f for f in found if np.hypot(f["x"] - main["x"], f["y"] - main["y"]) > 4]
    things = identify(found, s["ra"], s["dec"], s["size"], mjd, s.get("z"), s.get("cluster"))
    if "z" in s or s.get("main"):  # inside a galaxy or nebula, unnamed knots are pieces of it
        things = [t for t in things if t["type"] != "unknown"]
    things = [t for t in things if t["type"] == "galaxy"] + [t for t in things if t["type"] != "galaxy"]
    if main:
        things.insert(0, main)
    count = {}
    for t in things:  # number again, now that the list is final
        letter = t["id"][0]
        count[letter] = count.get(letter, 0) + 1
        t["id"] = f"{letter}{count[letter]}"
    return dict(id=name, title=s["title"], also=s["also"], kind=s["kind"], line=s["line"], distance=s.get("distance") or "about " + far(lookback(s.get("cluster") or s["far"])), ra=s["ra"], dec=s["dec"], size=s["size"],
                pixels=n, usable=round(good, 3), image=f"data/wonders/{name}.png",
                colours=[dict(um=round(float(np.mean([r["um"] for r in c])), 2), images=len(c), source_url=c[0]["url"]) for c in picks],
                photo=photo(s["photo"]) if "photo" in s else None, objects=things[:MAX_IDS])


def loop(name):
    """A small film strip of a tracked object: the same piece of sky cut from every image
    in which it was measured, side by side in one PNG."""
    c = json.loads(Path(f"web/public/data/tracks/{name}/catalog.json").read_text())
    m = c["movers"][0]
    seen = [(k, p) for k, p in enumerate(m["track"]) if p["status"] in ("seen", "faint")]
    x, y = (np.array([p[k] for _, p in seen]) for k in "xy")
    w = int(max(np.ptp(x), np.ptp(y)) + 16)
    w = min(max(w, 40), c["pixels"])
    left, top = (int(np.clip(round((v.min() + v.max()) / 2 - w / 2), 0, c["pixels"] - w)) for v in (x, y))
    strip = Image.new("L", (w * len(seen), w))
    for n, (k, _) in enumerate(seen):
        im = Image.open(f"web/public/data/tracks/{name}/{c['images'][k]['image']}").convert("L")
        strip.paste(im.crop((left, top, left + w, top + w)), (n * w, 0))
    LOOPS.mkdir(parents=True, exist_ok=True)
    strip.save(LOOPS / f"{name}.png", optimize=True)
    hours = (c["images"][seen[-1][0]]["mjd"] - c["images"][seen[0][0]]["mjd"]) * 24
    return dict(id=name, title=m["facts"]["title"], kind=m["facts"]["kind"], width=w, frames=len(seen), hours=round(hours, 1), speed=m["speed"],
                times=[c["images"][k]["time_utc"] for k, _ in seen], at=[[round(p["x"] - left, 1), round(p["y"] - top, 1)] for _, p in seen], image=f"data/loops/{name}.png")


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        scenes = list(pool.map(make, SCENES))
        extra = list(pool.map(lambda i: dict(PHOTO_ONLY[i], id=i, photo=photo(PHOTO_ONLY[i]["photo"]), source=nasa(PHOTO_ONLY[i]["source"])), PHOTO_ONLY))
        bodies = dict(zip(BODIES, pool.map(photo, BODIES.values())))
    (OUT.parent / "wonders.json").write_text(json.dumps(dict(scenes=scenes, photos=extra, bodies=bodies, loops=[loop(n) for n in TRACKED]), separators=(",", ":"), ensure_ascii=False))
    for r in scenes:
        g = [o for o in r["objects"] if o["type"] in ("galaxy",)]
        print(r["id"], r["pixels"], "px, usable", r["usable"], len(r["objects"]), "IDs,", len(g), "galaxies:",
              [(o["id"], o["facts"]["title"], *[x[1] for q in o["facts"]["groups"] for x in q["rows"]][:1]) for o in g[:6]])

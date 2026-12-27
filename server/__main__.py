"""Wanderer's small server: serves the website and answers coordinate searches.

Run:  .venv/bin/python -m server          then open http://127.0.0.1:8787

It exists because IRSA does not let web pages read its data directly. It only
ever fetches from NASA's archives: an image address sent by the browser must match
IRSA's SPHEREx folder exactly. Run this way it listens only on this computer.

On a web host (api/index.py) each request can reach a different copy of this
server, so no answer may depend on an earlier request.
"""
import base64
import json
import math
import os
import re
import sys
import threading
import time
import traceback
from collections import OrderedDict
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np
import requests
from astropy.time import Time

from pipeline import catalog, gaia, irsa, most, names, spectrum, spot, wavelength, wise
from pipeline.facts import annotate
from pipeline.cutout import PIXEL_ARCSEC, Cutout, align, flag_bits, north_up
from pipeline.store import RAW, tidy

ROOT = Path(__file__).parent.parent
SITE = ROOT / "web/dist.nosync"
LIVE = RAW / "live"         # catalogues made for visitors
SIZES = (0.05, 0.1, 0.15, 0.25)     # degrees
IRSA_SLOTS = threading.Semaphore(6)  # be polite: at most 6 downloads at once
TRACK_SLOT = threading.Semaphore(1)   # finding movers keeps four processor cores busy
_searches, _answers, _lock = OrderedDict(), OrderedDict(), threading.Lock()
HOSTED = bool(os.environ.get("WANDERER_HOSTED"))
HOUR = 3600
# Hosted: how long the host may repeat an answer to other visitors, so NASA is asked less often.
REMEMBER = {"/api/frame": 720 * HOUR, "/api/before": 720 * HOUR, "/api/flux": 720 * HOUR, "/api/stars": 720 * HOUR, "/api/near": 720 * HOUR, "/api/published": 720 * HOUR,
            "/api/search": 6 * HOUR, "/api/target": 6 * HOUR, "/api/find": 6 * HOUR, "/api/visits": 6 * HOUR, "/api/name": 24 * HOUR, "/api/track": 24 * HOUR}


class BadRequest(Exception):
    pass


def number(q, name, low, high):
    try:
        v = float(q[name][0])
    except (KeyError, ValueError):
        raise BadRequest(f"{name} is missing or not a number")
    if not (math.isfinite(v) and low <= v <= high):
        raise BadRequest(f"{name} must be between {low} and {high}")
    return v


def place(q):
    ra, dec, size = number(q, "ra", 0, 360), number(q, "dec", -90, 90), number(q, "size", 0, 1)
    if size not in SIZES:
        raise BadRequest(f"size must be one of {SIZES}")
    return round(ra, 5), round(dec, 5), size


def images_at(ra, dec):
    """All images covering a point (remembered, so frames need no new search)."""
    key = (ra, dec)
    with _lock:
        if key in _searches:
            _searches.move_to_end(key)
            return _searches[key]
    rows = irsa.search(ra, dec)
    with _lock:
        _searches[key] = rows
        while len(_searches) > 50:
            _searches.popitem(last=False)
    return rows


def search(q):
    ra, dec, size = place(q)
    band = int(number(q, "band", 1, 6))
    out = []
    for r in images_at(ra, dec):
        um = wavelength.estimate(r["detector"], r["region"], ra, dec) if r["detector"] == band else None
        if um:
            out.append(dict(id=r["obs_id"], time_utc=Time(r["mjd_mid"], format="mjd").isot[:19] + "Z",
                            mjd=r["mjd_mid"], um=round(um, 4), collection=r["collection"], source_url=r["url"]))
    return dict(ra=ra, dec=dec, size=size, band=band, pixels=int(round(size * 3600 / PIXEL_ARCSEC)),
                arcsec_per_pixel=PIXEL_ARCSEC, images=out)


def frame(q):
    """One image on a north-up grid: float32 MJy/sr, background removed, NaN = masked."""
    ra, dec, size = place(q)
    band, oid = int(number(q, "band", 1, 6)), q.get("id", [""])[0]
    row = next((r for r in images_at(ra, dec) if r["obs_id"] == oid and r["detector"] == band), None)
    if row is None:
        raise BadRequest("that image does not cover these coordinates")
    with IRSA_SLOTS:
        path = irsa.download(row["url"], ra, dec, size)
    cut = Cutout(path)
    grid, shape = north_up(ra, dec, int(round(size * 3600 / PIXEL_ARCSEC)))
    image = align(cut, grid, shape)[::-1]  # first row = north
    um, width = wavelength.at_cutout_pixel(cut.header, *cut.pixel(ra, dec))
    x, y = (round(v) for v in cut.pixel(ra, dec))
    core = cut.flags[max(0, y - 1):y + 2, max(0, x - 1):x + 2]
    flags = {n: int(((cut.flags >> b) & 1).sum()) for n, b in flag_bits(cut.flag_header).items()}
    meta = dict(id=oid, um=round(um, 4), width_um=round(width, 4), astrometry_ok=cut.finast == 0,
                too_bright=bool(((core >> flag_bits(cut.flag_header)["OVERFLOW"]) & 1).any()),
                masked_fraction=round(float(cut.mask.mean()), 4), flags={n: c for n, c in flags.items() if c},
                time_utc=cut.date[:19] + "Z", mjd=cut.mjd_mid)
    return meta, image.astype("<f4").tobytes()


def stars(q):
    """Gaia DR3 stars: position in 2016, motion (mas/yr) and brightness."""
    ra, dec, size = place(q)
    t = gaia.stars(ra, dec, size * 0.75)
    clean = lambda c: np.nan_to_num(np.ma.filled(np.ma.array(t[c], dtype=float), np.nan), nan=0 if "pm" in c else 99)
    rp = clean("phot_rp_mean_mag")
    keep = np.argsort(rp)[:150]
    cols = [clean(c)[keep] for c in ("ra", "dec", "pmra", "pmdec")] + [rp[keep]]
    return dict(epoch=2016.0, columns=["ra", "dec", "pmra", "pmdec", "rp"],
                stars=[[round(float(v), 7) for v in s] for s in zip(*cols)])


def find(q):
    """Visits in which SPHEREx photographed a named asteroid or planet often enough to follow it."""
    name = q.get("name", [""])[0].strip()
    if not re.fullmatch(r"[\w .'/()-]{1,40}", name):
        raise BadRequest("Type a name or number, such as Juno, 704 or Neptune.")
    return most.find(name, catalog.DETECTOR)


def typed_name(q):
    name = " ".join(q.get("name", [""])[0].split())
    if not re.fullmatch(r"[\w .'’*+/()\[\]-]{1,60}", name):
        raise BadRequest("Type the name of a star, galaxy or asteroid, such as Barnard’s Star, M51 or Juno.")
    return name.replace("’", "'")


def name(q):
    """Where something is on the sky, from its name."""
    return names.place(typed_name(q))


def target(q):
    """What to follow, and every image that shows it with its place in each. Remembered for a day."""
    asked = typed_name(q).lower() if "name" in q else (number(q, "ra", 0, 360), number(q, "dec", -90, 90))
    with _lock:
        made, answer = _answers.get(asked, (0, None))
        if answer and time.time() - made < 86400:
            return answer
    if "name" in q:
        p = names.place(typed_name(q))
    else:
        ra, dec = round(number(q, "ra", 0, 360), 5), round(number(q, "dec", -90, 90), 5)
        p = dict(name=None, ra=ra, dec=dec, called=None, type=None, star=names.star_at(ra, dec, names.NOW))
    if p.get("moving"):
        p["name"], images = spectrum.moving_images(p["name"])
        p["star"] = None
    else:
        images = spectrum.fixed_images(images_at(p["ra"], p["dec"]), p["ra"], p["dec"], p["star"])
        p["moving"] = False
    spectrum.number_visits(images)
    for i in images:
        i["step"] = spectrum.step_of(i["band"], i["um"])
    key = p["name"] if p["moving"] else f"{p['ra']:.5f}_{p['dec']:+.5f}"
    show = ("id", "band", "um", "mjd", "ra", "dec", "release", "visit", "step", "url", "sun_au", "earth_au", "phase")
    answer = dict(p, key=key, images=[{k: i[k] for k in show if k in i} for i in images])
    with _lock:
        _answers[asked] = (time.time(), answer)
        while len(_answers) > 20:
            _answers.popitem(last=False)
    return answer


def published(q):
    """The same star's brightness in 2MASS and WISE. Asked separately, because it is the slowest part."""
    ra, dec = number(q, "ra", 0, 360), number(q, "dec", -90, 90)
    star = None
    if "epoch" in q:  # where its catalogue saw it, and how it moves
        star = dict(ra=number(q, "star_ra", 0, 360), dec=number(q, "star_dec", -90, 90), pmra=number(q, "pmra", -2e4, 2e4),
                    pmdec=number(q, "pmdec", -2e4, 2e4), epoch=number(q, "epoch", 40000, 70000))
    return dict(published=spectrum.published(star, ra, dec))


def flux(q):
    """The target's brightness in one image from the list `target` gave."""
    url = q.get("url", [""])[0]
    m = irsa.IMAGE_URL.fullmatch(url)
    if not m:
        raise BadRequest("That is not a SPHEREx image in NASA's archive.")
    image = dict(id=m[1], band=int(m[2]), url=url, ra=number(q, "ra", 0, 360), dec=number(q, "dec", -90, 90), mjd=number(q, "mjd", 60000, 70000))
    centre = (round(number(q, "ra0", 0, 360), 4), round(number(q, "dec0", -90, 90), 4)) if "ra0" in q else None
    with IRSA_SLOTS:
        return spectrum.flux(image, q.get("itself", [None])[0], centre)


def near(q):
    """Gaia stars in one square of the sky, for spectrum.neighbours."""
    return dict(stars=spectrum.cell(int(number(q, "i", 0, 1200)), int(number(q, "j", -300, 300))))


def shared_cell(i, j):
    """Ask through the site's own address, where the host keeps the answer for all copies of this server."""
    try:
        r = requests.get(f"https://{os.environ['VERCEL_PROJECT_PRODUCTION_URL']}/api/near", params=dict(i=i, j=j), timeout=100)
        r.raise_for_status()
        return r.json()["stars"]
    except (KeyError, ValueError, requests.RequestException):
        return spectrum.cell(i, j)


if HOSTED:
    spectrum.ask_cell = shared_cell


def before(q):
    """The same patch in 2010, by WISE: float32 on a north-up grid, first row = north."""
    ra, dec, size = place(q)
    with IRSA_SLOTS:
        image, meta = wise.picture(ra, dec, size, wise.band_for(int(number(q, "band", 1, 6))))
    return meta, image[::-1].astype("<f4").tobytes()


def check(q):
    """What is known about something a visitor saw in two images."""
    a, b = ({k: number(q, k + n, *r) for k, r in (("ra", (0, 360)), ("dec", (-90, 90)), ("mjd", (55000, 70000)))} for n in "12")
    if abs(a["mjd"] - b["mjd"]) < 0.01:
        raise BadRequest("Mark it in two images taken at different times.")
    return spot.check(*sorted((a, b), key=lambda p: p["mjd"]))


def visits(q):
    """Visits to a position with enough images to follow something moving."""
    ra, dec = number(q, "ra", 0, 360), number(q, "dec", -90, 90)
    rows = [r for r in images_at(round(ra, 5), round(dec, 5)) if r["detector"] == catalog.DETECTOR
            and wavelength.estimate(r["detector"], r["region"], ra, dec)]
    out = [dict(ra=round(ra, 5), dec=round(dec, 5), at=round(v[len(v) // 2]["mjd_mid"], 4), images=min(len(v), catalog.MAX_IMAGES),
                date=Time(v[0]["mjd_mid"], format="mjd").isot[:10], hours=round((v[-1]["mjd_mid"] - v[0]["mjd_mid"]) * 24, 1), mag=None)
           for v in catalog.visits(rows) if len(v) >= catalog.MIN_IMAGES]
    return dict(name=None, visits=sorted(out, key=lambda v: -v["images"]))


def track(q):
    """Find and number everything in one visit. Slow the first time, then remembered."""
    ra, dec, at = round(number(q, "ra", 0, 360), 5), round(number(q, "dec", -90, 90), 5), round(number(q, "at", 60000, 70000), 4)
    slow = q.get("slow") == ["1"]  # planets: several days of images instead of one visit
    size = most.SLOW_SIZE if slow else most.SIZE
    key = f"{ra:.5f}_{dec:+.5f}_{at:.4f}" + ("_slow" if slow else "")
    done = LIVE / key / "catalog.json"
    with TRACK_SLOT:
        if not done.exists():
            pairs = catalog.pairs_for(ra, dec, at, slow)
            catalog.build(pairs, catalog.fetch(pairs, ra, dec, size), ra, dec, size, LIVE / key, slow=slow)
        result = json.loads(done.read_text())
        if result.get("facts_missing", True):  # made before facts existed, or a service was down
            done.write_text(json.dumps(annotate(result), ensure_ascii=False))
    if HOSTED:  # the next request may reach a server without these files, so the pictures go along
        read = lambda n: "data:image/png;base64," + base64.b64encode((LIVE / key / n).read_bytes()).decode()
        return dict(result, folder="", pictures={i[k]: read(i[k]) for i in result["images"] for k in ("image", "difference")})
    return dict(result, folder=f"live/{key}/")


def unfinished(answer):
    """True if a service was down while this was made, so it must not be repeated to others."""
    return bool(answer.get("facts_missing") or answer.get("silent") or str(answer.get("naming", "ok")) != "ok")


class Handler(SimpleHTTPRequestHandler):
    def do_GET(self):
        url = urlparse(self.path)
        q = parse_qs(url.query)
        if HOSTED and url.path in ("/api/index", "/api/index.py"):  # the host may pass the request on under this name
            url = url._replace(path="/api/" + q.get("route", [""])[0])
        if m := re.fullmatch(r"/live/([\d.+_-]+(?:_slow)?)/(\d\d-(?:image|difference)\.png)", url.path):
            file = LIVE / m[1] / m[2]
            return self.reply(200, file.read_bytes(), "image/png") if file.is_file() else self.reply_json(404, dict(error="no such picture"))
        if not url.path.startswith("/api/"):
            return self.reply_json(404, dict(error="unknown request")) if HOSTED else super().do_GET()
        self.remember = REMEMBER.get(url.path, 0) if HOSTED else 0
        try:
            if url.path in ("/api/frame", "/api/before"):
                meta, body = (frame if url.path == "/api/frame" else before)(q)
                return self.reply(200, body, "application/octet-stream", json.dumps(meta))
            handler = {"/api/search": search, "/api/stars": stars, "/api/find": find, "/api/visits": visits, "/api/track": track, "/api/name": name, "/api/target": target, "/api/flux": flux, "/api/published": published, "/api/near": near,
                       "/api/check": check}.get(url.path)
            if handler is None:
                return self.reply_json(404, dict(error="unknown request"))
            answer = handler(q)
            if unfinished(answer):
                self.remember = 0
            self.reply_json(200, answer)
        except (BadRequest, most.NotFound) as e:
            self.reply_json(400, dict(error=str(e)))
        except (BrokenPipeError, ConnectionResetError):
            pass  # the visitor moved on
        except Exception as e:
            traceback.print_exc()
            self.reply_json(502, dict(error=f"NASA's archive did not return usable data ({type(e).__name__})"))
        finally:
            if HOSTED:
                tidy(300)

    def reply_json(self, code, data):
        self.reply(code, json.dumps(data).encode(), "application/json")

    def reply(self, code, body, kind, meta=None):
        self.send_response(code)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(body)))
        if code == 200 and getattr(self, "remember", 0):
            self.send_header("CDN-Cache-Control", f"public, max-age={self.remember}")
        if meta:
            self.send_header("X-Frame-Info", meta)
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, fmt, *args):
        if not re.search("/api/(frame|flux)", str(args[0] if args else "")):
            super().log_message(fmt, *args)


class Server(ThreadingHTTPServer):
    daemon_threads = True
    request_queue_size = 128  # a page asks for many images at once; the default of 5 drops some


def main(port=8787):
    if not SITE.exists():
        print("Note: web/dist.nosync is missing. Run 'npm run build' in web/ to serve the website too.")
    server = Server(("127.0.0.1", port), partial(Handler, directory=str(SITE)))
    print(f"Wanderer is running at http://127.0.0.1:{port}  (Ctrl+C to stop)", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8787)

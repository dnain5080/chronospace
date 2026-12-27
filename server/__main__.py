"""Wanderer's small server: serves the website and answers coordinate searches.

Run:  .venv/bin/python -m server          then open http://127.0.0.1:8787

It exists because IRSA does not let web pages read its data directly. It only
ever fetches images that its own IRSA search returned, never an address sent by
the browser, and listens only on this computer.
"""
import json
import math
import sys
import threading
import traceback
from collections import OrderedDict
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np
from astropy.time import Time

from pipeline import gaia, irsa, wavelength
from pipeline.cutout import PIXEL_ARCSEC, Cutout, align, flag_bits, north_up

ROOT = Path(__file__).parent.parent
SITE = ROOT / "web/dist.nosync"
SIZES = (0.05, 0.1, 0.15, 0.25)     # degrees
IRSA_SLOTS = threading.Semaphore(6)  # be polite: at most 6 downloads at once
_searches, _lock = OrderedDict(), threading.Lock()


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
    flags = {n: int(((cut.flags >> b) & 1).sum()) for n, b in flag_bits(cut.flag_header).items()}
    meta = dict(id=oid, um=round(um, 4), width_um=round(width, 4), astrometry_ok=cut.finast == 0,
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


class Handler(SimpleHTTPRequestHandler):
    def do_GET(self):
        url = urlparse(self.path)
        if not url.path.startswith("/api/"):
            return super().do_GET()
        q = parse_qs(url.query)
        try:
            if url.path == "/api/frame":
                meta, body = frame(q)
                return self.reply(200, body, "application/octet-stream", json.dumps(meta))
            handler = {"/api/search": search, "/api/stars": stars}.get(url.path)
            if handler is None:
                return self.reply_json(404, dict(error="unknown request"))
            self.reply_json(200, handler(q))
        except BadRequest as e:
            self.reply_json(400, dict(error=str(e)))
        except (BrokenPipeError, ConnectionResetError):
            pass  # the visitor moved on
        except Exception as e:
            traceback.print_exc()
            self.reply_json(502, dict(error=f"NASA's archive did not return usable data ({type(e).__name__})"))

    def reply_json(self, code, data):
        self.reply(code, json.dumps(data).encode(), "application/json")

    def reply(self, code, body, kind, meta=None):
        self.send_response(code)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(body)))
        if meta:
            self.send_header("X-Frame-Info", meta)
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, fmt, *args):
        if "/api/frame" not in str(args[0] if args else ""):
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

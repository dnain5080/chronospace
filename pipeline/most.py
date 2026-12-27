"""When did SPHEREx photograph a named asteroid? JPL turns the name into a number and
IRSA's Moving Object Search Tool (MOST) lists the images that crossed its path."""
import re
import time

import numpy as np
import requests

SBDB = "https://ssd-api.jpl.nasa.gov/sbdb.api"
MOST = "https://irsa.ipac.caltech.edu/cgi-bin/MOST/nph-most"
SIZE = 0.25             # degrees, width of the patch that will be searched
MAX_IMAGES = 16


class NotFound(Exception):
    """Nothing matches the request; the message is written for the visitor."""


def identify(name):
    """JPL's record for an asteroid name or number, or NotFound in plain words."""
    r = requests.get(SBDB, params={"sstr": name}, timeout=30)
    j = r.json()
    if "object" not in j:
        if "list" in j:
            some = ", ".join(x["name"].strip() for x in j["list"][:5])
            raise NotFound(f"Several objects match that name: {some}. Type one of these in full.")
        raise NotFound("JPL has no asteroid with that name or number.")
    o = j["object"]
    if not o["kind"].startswith("a"):
        raise NotFound(f"{o['fullname'].strip()} is a comet. Name search works for asteroids only; use its position instead.")
    return dict(name=re.sub(r"\s*\(.*\)$", "", o["fullname"].strip()) or o["fullname"].strip(), spkid=o["spkid"])


def parse(votable, detector):
    """Rows of a MOST answer for one detector: time, position, brightness."""
    if 'value="ERROR"' in votable:
        raise RuntimeError("MOST reported an error")
    fields = re.findall(r'<FIELD[^>]*name="([^"]+)"', votable)
    rows = []
    for tr in re.findall(r"<TR>(.*?)</TR>", votable, re.S):
        r = dict(zip(fields, re.findall(r"<TD>(.*?)</TD>", tr)))
        if r.get("productid") == f"D{detector}":
            rows.append(dict(mjd=(float(r["mjd_start"]) + float(r["mjd_end"])) / 2, date=r["start_date"][:10],
                             ra=float(r["ra_obj"]), dec=float(r["dec_obj"]), mag=float(r["vmag"])))
    return sorted(rows, key=lambda r: r["mjd"])


def visits(rows, min_images=5, gap_days=0.6):
    """Groups of images close in time, during which the asteroid stays inside one patch."""
    groups = []
    for r in rows:
        g = groups[-1] if groups else None
        if g and r["mjd"] - g[-1]["mjd"] < gap_days and r["mjd"] - g[0]["mjd"] < 1 and _apart(g[0], r) < SIZE * 0.7:
            g.append(r)
        else:
            groups.append([r])
    out = []
    for g in groups:
        if len(g) < min_images:
            continue
        ra = np.degrees(np.angle(np.mean(np.exp(1j * np.radians([r["ra"] for r in g]))))) % 360
        # Rounded, so the patch is not centred on the asteroid.
        out.append(dict(ra=round(round(ra / 0.05) * 0.05 % 360, 2), dec=round(round(np.mean([r["dec"] for r in g]) / 0.05) * 0.05, 2),
                        at=round(g[len(g) // 2]["mjd"], 4), date=g[0]["date"], images=min(len(g), MAX_IMAGES),
                        hours=round((g[-1]["mjd"] - g[0]["mjd"]) * 24, 1), mag=round(g[0]["mag"], 1)))
    return sorted(out, key=lambda v: -v["images"])


def _apart(a, b):
    """Degrees between two nearby places, also across RA 0/360."""
    return np.hypot(((a["ra"] - b["ra"] + 180) % 360 - 180) * np.cos(np.radians(a["dec"])), a["dec"] - b["dec"])


def find(name, detector, begin="2025 05 01", end="2026 12 31"):
    body = identify(name)
    for attempt in range(3):  # MOST sometimes fails to reach Horizons; asking again helps
        r = requests.get(MOST, timeout=60, params={
            "catalog": "spherex", "input_type": "naifid_input", "obj_naifid": body["spkid"],
            "obs_begin": begin, "obs_end": end, "output_mode": "VOTable"})
        r.raise_for_status()
        if 'value="ERROR"' not in r.text:
            break
        time.sleep(1 + attempt)
    return dict(name=body["name"], visits=visits(parse(r.text, detector)))

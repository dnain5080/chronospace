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
# Planets creep along at 1 to 2 arcsec an hour, so they are followed for days, not hours.
PLANETS = {"uranus": "799", "neptune": "899"}
OTHER_PLANETS = ("mercury", "venus", "earth", "mars", "jupiter", "saturn")
SLOW_SIZE, SLOW_DAYS, SLOW_MIN_IMAGES, SLOW_MIN_MOVE = 0.15, 8, 10, 30 / 3600  # degrees, days, images, degrees


class NotFound(Exception):
    """Nothing matches the request; the message is written for the visitor."""


def identify(name):
    """JPL's record for an asteroid name or number, or NotFound in plain words."""
    if name.lower() in PLANETS:
        return dict(name=name.capitalize(), spkid=PLANETS[name.lower()])
    if name.lower() in OTHER_PLANETS:
        raise NotFound(f"{name.capitalize()} can't be looked up here. The planets that work are Uranus and Neptune.")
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


def table(votable):
    """The images in a MOST answer. It also holds an ephemeris, whose rows have no image."""
    if 'value="ERROR"' in votable:
        raise RuntimeError("MOST reported an error")
    votable = votable[:votable.find("</TABLE>")] if "</TABLE>" in votable else votable
    fields = re.findall(r'<FIELD[^>]*name="([^"]+)"', votable)
    return [dict(zip(fields, re.findall(r"<TD>(.*?)</TD>", tr))) for tr in re.findall(r"<TR>(.*?)</TR>", votable, re.S)]


def parse(votable, detector):
    """Rows of a MOST answer for one detector: time, position, brightness."""
    rows = []
    for r in table(votable):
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
                        hours=round((g[-1]["mjd"] - g[0]["mjd"]) * 24, 1), mag=round(g[0]["mag"], 1), slow=False))
    return sorted(out, key=lambda v: -v["images"])


def slow_visits(rows):
    """Runs of images up to 8 days long in which a planet moves at least 5 pixels."""
    groups = []
    for r in rows:
        if groups and r["mjd"] - groups[-1][-1]["mjd"] < 3 and r["mjd"] - groups[-1][0]["mjd"] < SLOW_DAYS and _apart(groups[-1][0], r) < SLOW_SIZE * 0.7:
            groups[-1].append(r)
        else:
            groups.append([r])
    out = []
    for g in groups:
        if len(g) >= SLOW_MIN_IMAGES and _apart(g[0], g[-1]) >= SLOW_MIN_MOVE:
            middle = dict(ra=g[0]["ra"] + ((g[-1]["ra"] - g[0]["ra"] + 180) % 360 - 180) / 2, dec=(g[0]["dec"] + g[-1]["dec"]) / 2)
            out.append(dict(ra=round(middle["ra"] % 360, 2), dec=round(middle["dec"], 2), at=round((g[0]["mjd"] + g[-1]["mjd"]) / 2, 4),
                            date=g[0]["date"], images=len(g), hours=round((g[-1]["mjd"] - g[0]["mjd"]) * 24, 1), mag=None, slow=True))
    return sorted(out, key=lambda v: -v["images"])


def _apart(a, b):
    """Degrees between two nearby places, also across RA 0/360."""
    return np.hypot(((a["ra"] - b["ra"] + 180) % 360 - 180) * np.cos(np.radians(a["dec"])), a["dec"] - b["dec"])


def ask(spkid, begin="2025 05 01", end="2026 12 31"):
    """MOST's raw answer."""
    for attempt in range(3):  # MOST sometimes fails to reach Horizons; asking again helps
        try:
            r = requests.get(MOST, timeout=60, params={
                "catalog": "spherex", "input_type": "naifid_input", "obj_naifid": spkid,
                "obs_begin": begin, "obs_end": end, "output_mode": "VOTable"})
        except (requests.ConnectionError, requests.exceptions.ChunkedEncodingError):
            if attempt == 2:
                raise
            continue
        r.raise_for_status()
        if 'value="ERROR"' not in r.text:
            break
        time.sleep(1 + attempt)
    return r.text


def find(name, detector):
    body = identify(name)
    return dict(name=body["name"], visits=(slow_visits if name.lower() in PLANETS else visits)(parse(ask(body["spkid"]), detector)))

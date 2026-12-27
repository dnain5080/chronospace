"""Turn a name or a position into something that can be followed from image to image.

NASA's lookup at MAST gives star positions for the year 2000. Nearby stars have moved
since, some right out of a small picture, so their measured motion comes from Gaia DR3
or, for things too cool for Gaia, from the CatWISE2020 infrared catalogue.
"""
import csv
import io
import json
import re

import numpy as np
import requests

from pipeline import most
from pipeline.detect import offsets

NOW = 61041.0           # 2026-01-01, the middle of SPHEREx's images so far
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
CATWISE_EPOCH = 57170.0  # date of the ra_pm, dec_pm positions, from the CatWISE2020 column guide
MATCH = 3.0             # arcsec
# MAST takes "Epsilon Indi B" for the planet of the bright star, 7 arcmin away from the brown dwarf pair.
KNOWN = {"epsilon indi b": (331.0961, -56.8011), "eps indi b": (331.0961, -56.8011), "wise 0855": (133.75955, -7.24219)}


def tap(query):
    r = requests.get(TAP, params=dict(FORMAT="CSV", QUERY=query), timeout=60)
    r.raise_for_status()
    if "<VOTABLE" in r.text[:300].upper():
        raise RuntimeError("IRSA refused a catalogue question: " + " ".join(re.sub("<[^>]+>", " ", r.text).split())[:300])
    return list(csv.DictReader(io.StringIO(r.text)))


def gaia_circle(ra, dec, degrees, faintest):
    """Gaia stars in a circle: [source_id, ra, dec, pmra, pmdec]. IRSA's older search service
    (irsa.ipac.caltech.edu/applications/Gator/GatorAid/irsa/catsearch.html) answers this faster than TAP."""
    r = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query", timeout=90, params=dict(
        catalog="gaia_dr3_source", spatial="cone", objstr=f"{ra:.6f} {dec:+.6f}", radius=degrees * 3600, radunits="arcsec", outfmt=1,
        selcols="source_id,ra,dec,pmra,pmdec", constraints=f"phot_rp_mean_mag<{faintest}"))
    r.raise_for_status()
    lines = [line for line in r.text.splitlines() if line.startswith("|")]
    if not lines or "source_id" not in lines[0]:
        raise RuntimeError("IRSA's star catalogue did not return a table")
    names_, ends = [c.strip() for c in lines[0].strip("|").split("|")], [i for i, c in enumerate(lines[0]) if c == "|"]
    out = []
    for line in r.text.splitlines():
        if line and line[0] not in "\\|":
            v = {n: line[a:b + 1].strip() for n, a, b in zip(names_, ends, ends[1:])}
            out.append([v["source_id"]] + [float(v[k]) if v[k] not in ("", "null") else 0.0 for k in ("ra", "dec", "pmra", "pmdec")])
    return out


def cone(ra, dec, degrees):
    return f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{degrees}))=1"


def close(ra, dec, degrees, r="ra", d="dec"):
    """A small box. IRSA accepts only one CONTAINS in a question."""
    w = degrees / max(0.01, np.cos(np.radians(dec)))
    return f"({r} BETWEEN {ra - w:.6f} AND {ra + w:.6f} AND {d} BETWEEN {dec - degrees:.6f} AND {dec + degrees:.6f})"


def moved(star, mjd):
    """(ra, dec) of a catalogued star on a date. Motion is in mas/yr."""
    years = (mjd - star["epoch"]) / 365.25
    dec = star["dec"] + star["pmdec"] * years / 3.6e6
    return (star["ra"] + star["pmra"] * years / 3.6e6 / np.cos(np.radians(dec))) % 360, dec


def apart(a, b):
    """Arcseconds between two nearby (ra, dec)."""
    e, n = offsets(np.array([a[0]]), np.array([a[1]]), *b)
    return float(np.hypot(e[0], n[0]))


def gaia_near(ra, dec, box=0.003):
    """Gaia stars at this place, plus every fast one within 0.1 degree that may have been here once."""
    rows = tap("SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,phot_rp_mean_mag FROM gaia_dr3_source WHERE "
               f"{cone(ra, dec, 0.1)} AND (pmra*pmra+pmdec*pmdec>10000 OR {close(ra, dec, box)})")
    return [dict(source=f"Gaia DR3 {r['source_id']}", ra=float(r["ra"]), dec=float(r["dec"]), pmra=_number(r["pmra"]), pmdec=_number(r["pmdec"]),
                 epoch=51544.5 + (float(r["ref_epoch"]) - 2000) * 365.25, mag=_number(r["phot_rp_mean_mag"]) or 99) for r in rows]


def catwise_near(ra, dec, box=0.003):
    """The same from CatWISE2020, which sees things too cool for Gaia."""
    rows = tap("SELECT source_name,ra_pm,dec_pm,pmra,pmdec,sigpmra,sigpmdec,w2mpro_pm FROM catwise_2020 WHERE "
               f"{cone(ra, dec, 0.05)} AND (pmra*pmra+pmdec*pmdec>0.25 OR {close(ra, dec, box)})")
    out = []
    for r in rows:
        pm, err = (_number(r["pmra"]), _number(r["pmdec"])), np.hypot(_number(r["sigpmra"]), _number(r["sigpmdec"]))
        real = err > 0 and np.hypot(*pm) > 5 * err  # faint WISE sources have large but meaningless motions
        out.append(dict(source=f"CatWISE2020 {r['source_name']}", ra=float(r["ra_pm"]), dec=float(r["dec_pm"]), epoch=CATWISE_EPOCH,
                        pmra=pm[0] * 1000 if real else 0.0, pmdec=pm[1] * 1000 if real else 0.0, mag=_number(r["w2mpro_pm"]) or 99))
    return out


def _number(v):
    return float(v) if v not in ("", None) else 0.0


def off_by(star, ra, dec, mjd):
    """Arcseconds between a place and where a catalogued star was on that date, beyond the catalogue's own error."""
    drift = 0.3 * abs(mjd - star["epoch"]) / 365.25 if star["pmra"] and star["source"].startswith("CatWISE") else 0
    return max(0.0, apart(moved(star, mjd), (ra, dec)) - drift)


def star_at(ra, dec, mjd):
    """The catalogued star that was at this place on this date, with its motion, or None."""
    for near in (gaia_near, catwise_near):
        found = [s for s in near(ra, dec) if off_by(s, ra, dec, mjd) < MATCH]
        if found:
            return min(found, key=lambda s: s["mag"])
    return None


def lookup(name):
    """What MAST knows by this name: position in 2000, its usual name and type. Or None."""
    r = requests.get("https://mast.stsci.edu/api/v0/invoke", timeout=40, params={
        "request": json.dumps(dict(service="Mast.Name.Lookup", params=dict(input=name, format="json")))})
    r.raise_for_status()
    found = r.json().get("resolvedCoordinate") or []
    if not found:
        return None
    f = found[0]
    return dict(ra=float(f["ra"]), dec=float(f["decl"]), called=" ".join(str(f.get("canonicalName") or name).replace("NAME ", "").split()),
                type=f.get("objectType"))


def place(name):
    """A fixed target: dict(name, ra, dec, called, type, star) with ra, dec for NOW.
    A Solar System object: dict(name, moving=True)."""
    if name.lower() in (*most.PLANETS, *most.OTHER_PLANETS):
        return dict(name=most.identify(name)["name"], moving=True)
    if name.lower() in KNOWN:
        ra, dec = KNOWN[name.lower()]
        return dict(name=name, ra=ra, dec=dec, called=name, type=None, star=star_at(ra, dec, NOW))
    at = lookup(name)
    if at is None:
        try:
            return dict(name=most.identify(name)["name"], moving=True)
        except most.NotFound as e:
            if "Several" in str(e) or "comet" in str(e):
                raise
            raise most.NotFound(f"Nothing called “{name}” was found. Check the spelling, or type a position instead.")
    star = star_at(at["ra"], at["dec"], 51544.5)
    ra, dec = moved(star, NOW) if star else (at["ra"], at["dec"])
    return dict(name=name, ra=round(float(ra), 5), dec=round(float(dec), 5), called=at["called"], type=at["type"], star=star)

"""Plain-language facts for every object that has an ID.

Nothing here helps to find an object. It runs after finding and naming, and looks up:
  things that move   JPL's Small-Body Database, JPL Horizons, JPL's planet table
  stars              ESA's Gaia catalogue
  galaxies           NED, the NASA/IPAC Extragalactic Database

A value the catalogues do not have is left out, never estimated here.

Run:  python -m pipeline.facts comet ceres ...     adds facts to saved catalogues
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import requests
from astropy import units as u
from astropy.cosmology import Planck18
from astropy.table import Table

from pipeline.store import RAW
from pipeline import gaia
from pipeline.cutout import PIXEL_ARCSEC
from pipeline.detect import offsets
from pipeline.horizons import ephemeris

NED_CACHE, SBDB_CACHE = RAW / "ned", RAW / "sbdb"
AU_KM, LIGHT_MIN_PER_AU, MOON_KM, SUN_C = 149_597_870.7, 8.3168, 3474.8, 5500
GM_SUN = 1.32712440018e11   # km^3/s^2
MATCH = PIXEL_ARCSEC        # a catalogue entry must be within one pixel
LY_PER_PC = 3.26156

# JPL, ssd.jpl.nasa.gov/planets/phys_par.html: equatorial radius (km), density (g/cm3), day (d), year (y), share of light reflected
PLANETS = {"Uranus": (25559, 1.270, 0.71833, 84.016846, 0.51), "Neptune": (24764, 1.638, 0.67125, 164.79132, 0.41)}
HORIZONS_ID = {"Uranus": "799", "Neptune": "899", "3I/ATLAS": "C/2025 N1"}
KINDS = {"MBA": "Asteroid in the main belt, between Mars and Jupiter", "IMB": "Asteroid in the inner main belt",
         "OMB": "Asteroid in the outer main belt", "MCA": "Asteroid that crosses the orbit of Mars", "TJN": "Asteroid that shares Jupiter’s orbit",
         "HYP": "Comet that will leave the Solar System", "APO": "Asteroid that crosses Earth’s orbit", "ATE": "Asteroid that crosses Earth’s orbit",
         "AMO": "Asteroid that comes near Earth’s orbit", "TNO": "Icy world beyond Neptune", "CEN": "Icy body between Jupiter and Neptune"}
# NED files these two under other names; its name lookup confirms NGC 4889, and M51b is NGC 5195.
NICER = {"NGC 4886:[WLQ2016] X0001": "NGC 4889", "Messier 051b": "NGC 5195"}
PHOTOS = {"Ceres": "PIA21079", "Vesta": "PIA15678", "Uranus": "PIA18182", "Neptune": "PIA01492"}


def short(v, digits=3):
    """Rounded to 3 significant figures, with thousands separators."""
    v = float(v)
    if v == 0:
        return "0"
    r = round(v, digits - 1 - int(np.floor(np.log10(abs(v)))))
    return f"{r:,.0f}" if abs(r) >= 100 or r == int(r) else f"{r:g}"


def far(ly):
    if ly >= 1e9:
        return f"{short(ly / 1e9, 2)} billion light-years"
    if ly >= 1e6:
        return f"{short(ly / 1e6, 2)} million light-years"
    return f"{short(ly, 3 if ly < 1000 else 2)} light-years"


def km(au):
    m = au * AU_KM / 1e6
    return f"{short(m / 1000)} billion km" if m >= 1000 else f"{short(m)} million km"


def light_time(au):
    m = au * LIGHT_MIN_PER_AU
    return f"{m / 60:.1f} hours" if m >= 100 else f"{m:.0f} minutes"


def width(diameter):
    d = diameter / MOON_KM
    return "" if d < 0.02 else f"{short(d, 2)} times as wide as our Moon" if d >= 1 else f"{round(d * 100)}% as wide as our Moon"


def sbdb(name):
    """JPL's record, by number for numbered asteroids."""
    m = re.match(r"(\d+) [A-Z][a-z]", name)
    key = HORIZONS_ID.get(name) or (m[1] if m else name)
    path = SBDB_CACHE / f"{re.sub(r'[^A-Za-z0-9]+', '_', key)}.json"
    if not path.exists():
        r = requests.get("https://ssd-api.jpl.nasa.gov/sbdb.api", params={"sstr": key, "phys-par": 1, "discovery": 1}, timeout=40)
        r.raise_for_status()
        if "object" not in r.json():
            raise LookupError(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(r.text)
    return json.loads(path.read_text())


def moving(name, mjd):
    """The card for something that moves, or None if it has no name."""
    if name is None:
        return dict(title="Unverified candidate", kind="Matches nothing on JPL’s list. Most likely a false match.", groups=[], sources=[])
    title = re.sub(r"^\d+ (?=[A-Z][a-z])", "", name)
    about, orbit, a = [], [], None
    add = lambda rows, label, value: value and rows.append([label, value])
    if name in PLANETS:
        radius, density, day, year, albedo = PLANETS[name]
        kind = "Planet"
        add(about, "Width", f"{2 * radius:,} km, {width(2 * radius)}")
        add(about, "Length of a day", f"{day * 24:.1f} hours")
        add(about, "Density", f"{density:.2f} times that of water")
        add(about, "Sunlight reflected", f"{albedo:.0%}")
        add(orbit, "Length of a year", f"{year:.0f} Earth years")
        sources = [["JPL planet table", "https://ssd.jpl.nasa.gov/planets/phys_par.html"]]
        target = HORIZONS_ID[name]
    else:
        j = sbdb(name)
        o, p = j["object"], {q["name"]: q["value"] for q in j.get("phys_par", [])}
        e = {q["name"]: q["value"] for q in j["orbit"]["elements"]}
        kind = "Dwarf planet, the largest object in the main belt" if name == "1 Ceres" else KINDS.get(o["orbit_class"]["code"], o["orbit_class"]["name"])
        if name == "3I/ATLAS":
            kind = "Comet from another star"
        if "diameter" in p:
            add(about, "Width", ", ".join(filter(None, [f"{float(p['diameter']):,.0f} km", width(float(p["diameter"]))])))
        add(about, "Length of a day", "rot_per" in p and f"{float(p['rot_per']):.1f} hours")
        add(about, "Density", "density" in p and f"{float(p['density']):.1f} times that of water")
        add(about, "Sunlight reflected", "albedo" in p and f"{float(p['albedo']):.0%}")
        found = (j.get("discovery") or {})
        if m := re.match(r"(\d{4})", found.get("date") or ""):
            who = re.sub(r"^(.+?), (.+)$", r"\2 \1", found.get("who") or "")
            add(about, "Discovered", f"{m[1]}, by {who}" if who else m[1])
        a = float(e["a"])
        add(orbit, "Length of a year", e.get("per") and f"{float(e['per']) / 365.25:.1f} Earth years")
        if e.get("ad"):
            add(orbit, "Distance from the Sun", f"{short(float(e['q']) * AU_KM / 1e6)} to {short(float(e['ad']) * AU_KM / 1e6)} million km")
        else:
            add(orbit, "Closest to the Sun", km(float(e["q"])))
            add(orbit, "Path", "Open. It passes once and never returns.")
        sources = [["JPL Small-Body Database", "https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=" + requests.utils.quote(HORIZONS_ID.get(name) or o["des"])]]
        target = HORIZONS_ID.get(name) or f"{o['des']};"
    h = ephemeris(target, [mjd])
    sun, here = float(h["sun_au"][0]), float(h["observer_au"][0])
    then = [["From the telescope", km(here)], ["Its light took", light_time(here) + " to arrive"], ["From the Sun", km(sun)]]
    if a:
        speed = np.sqrt(GM_SUN * (2 / (sun * AU_KM) - 1 / (a * AU_KM)))
        then.append(["Speed around the Sun" if a > 0 else "Speed past the Sun", f"{short(speed * 3600, 2)} km an hour"])
    sources.append(["JPL Horizons", "https://ssd.jpl.nasa.gov/horizons/"])
    card = dict(title=title, kind=kind, sources=sources,
                groups=[dict(title=t, rows=r) for t, r in (("What it is like", about), ("Its orbit", orbit), ("When this was taken", then)) if r])
    if title in PHOTOS:
        card["photo"] = PHOTOS[title]
    return card


def ned(ra, dec, radius):
    """Galaxies and quasars NED lists here: name, ra, dec, type, redshift, redshift flag, number of papers."""
    path = NED_CACHE / f"{ra:.4f}_{dec:+.4f}_{radius:g}.json"
    if not path.exists():
        r = requests.get("https://ned.ipac.caltech.edu/tap/sync", timeout=45, params=dict(request="doQuery", lang="ADQL", format="json", query=(
            "SELECT prefname,ra,dec,prefphytype,z,zflag,n_crosref FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),"
            f"CIRCLE('J2000',{ra},{dec},{radius}))=1 AND (prefphytype='G' OR prefphytype='QSO')")))
        r.raise_for_status()
        rows = r.json()["data"]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(rows))
    return json.loads(path.read_text())


def gaia_details(ra, dec, radius):
    path = gaia.CACHE / f"details_{ra:.4f}_{dec:+.4f}_{radius:g}.ecsv"
    if not path.exists():
        from astropy.coordinates import SkyCoord
        from astroquery.ipac.irsa import Irsa
        t = Irsa.query_region(SkyCoord(ra, dec, unit="deg"), catalog="gaia_dr3_source", radius=radius * u.deg, columns=(
            "ra,dec,ref_epoch,pmra,pmdec,phot_rp_mean_mag,parallax,parallax_over_error,teff_gspphot,distance_gspphot,classprob_dsc_combmod_star"))
        path.parent.mkdir(parents=True, exist_ok=True)
        t.write(path, format="ascii.ecsv")
    return Table.read(path, format="ascii.ecsv")


def lookback(z):
    """Years its light has travelled, for redshifts large enough to trust as distances."""
    return float(Planck18.lookback_time(z).to_value(u.yr))


def galaxy(row, cluster=None):
    """`cluster`: redshift of the galaxy cluster in the picture. Members move around inside
    it, which shifts their light, so they share the cluster's distance."""
    name, _, _, type_, z, flag, papers = row
    distance = f"about {far(lookback(cluster))}, with the rest of the cluster" if cluster and z and abs(z - cluster) < 0.01 else None
    rows = []
    if distance:
        rows.append(["Distance", distance])
    elif z and z > 0.01:
        ly = lookback(z)
        rows += [["Its light travelled for", far(ly).replace("light-years", "years") + ("" if (flag or "S")[0] != "P" else ", roughly")],
                 ["Moving away at", f"{short(z * 299792.458, 2)} km a second"] if z < 0.1 else ["Light stretched by", f"{z:.0%} on its way here"]]
        if (flag or "")[:1] == "P":
            rows.append(["How sure", "Distance estimated from colours only"])
    if papers and papers > 5:
        rows.append(["Studied in", f"{papers:,} scientific papers"])
    return dict(title=NICER.get(name, name), kind=("Quasar: a galaxy lit up by a giant black hole" if type_ == "QSO" else "Galaxy, far outside our own"),
                groups=[dict(title="What we know", rows=rows)] if rows else [],
                sources=[["NED, the NASA/IPAC Extragalactic Database", "https://ned.ipac.caltech.edu/byname?objname=" + requests.utils.quote(name)]])


def star(s):
    get = lambda k: None if np.ma.is_masked(s[k]) or not np.isfinite(float(s[k])) else float(s[k])
    rows, t, sure, model = [], get("teff_gspphot"), get("parallax_over_error"), get("distance_gspphot")
    if sure and sure > 10:
        rows.append(["Distance", far(1000 / get("parallax") * LY_PER_PC)])
    elif model:
        rows.append(["Distance", f"about {far(model * LY_PER_PC)}, estimated from its brightness and colour"])
    if t:
        c = t - 273
        rows.append(["Surface", f"{short(c, 2)} °C, " + ("hotter than the Sun" if c > SUN_C + 200 else "cooler than the Sun" if c < SUN_C - 200 else "about the same as the Sun")])
    if get("pmra") is not None:
        move = np.hypot(get("pmra"), get("pmdec")) / 1000
        rows.append(["Drifts across the sky by", f"{short(move, 2)} arcsec a year"])
    return dict(title="Star", kind="Star in our own galaxy, the Milky Way", groups=[dict(title="What we know", rows=rows)] if rows else [],
                sources=[["Gaia, European Space Agency", "https://www.cosmos.esa.int/gaia"]])


def identify(fixed, ra, dec, size, mjd, host_z=None, cluster=None):
    """Say what each fixed object is, then number galaxies G1, G2 ... and the rest S1, S2 ...

    `host_z`: in a picture of one nearby galaxy, catalogues also list pieces of that
    galaxy. Anything at the same redshift is skipped unless it is well studied."""
    radius = round(size * 0.75, 4)
    t = gaia_details(ra, dec, radius)
    g_ra, g_dec = gaia.at_epoch(t, mjd)
    ge, gn = map(np.asarray, offsets(g_ra, g_dec, ra, dec))
    bright = np.nan_to_num(np.ma.filled(np.ma.array(t["phot_rp_mean_mag"], dtype=float), 99), nan=99)
    rows = ned(ra, dec, radius)
    if host_z is not None:
        rows = [r for r in rows if r[4] and (abs(r[4] - host_z) > 0.003 or (r[6] or 0) > 300)]
    ne, nn = map(np.asarray, offsets([r[1] for r in rows], [r[2] for r in rows], ra, dec)) if rows else (np.array([]), np.array([]))
    used, count = set(), dict(G=0, S=0)
    for f in fixed:
        e, n = offsets(f["ra"], f["dec"], ra, dec)
        near = np.nonzero(np.hypot(ge - e, gn - n) < MATCH)[0]
        s = t[near[bright[near].argmin()]] if len(near) else None
        val = lambda k: float(np.nan_to_num(np.ma.filled(np.ma.array(s[k], dtype=float), 0)))
        # Real stars show a measurable distance or drift; galaxies are too far for either.
        is_star = s is not None and (abs(val("parallax_over_error")) > 5 or np.hypot(val("pmra"), val("pmdec")) > 5)
        close = [i for i in np.nonzero(np.hypot(ne - e, nn - n) < MATCH)[0] if i not in used]
        best = max(close, key=lambda i: (rows[i][4] is not None, rows[i][6] or 0), default=None)
        if best is not None and not is_star and (rows[best][4] or s is None):
            used.add(best)
            letter, card = "G", galaxy(rows[best], cluster)
        elif s is not None and (is_star or val("classprob_dsc_combmod_star") > 0.9):
            letter, card = "S", star(s)
        else:
            letter, card = "S", dict(title="Not identified", kind="A fixed point of light. The Gaia and NED catalogues don’t settle what it is.", groups=[], sources=[])
        count[letter] += 1
        f.update(id=f"{letter}{count[letter]}", type={"G": "galaxy"}.get(letter) or ("star" if card["title"] == "Star" else "unknown"), facts=card)
    return fixed


def annotate(result, strict=False):
    """Add facts to a finished catalogue. A service that is down only costs its own facts."""
    middle = result["images"][len(result["images"]) // 2]["mjd"]
    problems = []
    try:
        identify(result["fixed"], result["ra"], result["dec"], result["size"], middle)
    except Exception as e:
        if strict:
            raise
        problems.append(f"star and galaxy catalogues ({type(e).__name__})")
    for m in result["movers"]:
        try:
            m["facts"] = moving(m["name"], middle)
        except Exception as e:
            if strict:
                raise
            problems.append(f"JPL ({type(e).__name__})")
    result["facts_missing"] = f"Some facts are missing because these did not answer: {', '.join(dict.fromkeys(problems))}." if problems else ""
    return result


if __name__ == "__main__":
    for name in sys.argv[1:]:
        path = Path(f"web/public/data/tracks/{name}/catalog.json")
        c = annotate(json.loads(path.read_text()), strict=True)
        path.write_text(json.dumps(c, separators=(",", ":"), ensure_ascii=False))
        kinds = [f["type"] for f in c["fixed"]]
        print(name, {k: kinds.count(k) for k in set(kinds)}, c["facts_missing"])
        for m in c["movers"]:
            print("  ", m["facts"]["title"], "|", m["facts"]["kind"], "|", *[f"{r[0]}: {r[1]};" for g in m["facts"]["groups"] for r in g["rows"]])
        for f in [f for f in c["fixed"] if f["type"] == "galaxy"][:4] + [f for f in c["fixed"] if f["type"] == "star"][:1]:
            print("  ", f["id"], f["facts"]["title"], *[f"{r[0]}: {r[1]};" for g in f["facts"]["groups"] for r in g["rows"]])

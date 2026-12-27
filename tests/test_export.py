"""Phase 3 check: every exported record is complete, correct in type, and has its images."""
import json
import math
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

from pipeline.fields import FIELDS

DATA = Path("web/public/data")
INDEX = json.loads((DATA / "index.json").read_text())
OBJECTS = {o["id"]: json.loads((DATA / o["file"]).read_text()) for o in INDEX["objects"]}
RECORDS = [(k, i, r) for k, o in OBJECTS.items() for i, r in enumerate(o["observations"])]


def test_index_lists_the_comet_and_three_to_five_asteroids():
    assert INDEX["objects"][0]["name"] == "3I/ATLAS" and 3 <= len(INDEX["objects"]) - 1 <= 5
    for o in INDEX["objects"]:
        obs = OBJECTS[o["id"]]["observations"]
        assert o["observations"] == len(obs) > 0 and o["found"] == sum(r["measured"] is not None for r in obs)


@pytest.mark.parametrize("oid,i,r", RECORDS, ids=[f"{k}-{i}" for k, i, _ in RECORDS])
def test_record(oid, i, r):
    assert r["object"] == OBJECTS[oid]["name"]
    t = datetime.fromisoformat(r["time_utc"])
    assert t.utcoffset().total_seconds() == 0
    assert abs((t.timestamp() / 86400 + 40587) - r["mjd_utc"]) < 2 / 86400
    f = FIELDS[r["field"]]
    assert f["start"] <= r["mjd_utc"] <= f["end"]
    # Pairs must match to well within one detector-5 wavelength channel (about 0.038 micron wide).
    assert 3.79 < r["wavelength_um"] < 4.46 and abs(r["wavelength_um"] - r["reference"]["wavelength_um"]) < 0.025
    assert r["collection"] in ("spherex_dr1", "spherex_qr3")
    for x in (r, r["reference"]):
        assert x["source_url"].startswith("https://irsa.ipac.caltech.edu/") and x["obs_id"] in x["source_url"]
    n = r["patch"]["pixels"]
    for p in (r["predicted"], r["measured"]):
        if p:
            assert 0 <= p["ra"] < 360 and -90 <= p["dec"] <= 90 and 0 <= p["x"] < n and 0 <= p["y"] < n
    if r["measured"]:
        m, p = r["measured"], r["predicted"]
        gap = math.hypot((m["ra"] - p["ra"]) * math.cos(math.radians(p["dec"])), m["dec"] - p["dec"]) * 3600
        assert abs(gap - m["offset_arcsec"]) < 0.02 and gap < 12.3 and r["snr"] >= 5 and r["miss_reason"] is None
    else:
        assert r["snr"] is None and r["miss_reason"]
    assert set(r["images"]) == {"image", "reference", "difference"}
    for path in r["images"].values():
        im = Image.open(DATA / path)
        im.load()
        assert im.size == (n, n) and np.asarray(im)[..., 0].std() > 0


def test_no_leftover_images():
    used = {p for *_, r in RECORDS for p in r["images"].values()}
    assert used == {str(p.relative_to(DATA)) for p in DATA.glob("images/**/*.png")}


def test_object_is_visible_at_its_marked_place():
    """The brightest spot near each strong detection sits at the exported pixel (y counts down)."""
    for oid, i, r in RECORDS:
        if r["measured"] and r["snr"] > 20:
            a = np.asarray(Image.open(DATA / r["images"]["difference"])).astype(float)
            x, y = round(r["measured"]["x"]), round(r["measured"]["y"])
            box = a[y - 8:y + 9, x - 8:x + 9, 0]
            j, k = np.unravel_index(box.argmax(), box.shape)
            assert math.hypot(j - 8, k - 8) <= 3, (oid, i)


def test_every_asteroid_has_one_track_matching_horizons():
    for oid, o in OBJECTS.items():
        t = [t for t in o["tracks"] if t["match"] == o["name"]]
        assert len(t) == 1 and abs(t[0]["speed"] - t[0]["horizons_speed"]) < 3 * t[0]["speed_err"], oid


def test_no_two_bodies_share_an_orbit():
    """Horizons calls Mars "4" and Vesta "4;". Mixing them up once drew Vesta on Mars's orbit."""
    bodies = json.loads((DATA / "planets.json").read_text()) | {o["name"]: o["motion"] for o in OBJECTS.values()}
    first = {n: tuple(b["samples"][0]) for n, b in bodies.items()}
    assert len(set(first.values())) == len(first)

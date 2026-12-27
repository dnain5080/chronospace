"""Object IDs: the saved catalogues, the naming rule and the asteroid lookup."""
import json

import numpy as np
import pytest

from pipeline import most
from pipeline.catalog import name_movers

SAVED = {"comet": "3I/ATLAS", "ceres": "1 Ceres", "vesta": "4 Vesta", "juno": "3 Juno", "hygiea": "10 Hygiea", "psyche": "16 Psyche", "uranus": "Uranus", "neptune": "Neptune"}
load = lambda n: json.load(open(f"web/public/data/tracks/{n}/catalog.json"))


@pytest.mark.parametrize("field,name", SAVED.items())
def test_known_object_is_found_named_and_moves_at_the_right_speed(field, name):
    movers = load(field)["movers"]
    assert [m["name"] for m in movers] == [name]
    assert movers[0]["speed"] == pytest.approx(movers[0]["jpl_speed"], rel=0.03)


def test_empty_patch_has_no_movers():
    c = load("control")
    assert c["movers"] == [] and c["naming"] == "ok" and len(c["images"]) == 12


@pytest.mark.parametrize("field", [*SAVED, "control"])
def test_ids_are_unique_and_mean_the_same_object_in_every_image(field):
    c = load(field)
    things = c["movers"] + c["fixed"]
    assert len({t["id"] for t in things}) == len(things)
    assert all(len(t["track"]) == len(c["images"]) for t in things)
    for s in c["fixed"]:
        p = np.array([[q["x"], q["y"]] for q in s["track"] if q])
        assert len(p) == s["seen"] and np.median(np.hypot(*(p - np.median(p, 0)).T)) < 1  # one 6-arcsec pixel


@pytest.mark.parametrize("field", SAVED)
def test_an_unmeasured_position_is_labelled_and_explained(field):
    for m in load(field)["movers"]:
        assert m["seen"] == sum(p["status"] in ("seen", "faint") for p in m["track"])
        for p in m["track"]:
            assert ("snr" in p) == (p["status"] in ("seen", "faint")) and ("why" in p) != ("snr" in p)


def mover(**more):
    return dict(ra=10.0, dec=0.0, images=[dict(mjd=61000.0)], movers=[dict(east0=0, north0=0, east_rate=30, north_rate=0, speed=30, **more)])


def test_a_name_needs_position_and_motion_to_agree():
    at = lambda east, rate: [dict(name="X", ra=10 + east / 3600, dec=0.0, rate=rate)]
    later = 61000 + 1 / 24  # one hour on, the mover is 30 arcsec east
    assert name_movers(mover(), at(30, (30, 0)), later)["movers"][0]["name"] == "X"
    assert name_movers(mover(), at(30, (-30, 0)), later)["movers"][0]["name"] is None
    assert name_movers(mover(), at(90, (30, 0)), later)["movers"][0]["name"] is None


def test_visits_need_five_images_close_in_time_and_place():
    row = lambda t, ra=20.0: dict(mjd=61000 + t, date="2025-11-21", ra=ra, dec=1.0, mag=11.0)
    assert most.visits([row(i / 24) for i in range(4)]) == []
    v = most.visits([row(i / 24) for i in range(6)] + [row(30 + i / 24) for i in range(5)])
    assert [x["images"] for x in v] == [6, 5]
    assert most.visits([row(i / 24, 20 + i * 0.1) for i in range(6)]) == []
    assert most.visits([row(i / 24, (359.99 + i * 0.005) % 360) for i in range(5)])[0]["ra"] == 0.0


def test_moving_object_table_is_read_by_column_name():
    t = ('<FIELD name="vmag"/><FIELD name="productid"/><FIELD name="ra_obj"/><FIELD name="dec_obj"/><FIELD name="mjd_start"/>'
         '<FIELD name="mjd_end"/><FIELD name="start_date"/><TR><TD>11.0</TD><TD>D5</TD><TD>20</TD><TD>1</TD><TD>61000.0</TD><TD>61000.2</TD>'
         '<TD>2025-11-21 00:00:00</TD></TR><TR><TD>11.0</TD><TD>D4</TD><TD>20</TD><TD>1</TD><TD>61000</TD><TD>61000</TD><TD>2025-11-21</TD></TR>'
         '<TR><TD>2461000.5</TD></TR>')
    assert most.parse(t, 5) == [dict(mjd=61000.1, date="2025-11-21", ra=20.0, dec=1.0, mag=11.0)]
    with pytest.raises(RuntimeError):
        most.parse('<INFO name="QUERY_STATUS" value="ERROR">', 5)


def test_planets_use_several_days_and_other_planets_are_refused_plainly():
    row = lambda t: dict(mjd=61000 + t, date="2026-08-22", ra=60 + t * 0.013, dec=21.0, mag=5.6)
    v = most.slow_visits([row(i / 4) for i in range(25)])
    assert len(v) == 1 and v[0]["slow"] and v[0]["images"] == 25
    assert most.slow_visits([dict(row(i / 4), ra=60.0) for i in range(25)]) == []  # not moving enough to tell
    assert most.identify("neptune")["spkid"] == "899"
    with pytest.raises(most.NotFound):
        most.identify("Jupiter")

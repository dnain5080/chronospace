"""Facts on the cards: wording, and who counts as a galaxy or a star."""
import json

import pytest

from pipeline import facts

FIELDS = ["comet", "ceres", "vesta", "juno", "hygiea", "psyche", "control", "uranus", "neptune"]


def test_numbers_read_naturally():
    assert facts.short(230123, 2) == "230,000" and facts.short(9.07) == "9.07" and facts.short(0) == "0"
    assert facts.far(2.5e6) == "2.5 million light-years" and facts.far(6500) == "6,500 light-years"
    assert facts.km(2.488) == "372 million km" and facts.km(29.9) == "4.47 billion km"
    assert facts.light_time(1) == "8 minutes" and facts.light_time(30) == "4.2 hours"


def test_a_redshift_becomes_a_light_travel_time():
    assert facts.lookback(0.158) == pytest.approx(2.0e9, rel=0.05)  # 3C 273


def test_cluster_members_share_the_cluster_distance():
    rows = lambda z: dict(facts.galaxy(["X", 0, 0, "G", z, "SLS", 9], 0.024)["groups"][0]["rows"])
    assert rows(0.016) == rows(0.030) and "cluster" in rows(0.016)["Distance"]
    assert "Distance" not in rows(0.2)


def test_an_unnamed_mover_is_an_unverified_candidate():
    card = facts.moving(None, 61000)
    assert card["title"] == "Unverified candidate" and card["groups"] == []


@pytest.mark.parametrize("field", FIELDS)
def test_every_object_in_a_saved_patch_has_a_card(field):
    c = json.load(open(f"web/public/data/tracks/{field}/catalog.json"))
    assert c["facts_missing"] == ""
    for f in c["fixed"]:
        assert f["facts"]["title"] and (f["type"] == "galaxy") == f["id"].startswith("G")
    for m in c["movers"]:
        assert m["facts"]["groups"] and m["facts"]["sources"]

"""Tests for YOUR function in pipeline/link.py. All positions are real measurements.

Run:  .venv/bin/python -m pytest tests/test_link.py -q
They fail until you write the function. Work through them from top to bottom.
"""
import json

import numpy as np

from pipeline import link
from pipeline.phase2_tracks import load
from pipeline.track import fit_track


def run(a, keep=None, **settings):
    keep = np.arange(len(a["hours"])) if keep is None else np.asarray(keep, int)
    tracks = link.link_detections(a["hours"][keep], a["east"][keep], a["north"][keep], a["image"][keep], **settings)
    assert isinstance(tracks, list), "return a list of tracks"
    return [[int(keep[i]) for i in t] for t in tracks]


def test_1_empty_input_gives_no_tracks():
    empty = np.array([])
    assert link.link_detections(empty, empty, empty, empty) == []


def test_2_finds_one_long_track_in_the_comet_field():
    _, a = load("comet")
    tracks = run(a)
    assert len(tracks) == 1, "expected exactly one track"
    assert len(tracks[0]) >= 10, "the track should have at least 10 dots"


def test_3_one_dot_per_image_sorted_by_time():
    _, a = load("comet")
    t = run(a)[0]
    assert len(set(a["image"][t])) == len(t), "a track may use each image only once"
    assert list(a["hours"][t]) == sorted(a["hours"][t]), "sort each track by time"


def test_4_dots_lie_close_to_a_straight_line():
    _, a = load("comet")
    t = run(a)[0]
    assert fit_track(a["hours"][t], a["east"][t], a["north"][t])["scatter"] < 6


def test_5_input_order_does_not_matter():
    _, a = load("comet")
    order = np.random.default_rng(0).permutation(len(a["hours"]))
    assert {frozenset(t) for t in run(a, order)} == {frozenset(t) for t in run(a)}


def test_6_too_few_images_gives_no_track():
    _, a = load("comet")
    assert run(a, np.flatnonzero(a["image"] < 4)) == []


def test_7_a_real_star_is_not_a_moving_object():
    points = json.load(open("tests/data/real_star.json"))["points"]
    a = {k: np.array([p[k] for p in points]) for k in ("hours", "east", "north", "image")}
    assert run(a) == [], "a star does not move: check min_speed"


def test_8_speed_limits_are_respected():
    _, a = load("comet")
    assert run(a, max_speed=50.0) == []


def test_9_nothing_in_the_control_field():
    _, a = load("control")
    assert run(a) == []


def test_10_a_dot_is_used_only_once():
    _, a = load("comet")
    used = [i for t in run(a, min_images=2, tolerance=10.0) for i in t]
    assert len(used) == len(set(used))

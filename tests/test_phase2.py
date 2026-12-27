"""Phase 2 checks that do not depend on the linking function."""
import ast
import json
from pathlib import Path

import numpy as np

from pipeline.phase2_check import score
from pipeline.phase2_tracks import load
from pipeline.track import fit_track


def imports_of(path, seen=None):
    """Every pipeline module that a file imports, directly or indirectly."""
    seen = set() if seen is None else seen
    for node in ast.walk(ast.parse(Path(path).read_text())):
        names = []
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith("pipeline"):
            names = [node.module.split(".")[1]] if "." in node.module else [n.name for n in node.names]
        elif isinstance(node, ast.Import):
            names = [n.name.split(".")[1] for n in node.names if n.name.startswith("pipeline.")]
        for n in names:
            if n not in seen:
                seen.add(n)
                imports_of(f"pipeline/{n}.py", seen)
    return seen


def test_detector_cannot_see_predicted_positions():
    used = imports_of("pipeline/detect.py")
    assert "fields" in used and "cutout" in used       # the search itself works
    assert "horizons" not in used and "phase2_check" not in used
    assert "horizons" not in Path("pipeline/detect.py").read_text().lower().replace("import the horizons module", "")


def test_comet_found_in_most_images():
    rows, _ = score("comet")
    assert len(rows) == 12 and sum(r["found"] for r in rows) >= 10


def test_saved_detections_match_a_fresh_run():
    from pipeline.detect import detect
    from pipeline.cutout import Cutout
    from pipeline.fields import paths
    dets, _ = load("comet")
    s, r = paths("comet")[8]
    fresh = [(d["px"], d["py"]) for d in detect(Cutout(s), Cutout(r))]
    assert fresh == [(d["px"], d["py"]) for d in dets if d["image"] == 8]


def test_line_fit_on_a_real_star_gives_no_motion():
    p = json.load(open("tests/data/real_star.json"))["points"]
    f = fit_track(*[np.array([q[k] for q in p]) for k in ("hours", "east", "north")])
    assert f["speed"] < 3 * f["speed_err"] or f["speed"] < 1

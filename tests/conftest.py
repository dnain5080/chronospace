"""Some tests re-measure the original NASA images, which are too big for Git."""
from pathlib import Path

import pytest

NEEDS_IMAGES = {
    "test_mask_would_not_hide_comet": "phase1_candidates.json",
    "test_star_fit_does_not_just_return_its_starting_point": "phase1_candidates.json",
    "test_alignment_keeps_comet_at_its_sky_position": "phase1_candidates.json",
    "test_comet_found_in_most_images": "field_comet.json",
    "test_saved_detections_match_a_fresh_run": "field_comet.json",
}


def pytest_collection_modifyitems(items):
    for item in items:
        needed = NEEDS_IMAGES.get(item.name.split("[")[0])
        if needed and not (Path("data/raw") / needed).exists():
            item.add_marker(pytest.mark.skip(reason="needs the NASA images: see 'Rebuild the results' in README.md"))

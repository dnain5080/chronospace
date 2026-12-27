"""Phase 1 checks on real downloaded data. Run the pipeline first (see README)."""
import json
from pathlib import Path

import numpy as np
import pytest

from pipeline import gaia
from pipeline.cutout import BAD_FLAGS, Cutout, align, flag_bits, north_up
from pipeline.irsa import cutout_path
from pipeline.measure import centroid
from pipeline.phase1_download import load_candidates, size
from pipeline.phase1_report import star_offsets

RESULTS = json.loads(Path("results/phase1_checks.json").read_text())


@pytest.fixture(scope="module")
def august():
    obs = next(o for o in load_candidates() if o["obs_id"] == "2025W33_1B_0599_1")
    return obs, Cutout(cutout_path(obs["url"], obs["ra"], obs["dec"], size(obs)))


@pytest.mark.parametrize("r", RESULTS, ids=lambda r: f"{r['comet_obs']}-vs-{r['comparison_obs']}")
def test_pair(r):
    assert all(r["checks"].values()), r["checks"]
    assert r["finast"] == [0, 0]
    assert abs(r["wavelength_um"][0] - r["wavelength_um"][1]) < 0.02


def test_mask_would_not_hide_comet(august):
    _, cut = august
    assert "OUTLIER" not in BAD_FLAGS and "SOURCE" not in BAD_FLAGS
    r = next(r for r in RESULTS if r["comet_obs"] == "2025W33_1B_0599_1")
    x, y = cut.pixel(*r["measured_radec"])
    j, i = round(x), round(y)
    bit = flag_bits(cut.flag_header)["OUTLIER"]
    assert ((cut.flags[i - 2:i + 3, j - 2:j + 3] >> bit) & 1).sum() > 10  # the trap is real
    assert np.isfinite(cut.image[i - 1:i + 2, j - 1:j + 2]).all()


def test_star_fit_does_not_just_return_its_starting_point(august):
    obs, cut = august
    table = gaia.stars(round(obs["ra"], 4), round(obs["dec"], 4), 0.75 * size(obs))
    ra, dec = gaia.at_epoch(table, cut.mjd_mid)
    stars = list(star_offsets(cut, table, cut.pixel(obs["ra"], obs["dec"])))
    assert len(stars) >= 3
    for k in stars:
        x, y = cut.pixel(ra[k], dec[k])
        fits = [centroid(cut.image, x + dx, y + dy) for dx in (-1, 1) for dy in (-1, 1)]
        assert np.ptp(fits, axis=0).max() < 0.5


def test_alignment_keeps_comet_at_its_sky_position(august):
    """After resampling north-up, the comet must sit where the new grid's WCS says."""
    _, cut = august
    r = next(r for r in RESULTS if r["comet_obs"] == "2025W33_1B_0599_1")
    grid, shape = north_up(*r["predicted_radec"])
    x, y = (float(v) for v in grid.all_world2pix(*r["measured_radec"], 0))
    c = centroid(align(cut, grid, shape), x, y)
    assert np.hypot(c[0] - x, c[1] - y) < 0.5

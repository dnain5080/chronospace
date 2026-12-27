"""Following an object and measuring it. Made-up numbers appear only here, to check the maths."""
import json

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from pipeline import irsa, most, names, spectrum, spot, wise
from pipeline.photometry import WIDTH, WINGS, blur, measure


class Made:
    """A stand-in for Cutout with stars of known brightness."""
    def __init__(self, stars, noise=0.01, size=30):
        self.header = {"PSF_FWHM": 7.5, "OMEGA_MEDIAN": 37.8}
        self.wcs = WCS(naxis=2)
        self.wcs.wcs.ctype, self.wcs.wcs.crval, self.wcs.wcs.crpix = ["RA---TAN", "DEC--TAN"], [100, 20], [15, 15]
        self.wcs.wcs.cdelt = [-6.15 / 3600, 6.15 / 3600]
        sigma, unit = WIDTH * 7.5 / 2.3548 / 37.8 ** 0.5, 37.8 / 206264.806 ** 2 * 1e9 / WINGS
        self.image = np.random.default_rng(1).normal(0, noise, (size, size))
        for ra, dec, mjy in stars:
            self.image += blur(self.image.shape, *self.pixel(ra, dec), sigma) * mjy / unit
        self.variance = np.full((size, size), noise ** 2)

    def pixel(self, ra, dec):
        return tuple(float(v) for v in self.wcs.all_world2pix(ra, dec, 0))


def test_brightness_comes_back_right():
    m = measure(Made([(100.0, 20.0, 5.0)]), 100.0, 20.0)
    assert m["mjy"] == pytest.approx(5.0, rel=0.03) and m["err"] >= 0.06 * m["mjy"] * 0.99 and m["misfit"] < 0.1


def test_a_neighbour_is_not_counted_as_the_target():
    near = (100.0, 20.0 + 11 / 3600)
    cut = Made([(100.0, 20.0, 2.0), (*near, 6.0)])
    known = measure(cut, 100.0, 20.0, [near])["mjy"]
    assert known == pytest.approx(2.0, rel=0.06)
    assert measure(cut, 100.0, 20.0)["mjy"] > 1.1 * known  # what would happen without the catalogue


def test_a_star_right_behind_is_reported():
    assert measure(Made([(100.0, 20.0, 2.0)]), 100.0, 20.0, [(100.0, 20.0 + 2 / 3600)])["blended"]


def test_missing_pixels_and_edges_give_no_number():
    cut = Made([(100.0, 20.0, 5.0)])
    x, y = (round(v) for v in cut.pixel(100.0, 20.0))
    cut.image[y, x] = np.nan
    assert measure(cut, 100.0, 20.0) is None
    assert measure(cut, 100.0, 20.03) is None


def test_a_small_error_in_the_position_is_corrected():
    m = measure(Made([(100.0, 20.0 + 2.5 / 3600, 5.0)]), 100.0, 20.0)
    assert m["shift"] == pytest.approx(2.5, abs=0.2) and m["mjy"] == pytest.approx(5.0, rel=0.03)


def test_barnards_star_is_moved_to_the_right_place():
    star = dict(ra=269.44850252544, dec=4.73942005111, pmra=-801.551, pmdec=10362.394, epoch=57388.5)  # Gaia DR3
    ra, dec = names.moved(star, 51544.5)
    assert names.apart((ra, dec), (269.4520769586187, 4.6933649665767)) < 0.3  # SIMBAD's position for 2000


def test_nearest_background_star_does_not_hide_the_one_that_moved(monkeypatch):
    slow = dict(source="Gaia DR3 1", ra=133.795, dec=-7.245, pmra=0.0, pmdec=0.0, epoch=57388.5, mag=12)
    fast = dict(source="CatWISE2020 J0855", ra=133.7839831, dec=-7.2441961, pmra=-7965.0, pmdec=806.2, epoch=57170.0, mag=13.8)
    monkeypatch.setattr(names, "gaia_near", lambda *a: [slow])
    monkeypatch.setattr(names, "catwise_near", lambda *a: [fast])
    monkeypatch.setattr(spot, "solar_system", lambda p: [])
    a, b = dict(ra=133.795, dec=-7.245, mjd=55320.9), dict(ra=133.75955, dec=-7.24219, mjd=61000.0)
    got = spot.check(a, b)
    assert got["star"]["name"] == "CatWISE2020 J0855" and not got["candidate"] and got["motion"]["toward"] == "west"


def test_a_silent_catalogue_never_makes_a_candidate(monkeypatch):
    def down(*a):
        raise RuntimeError("down")
    monkeypatch.setattr(names, "gaia_near", lambda *a: [])
    monkeypatch.setattr(names, "catwise_near", lambda *a: [])
    monkeypatch.setattr(spot, "solar_system", down)
    a, b = dict(ra=10.0, dec=0.0, mjd=61000.0), dict(ra=10.02, dec=0.0, mjd=61001.0)
    assert spot.check(a, b)["silent"] == ["JPL's list of asteroids"] and not spot.check(a, b)["candidate"]
    monkeypatch.setattr(spot, "solar_system", lambda p: [])
    assert spot.check(a, b)["candidate"]
    assert spot.check(a, dict(a, dec=0.001, mjd=61001.0))["still"]


def test_an_asteroid_must_be_at_both_marks(monkeypatch):
    monkeypatch.setattr(names, "gaia_near", lambda *a: [])
    monkeypatch.setattr(names, "catwise_near", lambda *a: [])
    monkeypatch.setattr(spot, "solar_system", lambda p: [dict(name="Ceres" if p["mjd"] == 61000.0 else "Juno", mag=9, apart=1.0)])
    assert spot.check(dict(ra=10.0, dec=0.0, mjd=61000.0), dict(ra=10.02, dec=0.0, mjd=61001.0))["bodies"] == []


def test_moving_object_images_ignore_the_ephemeris_table(monkeypatch):
    fields = ["ra_obj", "dec_obj", "sun_dist", "geo_dist", "phase", "productid", "mjd_start", "mjd_end"] + [f"{c}{k}" for k in range(1, 5) for c in ("ra", "dec")] + ["uri"]
    values = ["10", "0", "3.3", "2.6", "14", "D5", "61000.0", "61000.1", "8.3", "-1.7", "11.7", "-1.7", "11.7", "1.7", "8.3", "1.7",
              "ibe/data/spherex/dr1/level2/x/level2_2025W27_1A_0516_1D5_spx_l2b-v27-2026-214.fits"]
    head = "".join(f'<FIELD name="{f}"/>' for f in fields)
    text = f"<TABLE>{head}<TR>{''.join(f'<TD>{v}</TD>' for v in values)}</TR></TABLE><TABLE><FIELD name=\"JD\"/><TR><TD>1</TD></TR></TABLE>"
    monkeypatch.setattr(most, "ask", lambda spkid: text)
    monkeypatch.setattr(most, "identify", lambda name: dict(name="3 Juno", spkid="1"))
    name, images = spectrum.moving_images("Juno")
    assert name == "3 Juno" and len(images) == 1
    assert images[0]["id"] == "2025W27_1A_0516_1" and images[0]["release"] == "DR1" and 3.8 < images[0]["um"] < 4.45


def test_visits_are_numbered_by_the_gap_between_them():
    images = [dict(mjd=m) for m in (61010, 61000, 61200, 61201)]
    assert [i["visit"] for i in sorted(spectrum.number_visits(images), key=lambda i: i["mjd"])] == [0, 0, 1, 1]


def test_a_larger_picture_on_disk_is_reused(tmp_path, monkeypatch):
    monkeypatch.setattr(irsa, "CUTOUTS", tmp_path)
    file = tmp_path / "level2_x_100.0000_+20.0000_0.1.fits"
    file.write_bytes(b"")
    url = "https://irsa/level2_x.fits"
    assert irsa.have(url, 100.01, 20.01) == file
    assert irsa.have(url, 100.05, 20.0) is None and irsa.have("https://irsa/level2_y.fits", 100.0, 20.0) is None


def test_downloads_can_be_switched_off(tmp_path, monkeypatch):
    monkeypatch.setattr(irsa, "CUTOUTS", tmp_path)
    monkeypatch.setenv("WANDERER_NO_DOWNLOADS", "1")
    with pytest.raises(RuntimeError, match="switched off"):
        irsa.download("https://irsa/level2_x.fits", 1.0, 2.0, 0.05)


def test_2010_picture_joins_two_tiles(tmp_path, monkeypatch):
    paths = []
    for k, side in enumerate((slice(0, 90), slice(80, 200))):
        w = WCS(naxis=2)
        w.wcs.ctype, w.wcs.crval, w.wcs.crpix, w.wcs.cdelt = ["RA---SIN", "DEC--SIN"], [100, 20], [100.5, 100.5], [-0.000382, 0.000382]
        data = np.full((200, 200), np.nan, "f4")
        data[:, side] = 7
        h = w.to_header()
        h["MIDOBS"] = f"2010-0{k + 4}-01T00:00:00"
        fits.PrimaryHDU(data, h).writeto(tmp_path / f"{k}.fits")
        paths.append(tmp_path / f"{k}.fits")
    monkeypatch.setattr(wise, "tiles", lambda *a: ["0", "1"])
    monkeypatch.setattr(wise, "download", lambda tile, *a: paths[int(tile)])
    image, meta = wise.picture(100.0, 20.0, 0.05, 2)
    assert np.isfinite(image).mean() > 0.98 and meta["time_utc"].startswith("2010-04") and image.shape == (meta["pixels"],) * 2


def test_neighbour_question_works_across_ra_zero(monkeypatch):
    asked = []
    monkeypatch.setattr(names, "gaia_circle", lambda ra, dec, *a: asked.append((ra, dec)) or [["1", 0.001, 0.0, 0.0, 0.0]])
    spectrum._stars.clear()
    assert len(spectrum.neighbours(359.999, 0.0, 61000.0)) == 1
    assert spectrum.neighbours(359.999, 0.0, 61000.0, "Gaia DR3 1") == []
    assert asked == [(0.0, 0.0)]  # asked once, on the right side of the line
    spectrum._stars.clear()


def test_a_dropped_download_is_tried_again(tmp_path, monkeypatch):
    calls = []

    def flaky(*a):
        calls.append(1)
        if len(calls) < 3:
            raise irsa.requests.exceptions.ChunkedEncodingError("dropped")
        return b"SIMPLE"
    monkeypatch.setattr(irsa, "CUTOUTS", tmp_path)
    monkeypatch.setattr(irsa, "fetch", flaky)
    monkeypatch.setattr(irsa.time, "sleep", lambda s: None)
    monkeypatch.delenv("WANDERER_NO_DOWNLOADS", raising=False)
    assert irsa.download("https://irsa/level2_x.fits", 1.0, 2.0, 0.05).read_bytes() == b"SIMPLE"


def test_only_real_spherex_addresses_are_fetched():
    good = "https://irsa.ipac.caltech.edu/ibe/data/spherex/qr3/level2/2026W46_2A/l2b-v27-2026-320/1/level2_2026W46_2A_0313_1D1_spx_l2b-v27-2026-320.fits"
    m = irsa.IMAGE_URL.fullmatch(good)
    assert (m[1], m[2]) == ("2026W46_2A_0313_1", "1")
    for bad in ("http://localhost/x.fits", good.replace("irsa.ipac.caltech.edu", "evil.example"), good.replace("/1/", "/../"), good + "?x=1",
                good.replace("https://", "https://evil@"), good.replace("irsa.", "irsa-"), ""):
        assert not irsa.IMAGE_URL.fullmatch(bad)


def test_tidy_removes_the_oldest_files_only_when_over_the_limit(tmp_path):
    import os
    from pipeline.store import tidy
    for n, age in (("old", 5000), ("mid", 3000), ("new", 10)):
        (tmp_path / n).write_bytes(b"0" * 1_000_000)
        os.utime(tmp_path / n, (os.path.getmtime(tmp_path / n) - age,) * 2)
    tidy(3, tmp_path)
    assert len(list(tmp_path.iterdir())) == 3
    tidy(2, tmp_path)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["mid", "new"]
    tidy(0, tmp_path)
    assert [p.name for p in tmp_path.iterdir()] == ["new"]  # may still be in use


def test_star_table_is_read_by_column_and_gaps_mean_no_motion(monkeypatch):
    text = ("\\fixlen = T\n|  source_id|        ra|       dec|    pmra|   pmdec|\n|       char|    double|    double|  double|  double|\n"
            " 6412620167  331.13993  -56.70494   16.959    8.424 \n 6412620168  331.20000  -56.80000     null     null \n")

    class Reply:
        def __init__(self, text): self.text = text
        def raise_for_status(self): pass
    monkeypatch.setattr(names.requests, "get", lambda *a, **k: Reply(text))
    assert names.gaia_circle(331, -56.7, 0.2, 17) == [["6412620167", 331.13993, -56.70494, 16.959, 8.424], ["6412620168", 331.2, -56.8, 0.0, 0.0]]
    monkeypatch.setattr(names.requests, "get", lambda *a, **k: Reply("ERROR: down"))
    with pytest.raises(RuntimeError):
        names.gaia_circle(331, -56.7, 0.2, 17)

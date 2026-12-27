"""Wavelength seen at a sky position in a SPHEREx image.

Each detector pixel sees its own wavelength. Every SPHEREx file carries a lookup
table (WCS-WAVE) that is the same for all images of a detector, so the six
tables are stored in wavelength_tables.json, copied from real files. Each table
keeps the ID of the calibration it came from; an image made with a different
calibration is refused rather than given a wrong wavelength.

IRSA says these tables suit visualisation. Precise spectroscopy should use the
separate spectral-WCS calibration files.
"""
import json
import re
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

DETECTOR_SIZE = 2040
TABLES = json.loads((Path(__file__).parent / "wavelength_tables.json").read_text())


@lru_cache
def _interpolator(detector, kind):
    t = TABLES[str(detector)]
    return RegularGridInterpolator((np.array(t["y"], float), np.array(t["x"], float)), np.array(t[kind]),
                                   bounds_error=False, fill_value=None)


def at_detector_pixel(detector, x, y, kind="wave"):
    """Micron at 1-based detector pixel. kind is 'wave' (centre) or 'band' (width)."""
    return float(_interpolator(int(detector), kind)((y, x)))


def at_cutout_pixel(header, x, y):
    """(wavelength, bandwidth) in micron at 0-based cutout pixel (x, y)."""
    det = int(header["DETECTOR"])
    used = set(re.findall(r"\[CALIB\] spectral_wcs (\S+)", str(header["HISTORY"])))
    if used != set(TABLES[str(det)]["calibration"]):
        raise ValueError(f"wavelength calibration {used} does not match the stored table for detector {det}")
    dx = x + 1 - header["CRPIX1W"] + header["CRVAL1W"]
    dy = y + 1 - header["CRPIX2W"] + header["CRVAL2W"]
    return at_detector_pixel(det, dx, dy), at_detector_pixel(det, dx, dy, "band")


def detector_xy(region, ra, dec):
    """Approximate detector pixel of a sky position from the image's corner
    polygon (corners run (0,0), (2040,0), (2040,2040), (0,2040)). Ignores
    optical distortion, so it is only for choosing images before download."""
    c = np.array(region).reshape(-1, 2)[:4]
    ra0, dec0 = np.radians([ra, dec])
    a, d = np.radians(c[:, 0]), np.radians(c[:, 1])
    cosc = np.sin(dec0) * np.sin(d) + np.cos(dec0) * np.cos(d) * np.cos(a - ra0)
    xi = np.cos(d) * np.sin(a - ra0) / cosc
    eta = (np.cos(dec0) * np.sin(d) - np.sin(dec0) * np.cos(d) * np.cos(a - ra0)) / cosc
    px = np.array([[0, 0], [1, 0], [1, 1], [0, 1]]) * DETECTOR_SIZE
    fit, *_ = np.linalg.lstsq(np.c_[xi, eta, np.ones(4)], px, rcond=None)
    return fit[2]


def estimate(detector, region, ra, dec):
    """Wavelength at a sky position before downloading, or None if off the image."""
    x, y = detector_xy(region, ra, dec)
    if not (1 <= x <= DETECTOR_SIZE and 1 <= y <= DETECTOR_SIZE):
        return None
    return at_detector_pixel(detector, x, y)

"""Wavelength seen at a sky position in a SPHEREx image.

Each detector pixel sees its own wavelength. The lookup table inside every
file (WCS-WAVE) gives it. IRSA says the table suits visualisation; for precise
spectroscopy the separate spectral-WCS calibration files should be used.
"""
import warnings

import numpy as np
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator

DETECTOR_SIZE = 2040


def from_file(hdul, x, y):
    """(wavelength, bandwidth) in micron at cutout pixel (x, y), 0-based."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = WCS(hdul["IMAGE"].header, fobj=hdul, key="W")
    w.sip = None  # optical distortion does not apply to the wavelength map
    wave, band = w.pixel_to_world(x, y)
    return float(wave.to_value("um")), float(band.to_value("um"))


def lookup(hdul):
    """Interpolator f((y, x)) -> wavelength over the full detector, 1-based pixels."""
    row = hdul["WCS-WAVE"].data[0]
    nx, ny = len(row[0]), len(row[1])
    values = np.array(row[2], float).reshape(ny, nx, 2)[..., 0]
    return RegularGridInterpolator((np.array(row[1], float), np.array(row[0], float)), values)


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


def estimate(table, region, ra, dec):
    x, y = detector_xy(region, ra, dec)
    if not (1 <= x <= DETECTOR_SIZE and 1 <= y <= DETECTOR_SIZE):
        return None
    return float(table((y, x)))

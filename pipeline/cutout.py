"""Load a SPHEREx cutout, remove the background, mask bad pixels, align it."""
import warnings

import numpy as np
from astropy import log
from astropy.io import fits
from astropy.stats import sigma_clip
from astropy.wcs import WCS
from reproject import reproject_interp

from pipeline import wavelength

log.setLevel("WARNING")  # silences astropy's harmless note about the 'W' WCS

PIXEL_ARCSEC = 6.15
# Flags IRSA rejects when it builds its own sky cubes (Explanatory Supplement 2.3).
# SOURCE and OUTLIER are left out on purpose: both cover the comet itself.
BAD_FLAGS = ["TRANSIENT", "SUR_ERROR", "NONFUNC", "DICHROIC", "MISSING_DATA", "HOT", "COLD",
             "PHANMISS", "NONLINEAR", "PERSIST", "CROSSTALK", "STREAK", "BLOOM", "SNOWBALL",
             "HALO", "SATELLITE_HALO"]


def flag_bits(header):
    """{name: bit number}, read from this file's own header."""
    return {header[k]: int(k[4:]) for k in header if k.startswith("MSKN")}


def bad_pixel_mask(flags, header):
    bits = flag_bits(header)
    mask = np.zeros(flags.shape, bool)
    for name in BAD_FLAGS:
        if name in bits:
            mask |= (flags >> bits[name]) & 1 == 1
    return mask


def subtract_plane(image):
    """Remove a tilted-plane background, ignoring stars by sigma clipping."""
    y, x = np.mgrid[:image.shape[0], :image.shape[1]]
    x, y = x / image.shape[1] - 0.5, y / image.shape[0] - 0.5
    keep = np.isfinite(image)
    for _ in range(5):
        A = np.c_[x[keep], y[keep], np.ones(keep.sum())]
        c, *_ = np.linalg.lstsq(A, image[keep], rcond=None)
        resid = image - (c[0] * x + c[1] * y + c[2])
        keep = np.isfinite(image) & ~sigma_clip(np.ma.masked_invalid(resid), sigma=2.5).mask
    return resid


class Cutout:
    def __init__(self, path):
        with fits.open(path) as h:
            header = h["IMAGE"].header
            self.header = header
            if header["TIMESYS"] != "UTC":
                raise ValueError(f"expected UTC times, got {header['TIMESYS']}")
            self.mjd_mid = header["MJD-AVG"]
            self.date = header["DATE-AVG"]
            self.finast = header["FINAST"]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                self.wcs = WCS(header)
            self.flags = h["FLAGS"].data.astype(int)
            self.flag_header = h["FLAGS"].header.copy()
            self.mask = bad_pixel_mask(self.flags, self.flag_header)
            self.variance = h["VARIANCE"].data.astype(float)
            raw = h["IMAGE"].data.astype(float) - h["ZODI"].data
            raw[self.mask] = np.nan
            self.image = subtract_plane(raw)
        self.path = path

    def pixel(self, ra, dec):
        x, y = self.wcs.all_world2pix(ra, dec, 0)
        return float(x), float(y)

    def sky(self, x, y):
        ra, dec = self.wcs.all_pix2world(x, y, 0)
        return float(ra), float(dec)

    def wavelength_at(self, ra, dec):
        with fits.open(self.path) as h:
            return wavelength.from_file(h, *self.pixel(ra, dec))[0]


def north_up(ra, dec, npix=125):
    """A simple grid centred on (ra, dec), north up, east left."""
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = [(npix + 1) / 2] * 2
    w.wcs.cdelt = [-PIXEL_ARCSEC / 3600, PIXEL_ARCSEC / 3600]
    w.wcs.radesys = "ICRS"
    return w, (npix, npix)


def align(cut, grid, shape):
    """Resample onto a common sky grid using the WCS (distortion included)."""
    out, _ = reproject_interp((cut.image, cut.wcs), grid, shape_out=shape, order="bilinear")
    return out

"""Pictures of the same sky from 2010, by NASA's WISE telescope.

WISE mapped the whole sky at wavelengths SPHEREx also covers. Between the two lie
about 16 years, so nearby stars and brown dwarfs have visibly moved.
Docs: irsa.ipac.caltech.edu/ibe/docs/wise/allsky/4band_p3am_cdd/ and /ibe/cutouts.html
"""
import csv
import io
import math
import time

import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from reproject import reproject_interp

from pipeline.cutout import PIXEL_ARCSEC, north_up
from pipeline.irsa import CUTOUTS

ROOT = "https://irsa.ipac.caltech.edu/ibe"
SET = "wise/allsky/4band_p3am_cdd"
MICRON = {1: 3.4, 2: 4.6}
FINER = 3  # WISE is sharper than SPHEREx, so its picture gets 3 times as many pixels


def band_for(detector):
    """W2 for SPHEREx's two longest bands, otherwise W1, the shortest WISE has."""
    return 2 if detector >= 5 else 1


def tiles(ra, dec, size, band):
    """WISE map tiles that touch the patch, best centred first."""
    r = requests.get(f"{ROOT}/search/{SET}", timeout=60, params=dict(
        POS=f"{ra},{dec}", SIZE=size, INTERSECT="OVERLAPS", COLUMNS="coadd_id,band,mid_obs,crval1,crval2", ct="csv"))
    r.raise_for_status()
    rows = [q for q in csv.DictReader(io.StringIO(r.text)) if q["band"] == str(band)]
    if not rows:
        raise LookupError("WISE has no image here")
    gap = lambda q: math.hypot(((float(q["crval1"]) - ra + 180) % 360 - 180) * math.cos(math.radians(dec)), float(q["crval2"]) - dec)
    return [q["coadd_id"] for q in sorted(rows, key=gap)]


def download(tile, ra, dec, size, band):
    path = CUTOUTS.parent / "wise" / f"{tile}_{ra:.5f}_{dec:+.5f}_{size:g}_w{band}.fits"
    if not path.exists():
        url = f"{ROOT}/data/{SET}/{tile[:2]}/{tile[:4]}/{tile}/{tile}-w{band}-int-3.fits"
        for wait in (1, 3, 0):  # this service is sometimes briefly unavailable
            r = requests.get(url, params=dict(center=f"{ra},{dec}", size=f"{size}deg", gzip="false"), timeout=90)
            if r.status_code != 503 or not wait:
                break
            time.sleep(wait)
        r.raise_for_status()
        if not r.content.startswith(b"SIMPLE"):
            raise RuntimeError("IRSA did not return a WISE image")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(r.content)
    return path


def picture(ra, dec, size, band):
    """North-up picture (first row = south, as in FITS) with the background removed, and its details."""
    pixels = int(round(size * 3600 / PIXEL_ARCSEC)) * FINER
    grid, shape = north_up(ra, dec, pixels, PIXEL_ARCSEC / FINER)
    image, when = np.full(shape, np.nan), None
    for tile in tiles(ra, dec, size, band)[:4]:
        with fits.open(download(tile, ra, dec, size, band)) as h:
            head, data = h[0].header, h[0].data.astype(float)
            part = reproject_interp((data, WCS(head)), grid, shape_out=shape, order="bilinear")[0]
        part -= np.nanmedian(part)
        image = np.where(np.isfinite(image), image, part)
        when = when or Time(head["MIDOBS"])
        if np.isfinite(image).mean() > 0.98:  # the patch can straddle two tiles
            break
    return image, dict(pixels=pixels, um=MICRON[band], band=band, time_utc=when.isot[:19] + "Z", mjd=round(float(when.mjd), 4))

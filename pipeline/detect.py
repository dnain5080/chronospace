"""Find sources that are in one image but not in a matched image of the same sky.

This file must never learn where anything is predicted to be: it does not
import the Horizons module (a test enforces that).

Steps for each pair:
  1. Resample the reference onto the science image's pixels and subtract.
  2. Remove the smooth background left over.
  3. Estimate the noise of every pixel. Stars never cancel perfectly, so noise
     is raised where the reference has a star, by STAR_ERROR x its brightness.
  4. Slide a star-shaped template over the difference to get signal-to-noise.
  5. Keep peaks above THRESHOLD, drop single-pixel spikes (cosmic rays), and
     measure positions.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from astropy.stats import mad_std
from reproject import reproject_interp
from scipy.ndimage import maximum_filter, median_filter
from scipy.signal import fftconvolve

from pipeline.cutout import PIXEL_ARCSEC, Cutout
from pipeline.fields import FIELDS, choose, paths
from pipeline.measure import centroid

THRESHOLD = 5.0
STAR_ERROR = 0.25        # leftover fraction allowed for an imperfectly cancelled star
PSF_SIGMA = 0.65         # pixels: about 9 arcsec FWHM / 6.15 arcsec pixels / 2.355
BACKGROUND_BOX = 15      # pixels
MIN_SPREAD = 0.5         # light in the 8 neighbours / light in the peak pixel. Cosmic-ray hits
                         # are near 0. Measured on 3087 Gaia star images in these two fields:
                         # this cut loses 4% of stars at SNR 5-7 and under 2% above that.
EDGE = 5                 # ignore this many pixels at the border
GLARE_RADIUS = 20        # pixels: ignore faint peaks this close to a source 10x stronger


def template():
    y, x = np.mgrid[-2:3, -2:3]
    g = np.exp(-(x**2 + y**2) / (2 * PSF_SIGMA**2))
    return g / g.sum()


def smooth_background(image):
    filled = np.where(np.isfinite(image), image, np.nanmedian(image))
    return median_filter(filled, BACKGROUND_BOX)


def matched_snr(diff, sigma):
    """Best-fit brightness of a point source at each pixel, divided by its error."""
    weight = np.where(np.isfinite(diff) & np.isfinite(sigma), 1 / sigma**2, 0)
    t = template()
    top = fftconvolve(np.nan_to_num(diff) * weight, t, mode="same")
    bottom = fftconvolve(weight, t**2, mode="same")
    return np.where(bottom > 0, top / np.sqrt(np.maximum(bottom, 1e-12)), 0)


def subtract(sci, ref):
    """Difference image and its per-pixel noise, on the science image's pixels."""
    on_sci, _ = reproject_interp((ref.image, ref.wcs), sci.wcs, shape_out=sci.image.shape, order="bilinear")
    diff = sci.image - on_sci
    diff = diff - smooth_background(diff)
    stars = maximum_filter(np.nan_to_num(on_sci - smooth_background(on_sci)), 3).clip(0)
    sigma = np.sqrt(sci.variance + np.nanmedian(ref.variance) + (STAR_ERROR * stars) ** 2)
    sigma[sci.mask] = np.nan
    return diff, sigma


def detect(sci, ref):
    diff, sigma = subtract(sci, ref)
    snr = matched_snr(diff, sigma)
    good = np.isfinite(diff)
    snr /= mad_std(snr[good])                 # blank sky must have scatter 1
    enough = fftconvolve(good.astype(float), np.ones((3, 3)), mode="same") > 6.5
    sci_snr = matched_snr(sci.image - smooth_background(sci.image), np.sqrt(sci.variance))
    peak = (snr == maximum_filter(snr, 5)) & (snr > THRESHOLD) & good & enough
    peak &= sci_snr > 3                       # must be real light, not a hole in the reference
    peak[:EDGE] = peak[-EDGE:] = False
    peak[:, :EDGE] = peak[:, -EDGE:] = False
    found = sorted(((snr[i, j], j, i) for i, j in zip(*np.nonzero(peak))), reverse=True)
    out = []
    for s, x, y in found:
        if any(np.hypot(x - o["px"], y - o["py"]) < GLARE_RADIUS and o["snr"] > 10 * s for o in out):
            continue
        box = diff[y - 1:y + 2, x - 1:x + 2]
        if (np.nansum(box) - box[1, 1]) / box[1, 1] < MIN_SPREAD:
            continue
        c = centroid(diff, x, y, half=2)
        if c is None or np.hypot(c[0] - x, c[1] - y) > 1.5:
            c = (float(x), float(y))
        ra, dec = sci.sky(*c)
        out.append(dict(px=int(x), py=int(y), x_px=c[0], y_px=c[1], ra=ra, dec=dec, snr=float(s)))
    return out


def _job(args):
    k, s, r = args
    sci = Cutout(s)
    return [dict(d, image=k, mjd=sci.mjd_mid) for d in detect(sci, Cutout(r))]


def run(name):
    """Detections in every image of a field, with flat-sky offsets in arcsec
    (east, north) from the patch centre and time in hours from the first image."""
    f = FIELDS[name]
    with ProcessPoolExecutor(4) as pool:
        dets = [d for ds in pool.map(_job, [(k, *p) for k, p in enumerate(paths(name))]) for d in ds]
    t0 = choose(name)[0]["science"]["mjd_mid"]
    for d in dets:
        d["hours"] = (d["mjd"] - t0) * 24
        d["east"], d["north"] = offsets(d["ra"], d["dec"], f["ra"], f["dec"])
    return dets


def offsets(ra, dec, ra0, dec0):
    """Tangent-plane offsets in arcsec (east, north) from (ra0, dec0)."""
    a, d, d0 = np.radians(np.asarray(ra) - ra0), np.radians(dec), np.radians(dec0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a)
    east = np.cos(d) * np.sin(a) / c
    north = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a)) / c
    k = 180 / np.pi * 3600
    return (east * k).tolist(), (north * k).tolist()


if __name__ == "__main__":
    for name in sys.argv[1:] or FIELDS:
        dets = run(name)
        json.dump(dets, open(f"results/detections_{name}.json", "w"), indent=1)
        n = [sum(d["image"] == k for d in dets) for k in range(12)]
        print(name, len(dets), "detections; per image", n)
        for k in range(12):
            top = sorted((d for d in dets if d["image"] == k), key=lambda d: -d["snr"])[:4]
            print("  ", k, [(round(d["snr"], 1), round(d["east"]), round(d["north"])) for d in top])

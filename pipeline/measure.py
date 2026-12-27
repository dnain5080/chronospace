"""Measure positions and brightness of sources."""
import numpy as np
from astropy.stats import mad_std
from scipy.optimize import least_squares
from scipy.signal import fftconvolve


def centroid(image, x0, y0, half=3):
    """Fit a round 2D Gaussian + constant near (x0, y0). Returns (x, y) or None."""
    i, j = int(round(y0)), int(round(x0))
    if i < half or j < half or i + half >= image.shape[0] or j + half >= image.shape[1]:
        return None
    y, x = np.mgrid[i - half:i + half + 1, j - half:j + half + 1]
    v = image[i - half:i + half + 1, j - half:j + half + 1]
    ok = np.isfinite(v)
    if ok.sum() < 0.8 * v.size:
        return None
    amp = np.nanmax(v)

    def f(p):
        g = p[0] * np.exp(-((x - p[1]) ** 2 + (y - p[2]) ** 2) / (2 * p[3] ** 2)) + p[4]
        return (g - v)[ok] / amp

    r = least_squares(f, [amp, x0, y0, 0.8, 0], bounds=(
        [0, j - half, i - half, 0.3, -np.inf], [np.inf, j + half, i + half, 4, np.inf]))
    return float(r.x[1]), float(r.x[2])


def brightest(image, x0, y0, radius):
    """Pixel of the brightest value within radius of (x0, y0)."""
    y, x = np.mgrid[:image.shape[0], :image.shape[1]]
    v = np.where(np.hypot(x - x0, y - y0) <= radius, image, np.nan)
    i, j = np.unravel_index(np.nanargmax(v), v.shape)
    return float(j), float(i)


def aperture_sum(image, x0, y0, r=2.0):
    y, x = np.mgrid[:image.shape[0], :image.shape[1]]
    v = image[np.hypot(x - x0, y - y0) <= r]
    return float(np.nanmean(v) * v.size) if np.isfinite(v).mean() > 0.8 else np.nan


def aperture_snr(image, x0, y0, r=2.0):
    """Aperture sum divided by the scatter of the same aperture on blank sky.

    Uses every possible aperture in the image more than 15 px from the source;
    the median/MAD ignore the few that land on stars."""
    k = int(np.ceil(r))
    yy, xx = np.mgrid[-k:k + 1, -k:k + 1]
    disk = (np.hypot(xx, yy) <= r).astype(float)
    good = np.isfinite(image).astype(float)
    total = fftconvolve(np.nan_to_num(image), disk, mode="same")
    cover = fftconvolve(good, disk, mode="same") / disk.sum()
    y, x = np.mgrid[:image.shape[0], :image.shape[1]]
    edge = (x < k) | (y < k) | (x >= image.shape[1] - k) | (y >= image.shape[0] - k)
    use = (cover > 0.99) & ~edge & (np.hypot(x - x0, y - y0) > 15)
    return (aperture_sum(image, x0, y0, r) - np.median(total[use])) / mad_std(total[use])

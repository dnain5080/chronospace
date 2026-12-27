"""How bright is one point of light in one SPHEREx image?

Each star is modelled as a small round blur whose width NASA measured for that very
image (PSF_FWHM in the header). The target, its catalogued neighbours and a flat
background are fitted together, so light from a close neighbour is not counted twice.
"""
import numpy as np
from scipy.special import erf

BOX = 5        # pixels each way around the target
WIDTH = 0.8    # of PSF_FWHM. Fits best in all six bands; brightness tested by check_brightness.py
WINGS = 0.96   # share of a star's light inside that blur; the rest lies in faint outer wings
REPEAT = 0.06  # repeated looks at bright stars in those fields agree to about 6%
SPLIT = 0.75   # pixels; stars closer than this cannot be told apart from the target
BRIGHT = 15    # signal to noise from which the target's place is fine-tuned
NUDGE = 0.6    # pixels, the most it may be moved


def blur(shape, x, y, sigma):
    """Share of a star's light that lands in each pixel."""
    e = lambda n, c: 0.5 * (erf((np.arange(n) + 0.5 - c) / (sigma * 2 ** 0.5)) - erf((np.arange(n) - 0.5 - c) / (sigma * 2 ** 0.5)))
    return np.outer(e(shape[0], y), e(shape[1], x))


def solve(columns, image, var, good):
    """Weighted least squares: (amounts, their covariance, leftovers in units of the noise)."""
    weight = 1 / np.sqrt(var[good])
    A = np.stack(columns, -1)[good] * weight[:, None]
    cov = np.linalg.pinv(A.T @ A)
    fit = cov @ A.T @ (image[good] * weight)
    return fit, cov, image[good] * weight - A @ fit


def measure(cut, ra, dec, neighbours=(), widen=WIDTH, nudge=NUDGE):
    """dict(mjy, err, err_random, misfit, near, blended, shift) or None if the target's own pixels are missing.

    neighbours: [(ra, dec), ...] of other known stars. near is the share of the light in
    the target's central pixels that comes from them; misfit is the share of the target's
    light that the round-blur model gets wrong; shift is how far (arcsec) a bright target
    was from its predicted place."""
    x, y = cut.pixel(ra, dec)
    h, w = cut.image.shape
    if not (2 <= x <= w - 3 and 2 <= y <= h - 3):
        return None
    x0, y0 = max(0, round(x) - BOX), max(0, round(y) - BOX)
    part = (slice(y0, min(h, round(y) + BOX + 1)), slice(x0, min(w, round(x) + BOX + 1)))
    image, var = cut.image[part], cut.variance[part]
    good = np.isfinite(image) & np.isfinite(var) & (var > 0)
    scale = abs(cut.header["OMEGA_MEDIAN"]) ** 0.5  # arcsec per pixel
    sigma = widen * cut.header["PSF_FWHM"] / 2.3548 / scale
    a, b = x - x0, y - y0
    mine = blur(image.shape, a, b, sigma)
    if mine[good].sum() < 0.8 * mine.sum() or good.sum() < 30:
        return None
    others, blended = [], False
    for r, d in neighbours:
        p, q = cut.pixel(r, d)
        if not (np.isfinite(p + q) and abs(p - x) < BOX + 2 and abs(q - y) < BOX + 2):
            continue
        if np.hypot(p - x, q - y) < SPLIT:
            blended = True
        else:
            others.append(blur(image.shape, p - x0, q - y0, sigma))
    rest = [np.ones(image.shape)] + others
    fit, cov, left = solve([mine] + rest, image, var, good)
    shift = None
    if nudge and not blended and fit[0] > BRIGHT * np.sqrt(cov[0, 0]):
        u = v = 0.0
        for _ in range(4):
            here, step = blur(image.shape, a + u, b + v, sigma), 0.05
            across = (blur(image.shape, a + u + step, b + v, sigma) - blur(image.shape, a + u - step, b + v, sigma)) / (2 * step)
            up = (blur(image.shape, a + u, b + v + step, sigma) - blur(image.shape, a + u, b + v - step, sigma)) / (2 * step)
            f, *_ = solve([here, across, up] + rest, image, var, good)
            if f[0] <= 0:
                break
            u, v = u + np.clip(f[1] / f[0], -0.3, 0.3), v + np.clip(f[2] / f[0], -0.3, 0.3)
        if np.hypot(u, v) <= nudge:  # further away it is probably something else
            shift = float(np.hypot(u, v) * scale)
            mine = blur(image.shape, a + u, b + v, sigma)
            fit, cov, left = solve([mine] + rest, image, var, good)
    core = (mine > 0.02)[good]
    # Outside the target: does the sky scatter more than NASA's noise estimate? If so, trust the scatter.
    rough = max(1.0, float(np.sqrt(np.mean(left[~core] ** 2))))
    model = fit[0] * mine[good][core] / np.sqrt(var[good][core])
    misfit = float(np.sqrt(np.sum(left[core] ** 2) / max(np.sum(model ** 2), 1e-12)))
    to_mjy = scale ** 2 / 206264.806 ** 2 * 1e9 / WINGS  # MJy/sr summed over pixels to mJy
    light = [abs(f) * float((c * mine).sum()) for f, c in zip(fit[2:], others)]
    own = abs(fit[0]) * float((mine * mine).sum())
    random = float(np.sqrt(cov[0, 0]) * rough * to_mjy)
    return dict(mjy=float(fit[0] * to_mjy), err=float(np.hypot(random, REPEAT * fit[0] * to_mjy)), err_random=random, misfit=misfit,
                near=sum(light) / (sum(light) + own) if own else 1.0, blended=blended, shift=shift)

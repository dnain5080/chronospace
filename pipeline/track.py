"""Speed and direction of a track, from a straight-line fit."""
import numpy as np


def fit_track(hours, east, north):
    """Fit east(t) and north(t) with straight lines.

    The position error is taken from the scatter around the lines. Returns
    speed (arcsec/hour), direction (degrees from north towards east), their
    1-sigma errors, and the scatter (arcsec)."""
    t, e, n = (np.asarray(v, float) for v in (hours, east, north))
    if len(t) < 3:
        raise ValueError("need at least 3 detections")
    tc = t - t.mean()
    ve, vn = (tc @ e) / (tc @ tc), (tc @ n) / (tc @ tc)
    resid = np.r_[e - e.mean() - ve * tc, n - n.mean() - vn * tc]
    scatter = np.sqrt((resid**2).sum() / (2 * len(t) - 4))
    speed = np.hypot(ve, vn)
    err = scatter / np.sqrt(tc @ tc)
    return dict(speed=float(speed), speed_err=float(err),
                direction=float(np.degrees(np.arctan2(ve, vn)) % 360),
                direction_err=float(np.degrees(err / speed)), scatter=float(scatter), n=len(t))

"""Test our brightness measurements on ordinary stars against 2MASS and WISE.

Run:  .venv/bin/python -m pipeline.check_brightness

Uses pictures already on disk: five patches, three in band 2 and two in band 5.
A star counts if no other star within 9 arcsec is less than 2 magnitudes fainter and
it is 10 times brighter than its error. The published value at our wavelength is read off
a straight line (in logarithms) between 2MASS J, H, K and CatWISE W1, W2.
These are the patches on which photometry.WIDTH and WINGS were chosen.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from pipeline import gaia, irsa, names
from pipeline.cutout import Cutout
from pipeline.photometry import measure
from pipeline.spectrum import ZERO

PATCHES = [(76.9566, 30.4013, 0.1, 2, 0.06), (331.0961, -56.8011, 0.1, 2, 0.06), (269.4463, 4.7682, 0.1, 2, 0.06),
           (109.9, 23.4, 0.25, 5, 0.12), (95.6, 25.05, 0.25, 5, 0.12)]


def patch(p):
    """Our brightness divided by the published one, for every star and image in a patch."""
    ra, dec, size, band, radius = p
    files = sorted(irsa.CUTOUTS.glob(f"*D{band}_*_{ra:.4f}_{dec:+.4f}_{size:g}.fits"))[::4][:16]
    if not files:
        return []
    cuts = [Cutout(f) for f in files]
    where = names.cone(ra, dec, radius)
    two = [r for r in names.tap(f"SELECT ra,dec,j_m,h_m,k_m,ph_qual FROM fp_psc WHERE {where}") if r["ph_qual"] == "AAA"]
    one = names.tap(f"SELECT ra_pm,dec_pm,w1mpro_pm,w2mpro_pm FROM catwise_2020 WHERE {where}")
    table = gaia.stars(ra, dec, radius)
    r, d = gaia.at_epoch(table, cuts[0].mjd_mid)
    red = np.nan_to_num(np.ma.filled(np.ma.array(table["phot_rp_mean_mag"], dtype=float), 99), nan=99)
    gap = lambda a, b, i: np.hypot((a - r[i]) * np.cos(np.radians(dec)), b - d[i]) * 3600
    out = []
    for i in np.argsort(red)[:60]:
        far = gap(r, d, i)
        far[i] = 99
        if (red[far < 9] < red[i] + 2).any():
            continue
        m = [t for t in two if gap(float(t["ra"]), float(t["dec"]), i) < 1.5]
        w = [t for t in one if gap(float(t["ra_pm"]), float(t["dec_pm"]), i) < 2 and t["w1mpro_pm"] and t["w2mpro_pm"]]
        if len(m) != 1:
            continue
        mags = [("J", m[0]["j_m"]), ("H", m[0]["h_m"]), ("K", m[0]["k_m"])] + ([("W1", w[0]["w1mpro_pm"]), ("W2", w[0]["w2mpro_pm"])] if len(w) == 1 else [])
        um = np.log([ZERO[b][0] for b, _ in mags])
        mjy = np.log([ZERO[b][1] * 1e3 * 10 ** (-0.4 * float(v)) for b, v in mags])
        others = [(r[j], d[j]) for j in np.nonzero((far < 45) & (red < red[i] + 4))[0]]
        for cut in cuts:
            here = np.log(cut.wavelength_at(r[i], d[i]))
            got = measure(cut, r[i], d[i], others) if here <= um[-1] else None
            if got and got["mjy"] > 10 * got["err_random"]:
                out.append(got["mjy"] / np.exp(np.interp(here, um, mjy)))
    return out


def main():
    with ProcessPoolExecutor(3) as pool:
        results = list(pool.map(patch, PATCHES))
    for p, r in zip(PATCHES, results):
        print(f"RA {p[0]:9.4f}  Dec {p[1]:+9.4f}  band {p[3]}: " + (f"{len(r):4d} measurements, typical ratio {np.median(r):.3f}" if r else "no pictures on disk"))
    every = np.concatenate([r for r in results if r])
    print(f"All {len(every)}: typical {np.median(every):.3f}, two thirds between {np.percentile(every, 16):.2f} and {np.percentile(every, 84):.2f}, "
          f"{100 * np.mean(abs(every - 1) < 0.1):.0f}% within 10%")


if __name__ == "__main__":
    main()

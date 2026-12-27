"""Phase 1: check every downloaded comet/comparison pair and draw the figures.

Rules are fixed before looking at results: every star that passes the same
brightness and isolation cuts is reported, not only the good ones.
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pipeline import gaia
from pipeline.cutout import PIXEL_ARCSEC, Cutout, align, flag_bits, north_up
from pipeline.horizons import ephemeris
from pipeline.irsa import cutout_path
from pipeline.measure import aperture_snr, brightest, centroid
from pipeline.phase1_download import load_candidates, size

STAR_MIN_SNR = 10
STAR_ISOLATION = 20      # arcsec: no comparably bright Gaia star closer than this
SEARCH_RADIUS_PX = 10    # look for the comet this far from the prediction


def star_offsets(cut, table, avoid):
    """Offset (px) between Gaia and measured position for each usable star."""
    ra, dec = gaia.at_epoch(table, cut.mjd_mid)
    rp = np.ma.filled(np.ma.array(table["phot_rp_mean_mag"], dtype=float), 99)
    ny, nx = cut.image.shape
    out = {}
    for i in np.argsort(rp):
        if rp[i] > 15.5:
            break
        x, y = cut.pixel(ra[i], dec[i])
        if not (6 < x < nx - 7 and 6 < y < ny - 7) or np.hypot(x - avoid[0], y - avoid[1]) < 12:
            continue
        sep = np.hypot((ra - ra[i]) * np.cos(np.radians(dec[i])), dec - dec[i]) * 3600
        if ((sep > 0) & (sep < STAR_ISOLATION) & (rp < rp[i] + 2)).any():
            continue
        if aperture_snr(cut.image, x, y) < STAR_MIN_SNR:
            continue
        c = centroid(cut.image, x, y)
        if c:
            out[int(i)] = (c[0] - x, c[1] - y)
    return out


def check_pair(obs, ref):
    a = Cutout(cutout_path(obs["url"], obs["ra"], obs["dec"], size(obs)))
    b = Cutout(cutout_path(ref["url"], obs["ra"], obs["dec"], size(obs)))
    e = ephemeris("C/2025 N1", a.mjd_mid)
    ra, dec = float(e["ra"][0]), float(e["dec"][0])
    px, py = a.pixel(ra, dec)
    cx, cy = centroid(a.image, *brightest(a.image, px, py, SEARCH_RADIUS_PX))
    bx, by = b.pixel(*a.sky(cx, cy))
    table = gaia.stars(round(obs["ra"], 4), round(obs["dec"], 4), 0.75 * size(obs))
    sa, sb = star_offsets(a, table, (px, py)), star_offsets(b, table, (-99, -99))
    both = sorted(set(sa) & set(sb))
    j, i = int(round(cx)), int(round(cy))
    box = a.flags[i - 2:i + 3, j - 2:j + 3]
    hidden = {n: int(((box >> bit) & 1).sum()) for n, bit in flag_bits(a.flag_header).items()
              if n in ("SOURCE", "OUTLIER", "TRANSIENT")}
    dist = lambda s: [round(float(np.hypot(*s[k])), 3) for k in both]
    r = dict(comet_obs=obs["obs_id"], comet_date_utc=a.date, comparison_obs=ref["obs_id"],
             comparison_date_utc=b.date, finast=[a.finast, b.finast],
             wavelength_um=[round(a.wavelength_at(ra, dec), 4), round(b.wavelength_at(ra, dec), 4)],
             predicted_radec=[ra, dec], measured_radec=list(a.sky(cx, cy)),
             horizons_offset_px=round(float(np.hypot(cx - px, cy - py)), 3),
             comet_snr=round(float(aperture_snr(a.image, cx, cy)), 1),
             same_spot_snr_in_comparison=round(float(aperture_snr(b.image, bx, by)), 1),
             gaia_stars_used=len(both), star_offsets_comet_image_px=dist(sa),
             star_offsets_comparison_px=dist(sb),
             pixels_flagged_near_comet_of_25=hidden, urls=[obs["url"], ref["url"]])
    # Image-to-image star agreement is measured on the sky, since the two images are rotated.
    ga, gb = gaia.at_epoch(table, a.mjd_mid), gaia.at_epoch(table, b.mjd_mid)
    rel = []
    for k in both:
        s = []
        for cut, g, off in ((a, ga, sa), (b, gb, sb)):
            x, y = cut.pixel(g[0][k], g[1][k])
            m = cut.sky(x + off[k][0], y + off[k][1])
            s.append(((m[0] - g[0][k]) * np.cos(np.radians(m[1])), m[1] - g[1][k]))
        rel.append(round(float(np.hypot(s[0][0] - s[1][0], s[0][1] - s[1][1]) * 3600 / PIXEL_ARCSEC), 3))
    r["star_offsets_between_images_px"] = rel
    stars_ok = sum(p < 1 and q < 1 and m < 1 for p, q, m in
                   zip(r["star_offsets_comet_image_px"], r["star_offsets_comparison_px"], rel))
    r["checks"] = dict(three_gaia_stars_within_1px=stars_ok >= 3,
                       horizons_within_2px=r["horizons_offset_px"] < 2,
                       comet_present=r["comet_snr"] > 10,
                       absent_in_comparison=abs(r["same_spot_snr_in_comparison"]) < 3)
    return r, a, b


def figure(r, a, b, path):
    ra, dec = r["predicted_radec"]
    grid, shape = north_up(ra, dec)
    ia, ib = align(a, grid, shape), align(b, grid, shape)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.9), facecolor="#0c0c0d")
    panels = [(ia, f"Comet image\n{r['comet_date_utc'][:16]} UTC, {r['wavelength_um'][0]:.3f} µm"),
              (ib, f"Same sky, other date\n{r['comparison_date_utc'][:16]} UTC, {r['wavelength_um'][1]:.3f} µm"),
              (ia - ib, "Difference (left minus middle)")]
    c = (shape[0] - 1) / 2
    for ax, (im, title) in zip(axes, panels):
        ax.imshow(np.arcsinh(im / 0.15), origin="lower", cmap="gray", vmin=-1.2, vmax=3.2)
        ax.add_patch(plt.Circle((c, c), 9, fill=False, color="#e8a04c", lw=1.5))
        ax.set_title(title, color="#eeeae2", fontsize=11)
        ax.axis("off")
    axes[0].plot([6, 6 + 120 / PIXEL_ARCSEC], [6, 6], color="#eeeae2", lw=2)
    axes[0].text(6, 9, "2 arcmin", color="#eeeae2", fontsize=9)
    fig.text(0.5, 0.03, "3I/ATLAS. Circle: position predicted by JPL Horizons for SPHEREx, not fitted. North up, east left, "
             "same brightness scale. Black squares: masked bad pixels. Data: NASA/JPL-Caltech SPHEREx via IRSA.", color="#a8a49c", ha="center", fontsize=9)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.88, bottom=0.08, wspace=0.02)
    fig.savefig(path, dpi=110, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    results = []
    for obs in load_candidates():
        for n, ref in enumerate(obs["refs"][:2]):
            r, a, b = check_pair(obs, ref)
            results.append(r)
            if n == 0:
                figure(r, a, b, f"results/phase1_{obs['obs_id']}.png")
            print(r["comet_obs"], "vs", r["comparison_obs"], r["wavelength_um"], "offset", r["horizons_offset_px"],
                  "SNR", r["comet_snr"], "/", r["same_spot_snr_in_comparison"], "stars", r["gaia_stars_used"],
                  r["star_offsets_comet_image_px"], r["star_offsets_comparison_px"], rel_max(r), "flags",
                  r["pixels_flagged_near_comet_of_25"], [k for k, v in r["checks"].items() if not v] or "ALL PASS")
    json.dump(results, open("results/phase1_checks.json", "w"), indent=1)


def rel_max(r):
    v = r["star_offsets_between_images_px"]
    return max(v) if v else None


if __name__ == "__main__":
    main()

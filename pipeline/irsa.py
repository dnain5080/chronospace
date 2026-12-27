"""Search IRSA for SPHEREx images and download small cutouts (cached on disk)."""
import math
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor

import astropy.units as u
import requests
from astropy.coordinates import SkyCoord
from astroquery.ipac.irsa import Irsa

from pipeline.store import RAW

COLLECTIONS = ["spherex_dr1", "spherex_qr3"]
CUTOUTS = RAW / "cutouts"
IMAGE_URL = re.compile(r"https://irsa\.ipac\.caltech\.edu/ibe/data/spherex/\w+/level2/[\w-]+/[\w-]+/\d/level2_(\w+?)D([1-6])_spx_[\w-]+\.fits")


def search(ra, dec, detector=None):
    """All DR1+QR3 images covering a point: list of dicts sorted by time."""
    table = Irsa.query_sia(pos=(SkyCoord(ra, dec, unit="deg"), 5 * u.arcsec),
                           collection=COLLECTIONS)
    rows = []
    for r in table:
        det = int(str(r["energy_bandpassname"])[-1])
        if detector and det != detector:
            continue
        url = str(r["access_url"])
        name = url.rsplit("/", 1)[-1]
        rows.append(dict(obs_id=re.match(r"level2_(.+?)D\d_spx", name).group(1), detector=det,
                         mjd_mid=(float(r["t_min"]) + float(r["t_max"])) / 2,
                         collection=str(r["obs_collection"]), url=url,
                         region=[float(v) for v in str(r["s_region"]).split() if v[-1].isdigit()]))
    return sorted(rows, key=lambda r: r["mjd_mid"])


def cutout_path(url, ra, dec, size):
    return CUTOUTS / f"{url.rsplit('/', 1)[-1][:-5]}_{ra:.4f}_{dec:+.4f}_{size:g}.fits"


def have(url, ra, dec, margin=0.02):
    """A cutout already on disk that shows this place with `margin` degrees to spare, or None."""
    for path in CUTOUTS.glob(url.rsplit("/", 1)[-1][:-5] + "_*.fits"):
        r, d, size = (float(v) for v in path.stem.rsplit("_", 3)[1:])
        room = size / 2 - margin
        if abs(d - dec) <= room and abs((r - ra + 180) % 360 - 180) * math.cos(math.radians(dec)) <= room:
            return path


def fetch(url, ra, dec, size, timeout=60):
    """Bytes of a cutout's IMAGE, FLAGS, VARIANCE and ZODI layers.

    IRSA appends a 3.8 MB star-shape table (EPSF) to every cutout. It comes
    last, so we stop reading when it starts: about 0.1 MB instead of 4 MB."""
    data = b""
    with requests.get(url, params={"center": f"{ra},{dec}", "size": size}, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        for chunk in r.iter_content(16384):
            start = max(0, len(data) - 100)
            data += chunk
            if not data.startswith(b"SIMPLE"):
                raise RuntimeError(f"IRSA did not return a FITS file for {url}: {data[:200]!r}")
            end = data.find(b"XTENSION= 'BINTABLE'", start)
            if end > 0:
                return data[:end]
    raise RuntimeError(f"cutout ended early: {url}")


def download(url, ra, dec, size):
    """Download one cutout unless cached. size is in degrees."""
    path = cutout_path(url, ra, dec, size)
    if path.exists():
        return path
    if os.environ.get("WANDERER_NO_DOWNLOADS"):  # for testing without using more of NASA's bandwidth
        raise RuntimeError("downloads are switched off")
    for attempt in range(3):  # NASA's server sometimes drops a connection halfway
        try:
            content = fetch(url, ra, dec, size)
            break
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError):
            if attempt == 2:
                raise
            time.sleep(1 + attempt)
    CUTOUTS.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    tmp.write_bytes(content)
    tmp.rename(path)
    return path


def download_many(jobs, workers=4):
    """jobs: list of (url, ra, dec, size). Returns paths in the same order."""
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(lambda j: download(*j), jobs))

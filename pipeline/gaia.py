"""Gaia DR3 stars from IRSA, moved to the date of the observation."""
import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astroquery.ipac.irsa import Irsa

from pathlib import Path

CACHE = Path(__file__).parent.parent / "data/raw/gaia"


def stars(ra, dec, radius_deg):
    path = CACHE / f"{ra:.4f}_{dec:+.4f}_{radius_deg:g}.ecsv"
    if not path.exists():
        t = Irsa.query_region(SkyCoord(ra, dec, unit="deg"), catalog="gaia_dr3_source",
                              radius=radius_deg * u.deg,
                              columns="ra,dec,ref_epoch,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag")
        CACHE.mkdir(parents=True, exist_ok=True)
        t.write(path, format="ascii.ecsv")
    return Table.read(path, format="ascii.ecsv")


def at_epoch(t, mjd):
    """Positions (deg) with proper motion applied. Missing motion counts as 0."""
    years = 2000 + (mjd - 51544.5) / 365.25 - np.array(t["ref_epoch"], float)
    pmra = np.ma.filled(np.ma.array(t["pmra"], dtype=float), 0)
    pmdec = np.ma.filled(np.ma.array(t["pmdec"], dtype=float), 0)
    pmra, pmdec = np.nan_to_num(pmra), np.nan_to_num(pmdec)
    dec = np.array(t["dec"], float) + pmdec * years / 3.6e6
    ra = np.array(t["ra"], float) + pmra * years / 3.6e6 / np.cos(np.radians(dec))
    return ra, dec

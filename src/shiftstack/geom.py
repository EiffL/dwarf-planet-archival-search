"""Observer positions and sky-plane geometry.

All times are JD in TDB unless stated.  Vectors are ICRF equatorial, in au, relative to the solar-system
barycentre.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline

OBLIQUITY = np.radians(23.4392911)
ECLIPTIC_POLE = np.array([0.0, -np.sin(OBLIQUITY), np.cos(OBLIQUITY)])


def earth_bary(jd):
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    p = get_body_barycentric("earth", Time(jd, format="jd", scale="tdb"))
    return np.stack([p.x.to_value("AU"), p.y.to_value("AU"), p.z.to_value("AU")], axis=-1)


SITES = {"F51": (-156.2569, 20.7071, 3048.0),       # Pan-STARRS 1, Haleakala: east longitude, latitude (deg), height (m)
         "I41": (-116.8597, 33.3573, 1663.0),       # ZTF, Palomar
         "950": (-17.8775, 28.7619, 2336.0)}        # La Palma


def site_offset(jd_tdb, stn):
    """Geocentric ICRS offset (au) of a ground station."""
    import astropy.units as u
    from astropy.coordinates import EarthLocation
    from astropy.time import Time
    lon, lat, h = SITES[stn]
    g = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m).get_gcrs_posvel(Time(jd_tdb, format="jd", scale="tdb"))[0]
    return g.xyz.to_value("AU")


class Observer:
    """Barycentric ICRF position (au) of TESS (JPL Horizons body -95) against time (JD, TDB)."""

    def __init__(self, jd0, jd1, body="-95", step="30m"):
        from astroquery.jplhorizons import Horizons
        v = Horizons(id=body, location="500@0", epochs={"start": f"JD{jd0 - 0.2}", "stop": f"JD{jd1 + 0.2}", "step": step}).vectors(refplane="earth")
        self._p = CubicSpline(np.asarray(v["datetime_jd"], float), np.c_[np.asarray(v["x"], float), np.asarray(v["y"], float), np.asarray(v["z"], float)], axis=0)

    def pos(self, jd):
        return self._p(np.asarray(jd, float))


def unit(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def radec(v):
    v = np.asarray(v, float)
    r = np.linalg.norm(v, axis=-1)
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360.0, np.degrees(np.arcsin(v[..., 2] / r))


def tangent_basis(ra_deg, dec_deg):
    """Unit vectors (east, north) at a sky position."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    e = np.array([-np.sin(ra), np.cos(ra), 0.0])
    n = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    return e, n


def prograde_direction(nc):
    """Unit vector along increasing ecliptic longitude at the sky direction nc."""
    lam = np.cross(ECLIPTIC_POLE, nc)
    return lam / np.linalg.norm(lam)

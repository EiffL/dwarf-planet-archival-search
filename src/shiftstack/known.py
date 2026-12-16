"""Known distant objects (the MPC's Distant.txt): two-body positions for identifying detections.

Two-body propagation of osculating heliocentric elements over several years is good to roughly an
arcminute for trans-Neptunian objects, a few TESS pixels, which is enough to identify a detection.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

K = 0.01720209895
EPS = np.radians(23.439291111)


def _unpack_epoch(s):
    cent = {"I": 1800, "J": 1900, "K": 2000}[s[0]]
    year = cent + int(s[1:3])

    def v(c):
        return int(c) if c.isdigit() else ord(c) - ord("A") + 10
    from astropy.time import Time
    return Time(f"{year:04d}-{v(s[3]):02d}-{v(s[4]):02d}", scale="tt").jd


def load_distant(path):
    """Orbits from a file in the MPC's export format (Distant.txt)."""
    rows = []
    for line in open(path):
        if not line.strip():
            continue
        rows.append(dict(packed=line[0:7].strip(), H=float(line[8:13]) if line[8:13].strip() else np.nan,
                         epoch=_unpack_epoch(line[20:25]), M=float(line[26:35]), argp=float(line[37:46]),
                         node=float(line[48:57]), inc=float(line[59:68]), e=float(line[70:79]), a=float(line[92:103]),
                         name=line[166:194].strip()))
    return pd.DataFrame(rows)


def kepler_E(M, e, tol=1e-12):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi
    E = M + e * np.sin(M)
    for _ in range(60):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < tol:
            break
    return E


def helio_xyz(df, jd):
    """Heliocentric equatorial J2000 positions (au) at JD (TT/TDB) from osculating elements."""
    a, e = df.a.values, df.e.values
    n = K / a**1.5                                   # rad/day (two-body, massless)
    M = np.radians(df.M.values) + n * (jd - df.epoch.values)
    E = kepler_E(M, e)
    xp = a * (np.cos(E) - e)
    yp = a * np.sqrt(1 - e * e) * np.sin(E)
    w, O, i = np.radians(df.argp.values), np.radians(df.node.values), np.radians(df.inc.values)
    cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(O), np.sin(O), np.cos(i), np.sin(i)
    x = (cO * cw - sO * sw * ci) * xp + (-cO * sw - sO * cw * ci) * yp
    y = (sO * cw + cO * sw * ci) * xp + (-sO * sw + cO * cw * ci) * yp
    z = (sw * si) * xp + (cw * si) * yp
    ye = y * np.cos(EPS) - z * np.sin(EPS)
    ze = y * np.sin(EPS) + z * np.cos(EPS)
    return np.stack([x, ye, ze], axis=1)


def sun_bary(jd):
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    p = get_body_barycentric("sun", Time(jd, format="jd", scale="tdb"))
    return np.array([p.x.to_value("AU"), p.y.to_value("AU"), p.z.to_value("AU")])


def apparent(df, jd, obs_bary):
    """RA, Dec (deg), heliocentric r, observer distance and approximate V for every object at JD."""
    sun = sun_bary(jd)
    h = helio_xyz(df, jd)
    r = np.linalg.norm(h, axis=1)
    # one light-time iteration
    topo = h + sun - obs_bary
    delta = np.linalg.norm(topo, axis=1)
    lt = delta * 0.0057755183
    h2 = helio_xyz(df, jd - lt.mean()) if len(df) else h
    topo = h2 + sun - obs_bary
    delta = np.linalg.norm(topo, axis=1)
    ra = np.degrees(np.arctan2(topo[:, 1], topo[:, 0])) % 360
    dec = np.degrees(np.arcsin(topo[:, 2] / delta))
    V = df.H.values + 5 * np.log10(r * delta)
    return ra, dec, r, delta, V


def in_field(df, jd, obs_bary, wcs, vmax=22.5, margin=0):
    """Known objects on a detector (cube pixel coordinates) at JD, brighter than vmax."""
    ra, dec, r, delta, V = apparent(df, jd, obs_bary)
    sel = np.where(V < vmax)[0]
    pix = wcs.all_world2pix(np.c_[ra[sel], dec[sel]], 0, quiet=True)
    x, y = pix[:, 0], pix[:, 1]
    # reject the far-side WCS branch: require the tangent-plane point to round-trip
    back = wcs.all_pix2world(pix, 0)
    dd = np.hypot((back[:, 0] - ra[sel]) * np.cos(np.radians(dec[sel])), back[:, 1] - dec[sel])
    ok = (x > -margin) & (x < 2048 + margin) & (y > -margin) & (y < 2048 + margin) & (dd < 0.01)
    out = df.iloc[sel[ok]].copy()
    out["ra"], out["dec"], out["r"], out["delta"], out["V"] = ra[sel[ok]], dec[sel[ok]], r[sel[ok]], delta[sel[ok]], V[sel[ok]]
    out["x"], out["y"] = x[ok], y[ok]
    return out.sort_values("V")

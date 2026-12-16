"""Ephemerides: the two-body orbit of the TESS-stage fits, its refit to positions, and positions from a layup
orbit fit."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from . import geom, orbit

ARCSEC = 206265.0
SIG_TESS, SIG_ZTF = 8.0, 1.5                                  # arcsec per axis: positions from TESS and from ZTF stacks


class FitOrbit:
    """Two-body barycentric orbit given by six parameters at the first TESS epoch (jd0, ra0, dec0, seen from
    the spacecraft at obs0): the offsets dRA cos(Dec) and dDec from (ra0, dec0) in arcsec, the distance in
    au, the radial velocity in 1e-3 au/day, and the angular velocity east and north in arcsec/day."""

    def __init__(self, p, jd0, ra0, dec0, obs0):
        self.p, self.jd0, self.ra0, self.dec0, self.obs0 = np.asarray(p, float), jd0, ra0, dec0, np.asarray(obs0, float)
        ra = ra0 + self.p[0] / 3600 / np.cos(np.radians(dec0))
        dec = dec0 + self.p[1] / 3600
        self.r0, self.v0 = orbit.state_from_fit(ra, dec, self.p[2], self.p[4] / ARCSEC, self.p[5] / ARCSEC, self.p[3] * 1e-3, self.obs0)
        self._sol = {}

    @classmethod
    def from_json(cls, path):
        o = json.load(open(path))["orbit"]
        return cls(o["p"], o["jd0"], o["ra0"], o["dec0"], o["obs0"])

    def with_parameters(self, p):
        return FitOrbit(p, self.jd0, self.ra0, self.dec0, self.obs0)

    def _dense(self, sign):
        if sign not in self._sol:
            f = lambda t, y: np.r_[y[3:], -orbit.K2 * y[:3] / np.linalg.norm(y[:3])**3]
            self._sol[sign] = solve_ivp(f, [0, sign * 6000.0], np.r_[self.r0, self.v0], rtol=1e-11, atol=1e-13, dense_output=True).sol
        return self._sol[sign]

    def state(self, jd):
        dt = jd - self.jd0
        y = self._dense(1 if dt >= 0 else -1)(dt)
        return y[:3], y[3:]

    def elements(self):
        """a (au), e, i (deg, ecliptic), q (au) and the barycentric distance at jd0 (au)."""
        a, e, inc = orbit.elements(self.r0, self.v0)
        return dict(a=float(a), e=float(e), i=float(inc), q=float(a * (1 - e)), r=float(np.linalg.norm(self.r0)))

    def radec(self, jd, obs=None):
        """Astrometric RA, Dec (deg) and distance (au) at TDB JDs, from the geocentre or the given barycentric
        observer positions."""
        jd = np.atleast_1d(jd)
        out = np.zeros((len(jd), 3))
        observer = geom.earth_bary(jd) if obs is None else np.atleast_2d(obs)
        for i, t in enumerate(jd):
            r, v = self.state(t)
            rho = np.linalg.norm(r - observer[i])
            r, v = self.state(t - rho / orbit.C_AUD)
            topo = r - observer[i]
            ra, dec = geom.radec(topo)
            out[i] = ra, dec, np.linalg.norm(topo)
        return out[:, 0], out[:, 1], out[:, 2]


def refit(start, epochs, sky):
    """Fit the six parameters of the two-body orbit `start` to positions.

    epochs: TESS epochs (jd, ra, dec, and the spacecraft's barycentric position obs_x, obs_y, obs_z); their stack
    positions get SIG_TESS per axis.  sky: positions seen from the geocentre, with columns jd (TDB), ra, dec (deg)
    and sigma (arcsec per axis).  The loss is soft-L1, so that a wrong position among them does not pull the fit.
    Returns the fitted orbit, the covariance of its parameters, and the residuals (orbit minus position, arcsec
    east and north) of the TESS epochs and of the sky positions."""
    tess_obs = [np.array([e["obs_x"], e["obs_y"], e["obs_z"]]) for e in epochs]

    def residuals(p, scaled=True):
        o = start.with_parameters(p)
        rt = []
        for e, obs in zip(epochs, tess_obs):
            ra, dec, _ = o.radec(e["jd"], obs=obs)
            rt.append([(ra[0] - e["ra"]) * np.cos(np.radians(e["dec"])) * 3600, (dec[0] - e["dec"]) * 3600])
        ra, dec, _ = o.radec(sky.jd.values)
        rs = np.c_[(ra - sky.ra.values) * np.cos(np.radians(sky.dec.values)) * 3600, (dec - sky.dec.values) * 3600]
        return np.r_[np.ravel(rt) / SIG_TESS, (rs / sky.sigma.values[:, None]).ravel()] if scaled else (np.array(rt), rs)

    r = least_squares(residuals, start.p, x_scale=[5, 5, 0.3, 0.3, 0.02, 0.02], loss="soft_l1", f_scale=2.0)
    return start.with_parameters(r.x), np.linalg.inv(r.jac.T @ r.jac), *residuals(r.x, scaled=False)


def layup_fit(path):
    """The layup orbit fit saved by fit_orbit.py, as the record array layup works with."""
    return pd.DataFrame([json.load(open(path))["fit"]]).to_records(index=False)


def layup_state(fit, jd_tdb):
    """Barycentric position and velocity (au, au/day, ICRF) of a layup orbit fit at a TDB JD."""
    from layup.propagate import propagate
    from layup.utilities.cache_location import default_cache_dir
    s = propagate(fit, jd_tdb - 2400000.5, str(default_cache_dir()))
    return np.array([s["x"][0], s["y"][0], s["z"][0]]), np.array([s["xdot"][0], s["ydot"][0], s["zdot"][0]])


def layup_radec(fit, jd_tdb, observer):
    """Astrometric RA, Dec (deg) of a layup orbit fit at TDB JDs, seen from barycentric observer positions [n, 3] (au)."""
    out = []
    for t, o in zip(np.atleast_1d(jd_tdb), np.atleast_2d(observer)):
        r, v = layup_state(fit, t)
        out.append(geom.radec(r - v * np.linalg.norm(r - o) / orbit.C_AUD - o))
    return np.array(out).T

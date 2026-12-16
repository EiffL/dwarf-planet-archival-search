"""Short-arc orbit families: turn a single-sector (distance, angular-rate) fit into predicted sky
positions at another epoch, sampling the unconstrained radial velocity.  Two-body barycentric motion
(GM = Sun + planets) is ample for locating a detector region years later."""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from . import geom

K2 = 0.01720209895**2 * 1.0013418      # GM of Sun + planets, au^3/day^2
C_AUD = 173.144632674                   # speed of light, au/day


def state_from_fit(ra, dec, rho, om_e, om_n, vr, obs_pos):
    """Barycentric position/velocity (au, au/day) from a topocentric direction, distance and rates."""
    e, n = geom.tangent_basis(ra, dec)
    u = geom.unit(ra, dec)
    r = obs_pos + rho * u
    v = rho * (om_e * e + om_n * n) + vr * u
    return r, v


def propagate(r, v, dt):
    f = lambda t, y: np.r_[y[3:], -K2 * y[:3] / np.linalg.norm(y[:3])**3]
    sol = solve_ivp(f, [0, dt], np.r_[r, v], rtol=1e-10, atol=1e-12)
    return sol.y[:3, -1], sol.y[3:, -1]


def elements(r, v):
    """a, e, i (deg, ecliptic) of a barycentric state."""
    eps = np.radians(23.4392911)
    R = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    r, v = R @ r, R @ v
    h = np.cross(r, v)
    rn = np.linalg.norm(r)
    a = 1.0 / (2.0 / rn - v @ v / K2)
    ev = np.cross(v, h) / K2 - r / rn
    return a, np.linalg.norm(ev), np.degrees(np.arccos(h[2] / np.linalg.norm(h)))


def predict(ra, dec, rho, om_e, om_n, vr, obs0, jd0, jd1, obs1):
    r, v = state_from_fit(ra, dec, rho, om_e, om_n, vr, obs0)
    r1, v1 = propagate(r, v, jd1 - jd0)
    topo = r1 - obs1
    lt = np.linalg.norm(topo) / C_AUD
    topo = r1 - v1 * lt - obs1
    ra1, dec1 = geom.radec(topo)
    return float(ra1), float(dec1), float(np.linalg.norm(topo)), elements(r, v)

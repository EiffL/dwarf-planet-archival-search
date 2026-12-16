"""Link test: does a detection in a later TESS sector belong to the track so far?

    python src/link.py --track candidate.json --detections s59_detections.csv --out link.json

For every unidentified detection of the later sector, one orbit is fitted to the track's epochs plus that
detection.  Each epoch gives a stack position (sigma SIG_POS per axis) and a linear sky rate (sigma SIG_RATE
per axis).  The orbit is two-body and barycentric, with six parameters at the first epoch: position offsets
(arcsec), distance (au), radial velocity (1e-3 au/day) and angular velocity (arcsec/day).  A detection is
linked if the fit is acceptable (chi-squared probability above P_MIN) and the orbit is bound; exactly one must
be.  The output is the track with the new epoch and the fitted orbit.
"""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_distribution

from shiftstack import geom, orbit
from shiftstack.ephem import ARCSEC, FitOrbit

SIG_POS, SIG_RATE = 8.0, 0.6          # arcsec, arcsec/day
P_MIN = 1e-3


def as_epoch(row, index=None):
    e = {k: (v.item() if hasattr(v, "item") else v) for k, v in dict(row).items() if pd.notna(v)}
    if index is not None:
        e["detection"] = int(index) + 1                      # its place in the table of detections, counted from 1
    return e


def fit(epochs, d_range):
    E = [dict(jd=e["jd"], ra=e["ra"], dec=e["dec"], rate=np.array([e["rate_e"], e["rate_n"]]) / ARCSEC,
              rdot=np.array([e["rdot_e"], e["rdot_n"]]), obs=np.array([e["obs_x"], e["obs_y"], e["obs_z"]]),
              basis=geom.tangent_basis(e["ra"], e["dec"])) for e in epochs]
    e0 = E[0]

    def residuals(p):
        o = FitOrbit(p, e0["jd"], e0["ra"], e0["dec"], e0["obs"])
        out = [p[0] / SIG_POS, p[1] / SIG_POS]
        out += list((np.array([p[4], p[5]]) / ARCSEC - e0["rdot"] / p[2] - e0["rate"]) * ARCSEC / SIG_RATE)
        for e in E[1:]:
            r, v = orbit.propagate(o.r0, o.v0, e["jd"] - e0["jd"])
            topo = r - v * np.linalg.norm(r - e["obs"]) / orbit.C_AUD - e["obs"]
            rho = np.linalg.norm(topo)
            ra, dec = geom.radec(topo)
            out += [(ra - e["ra"]) * np.cos(np.radians(e["dec"])) * 3600 / SIG_POS, (dec - e["dec"]) * 3600 / SIG_POS]
            out += list(((np.array([v @ e["basis"][0], v @ e["basis"][1]]) - e["rdot"]) / rho - e["rate"]) * ARCSEC / SIG_RATE)
        return np.array(out)

    best = None
    for d0 in np.linspace(d_range[0], d_range[1], 5):
        for vr0 in (-1.7, 0.0, 1.7):                                              # 1e-3 au/day: about -3, 0, +3 km/s
            om0 = (e0["rate"] + e0["rdot"] / d0) * ARCSEC
            r = least_squares(residuals, [0, 0, d0, vr0, om0[0], om0[1]], x_scale=[5, 5, 0.5, 0.5, 0.3, 0.3])
            if best is None or r.cost < best.cost:
                best = r
    res = residuals(best.x).reshape(-1, 4)
    o = FitOrbit(best.x, e0["jd"], e0["ra"], e0["dec"], e0["obs"])
    dof = res.size - 6
    return dict(jd0=e0["jd"], ra0=e0["ra"], dec0=e0["dec"], obs0=e0["obs"].tolist(), p=best.x.tolist(),
                cov=np.linalg.inv(best.jac.T @ best.jac).tolist(), chi2=float(2 * best.cost), dof=dof,
                probability=float(chi2_distribution.sf(2 * best.cost, dof)), **o.elements(),
                residuals=[dict(sector=e["sector"], position_arcsec=(r[:2] * SIG_POS).round(2).tolist(),
                                rate_arcsec_per_day=(r[2:] * SIG_RATE).round(3).tolist()) for e, r in zip(epochs, res)])


ap = argparse.ArgumentParser()
ap.add_argument("--track", required=True)
ap.add_argument("--detections", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

track = json.load(open(args.track))
epochs = track["epochs"]
d_range = (epochs[0]["d_min"], epochs[0]["d_max"])
detections = pd.read_csv(args.detections)
tested = []
for i, row in detections[detections.known.isna()].iterrows():
    o = fit(epochs + [as_epoch(row)], d_range)
    linked = bool(o["probability"] > P_MIN and 0 < o["e"] < 1)
    tested.append(dict(detection=i + 1, x=row.x, y=row.y, z_ref=round(row.z_ref, 2), chi2=round(o["chi2"], 2), dof=o["dof"], linked=linked))
    print(f"detection {i + 1}: ({row.x}, {row.y}) z = {row.z_ref:.1f}: chi2 = {o['chi2']:.2f} for {o['dof']} dof{'  <- linked' if linked else ''}")
    if linked:
        best, new = o, as_epoch(row, i)
if sum(t["linked"] for t in tested) != 1:
    raise SystemExit("expected exactly one detection to link")
best.update({k: round(best[k], n) for k, n in dict(chi2=2, probability=4, a=4, e=5, i=4, q=4, r=4).items()})
json.dump(dict(epochs=epochs + [new], orbit=best, tested=tested), open(args.out, "w"), indent=1)
print(f"orbit: a = {best['a']:.2f} au, e = {best['e']:.3f}, i = {best['i']:.3f} deg, q = {best['q']:.2f} au, r = {best['r']:.2f} au at JD {best['jd0']:.1f}; "
      f"chi2 = {best['chi2']:.2f} for {best['dof']} dof")
for r in best["residuals"]:
    print(f"  sector {r['sector']}: position {r['position_arcsec']} arcsec, rate {r['rate_arcsec_per_day']} arcsec/day")

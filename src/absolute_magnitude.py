"""Absolute magnitude H_V of the object from the Pan-STARRS1 catalogue photometry and the fitted orbit.

    python src/absolute_magnitude.py --orbit orbit.json --ps1 ps1_detections.csv --phase-coefficient none --out absolute_magnitude.json

Each PSF magnitude is reduced to 1 au from the Sun and from the Earth, and to zero phase angle with a linear
phase coefficient.  V comes from the mean reduced g and r magnitudes (Tonry et al. 2012).
"""
import argparse
import json

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from shiftstack import ephem

PHASE_COEFFICIENT = {"none": 0.0, "linear_0p14": 0.14}        # mag/deg, by option of the decision phase_coefficient

ap = argparse.ArgumentParser()
ap.add_argument("--orbit", required=True)
ap.add_argument("--ps1", required=True)
ap.add_argument("--phase-coefficient", choices=PHASE_COEFFICIENT, required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
beta = PHASE_COEFFICIENT[args.phase_coefficient]

fit = ephem.layup_fit(args.orbit)
ps = pd.read_csv(args.ps1)
t = Time(ps.obsTime.values, format="mjd", scale="tai").tdb
sun, earth = (get_body_barycentric(b, t).xyz.to_value("au").T for b in ("sun", "earth"))
rows = []
for i, r in enumerate(ps.itertuples()):
    p, _ = ephem.layup_state(fit, t.jd[i])
    rh, dl = np.linalg.norm(p - sun[i]), np.linalg.norm(p - earth[i])
    alpha = np.degrees(np.arccos((p - sun[i]) @ (p - earth[i]) / (rh * dl)))
    rows.append(dict(filter="grizy"[r.filterID - 1], err=1.0857 / r.snr, rh=rh, alpha=alpha, reduced=r.mag - 5 * np.log10(rh * dl) - beta * alpha))
d = pd.DataFrame(rows)
H = {}
for f, g in d.groupby("filter"):
    w = 1 / np.maximum(g.err, 0.05)**2
    H[f] = dict(n=len(g), mean=round(float(np.sum(w * g.reduced) / w.sum()), 3), sigma=round(float(1 / np.sqrt(w.sum())), 3),
                scatter=round(float(g.reduced.std()), 3))
    print(f"  {f}: n = {len(g)}  H = {H[f]['mean']:.2f} +- {H[f]['sigma']:.2f}  (scatter {H[f]['scatter']:.2f})")
g, r, i = (H[f]["mean"] for f in "gri")
sg, sr, si = (H[f]["sigma"] for f in "gri")
H_V = r + 0.006 + 0.474 * (g - r)                                # Tonry et al. (2012), PS1 to Johnson V
sigma = np.sqrt(0.526**2 * sr**2 + 0.474**2 * sg**2 + 0.012**2)  # H_V = 0.526 r + 0.474 g; 0.012 is the scatter of the relation
json.dump(dict(H_V=round(float(H_V), 3), sigma=round(float(sigma), 3), phase_coefficient_mag_per_deg=beta,
               g_minus_r=round(g - r, 3), sigma_g_minus_r=round(float(np.hypot(sg, sr)), 3),
               r_minus_i=round(r - i, 3), sigma_r_minus_i=round(float(np.hypot(sr, si)), 3),
               mean_phase_angle_deg=round(float(d.alpha.mean()), 3), heliocentric_distance_au=[round(float(d.rh.min()), 2), round(float(d.rh.max()), 2)],
               filters=H), open(args.out, "w"), indent=1)
print(f"heliocentric distance {d.rh.min():.2f}-{d.rh.max():.2f} au, phase angle {d.alpha.min():.2f}-{d.alpha.max():.2f} deg")
print(f"g-r = {g - r:.2f} +- {np.hypot(sg, sr):.2f}, r-i = {r - i:.2f} +- {np.hypot(sr, si):.2f}")
print(f"H_V = {H_V:.2f} +- {sigma:.2f} with a phase coefficient of {beta:.2f} mag/deg")

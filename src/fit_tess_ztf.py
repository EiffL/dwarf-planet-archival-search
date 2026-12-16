"""Refit the orbit to the TESS stack positions and the ZTF window-stack positions.

    python src/fit_tess_ztf.py --tess tess_orbit.json --ztf ztf_first_detections.csv --out tess_ztf_orbit.json

Same two-body orbit and parameters as the TESS link fit (link.py).  The TESS rates are left out: the arc is
now long enough that positions alone decide.  The fit is shiftstack.ephem.refit.
"""
import argparse
import json

import numpy as np
import pandas as pd

from shiftstack.ephem import SIG_ZTF, FitOrbit, refit

ap = argparse.ArgumentParser()
ap.add_argument("--tess", required=True)
ap.add_argument("--ztf", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
E = json.load(open(args.tess))["epochs"]
ztf = pd.read_csv(args.ztf)
sky = pd.DataFrame(dict(jd=ztf.jd_utc + 69.184 / 86400, ra=ztf.ra, dec=ztf.dec, sigma=SIG_ZTF))
o, cov, rt, rz = refit(FitOrbit.from_json(args.tess), E, sky)
el = {k: round(v, n) for (k, v), n in zip(o.elements().items(), (4, 5, 4, 4, 4))}
json.dump(dict(epochs=E, orbit=dict(jd0=o.jd0, ra0=o.ra0, dec0=o.dec0, obs0=o.obs0.tolist(), p=o.p.tolist(),
                                    cov=cov.tolist(), **el,
                                    tess_residuals_arcsec=rt.round(2).tolist(), ztf_residuals_arcsec=rz.round(3).tolist(),
                                    ztf_rms_arcsec=round(float(np.sqrt(np.mean(rz**2))), 3))), open(args.out, "w"), indent=1)
print("TESS residuals (arcsec):", " ".join(f"S{e['sector']}:({a:+.1f},{b:+.1f})" for e, (a, b) in zip(E, rt)))
print(f"ZTF: {len(ztf)} positions, rms per axis {np.sqrt(np.mean(rz**2)):.2f} arcsec")
print(f"orbit: a = {el['a']:.2f} au, e = {el['e']:.4f}, i = {el['i']:.4f} deg, q = {el['q']:.2f} au, r = {el['r']:.3f} au at JD {o.jd0:.1f}")

"""Predict where on a later TESS sector's detectors an object is, from what is known so far.

    python src/predict.py --track candidate.json --sector 59 --out prediction.json

From a single-sector candidate the prediction is the family of orbits that have its sky rate: a grid over
distance and over the radial velocity, which one sector does not measure, up to the escape speed.  The escape
speed is taken at the distance from the observer, so the fastest orbits of the family come out just unbound
(eccentricity up to 1.03).  From a linked track it is the fitted orbit, sampled from its covariance.  The
output lists the predicted positions and the 256-px tiles of the detector to search.
"""
import argparse
import json

import numpy as np
from tess_stars2px import TESS_Spacecraft_Pointing_Data, tess_stars2px_function_entry

from shiftstack import geom, orbit
from shiftstack.ephem import ARCSEC, FitOrbit

MARGIN = 32          # px around each predicted position
TILE = 256

ap = argparse.ArgumentParser()
ap.add_argument("--track", required=True)
ap.add_argument("--sector", type=int, required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

track = json.load(open(args.track))
pointing = TESS_Spacecraft_Pointing_Data()
jd = float(pointing.midtimes[list(pointing.sectors).index(args.sector)])       # middle of the sector
earth = geom.earth_bary(jd)                                                   # the spacecraft is within 0.003 au of it

rows = []
if "orbit" in track:
    o = track["orbit"]
    fit = FitOrbit(o["p"], o["jd0"], o["ra0"], o["dec0"], o["obs0"])
    for p in np.vstack([fit.p, np.random.default_rng(1).multivariate_normal(fit.p, np.array(o["cov"]), 300)]):
        ra, dec, delta = fit.with_parameters(p).radec(jd, obs=earth)
        rows.append(dict(ra=float(ra[0]), dec=float(dec[0]), delta=float(delta[0])))
else:
    e0 = track["epochs"][0]
    rate, rdot, obs0 = np.array([e0["rate_e"], e0["rate_n"]]) / ARCSEC, np.array([e0["rdot_e"], e0["rdot_n"]]), np.array([e0["obs_x"], e0["obs_y"], e0["obs_z"]])
    for d in np.r_[e0["d_min"], np.arange(np.ceil(e0["d_min"]), np.floor(e0["d_max"]) + 1.0), e0["d_max"]]:
        om = rate + rdot / d
        v_esc, v_t = np.sqrt(2 * orbit.K2 / d), d * np.hypot(*om)
        if v_t > v_esc:
            continue
        for fraction in (-0.9, -0.5, 0.0, 0.5, 0.9):                           # of the largest bound radial velocity
            ra, dec, delta, (a, e, inc) = orbit.predict(e0["ra"], e0["dec"], d, om[0], om[1], fraction * np.sqrt(v_esc**2 - v_t**2),
                                                        obs0, e0["jd"], jd, earth)
            rows.append(dict(d=float(d), vr_fraction=fraction, ra=ra, dec=dec, delta=delta, a=float(a), e=float(e), i=float(inc)))

detectors, tiles = set(), set()
for r in rows:
    hit = tess_stars2px_function_entry(0, r["ra"], r["dec"])
    on = [(int(c), int(k), float(col) - 45.0, float(row) - 1.0) for s, c, k, col, row in zip(hit[3], hit[4], hit[5], hit[6], hit[7]) if s == args.sector]
    if not on:
        r.update(camera=None, ccd=None, x=None, y=None)
        continue
    r["camera"], r["ccd"], r["x"], r["y"] = on[0]                               # x, y in cube pixels
    detectors.add((r["camera"], r["ccd"]))
    for tx in range(int((r["x"] - MARGIN) // TILE), int((r["x"] + MARGIN) // TILE) + 1):
        for ty in range(int((r["y"] - MARGIN) // TILE), int((r["y"] + MARGIN) // TILE) + 1):
            if 0 <= tx < 8 and 0 <= ty < 8:
                tiles.add((tx * TILE, ty * TILE))
off = sum(r["camera"] is None for r in rows)
print(f"sector {args.sector} (JD {jd:.1f}): {len(rows)} predicted positions, {off} off the detectors, on {sorted(detectors)}; {len(tiles)} tiles")
if len(detectors) != 1:
    raise SystemExit("the predictions do not fall on one detector")
(camera, ccd), = detectors
json.dump(dict(sector=args.sector, jd=jd, camera=camera, ccd=ccd, tiles=sorted(tiles), off_detector=off, positions=rows), open(args.out, "w"), indent=1)

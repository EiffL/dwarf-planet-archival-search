"""Orbit of the object from the Pan-STARRS1 catalogue positions, the ZTF window stacks and the TESS stacks,
fitted with layup (n-body integration with ASSIST).  Run `layup bootstrap` once to download its ephemeris files.

    python src/fit_orbit.py --ps1 ps1_detections.csv --ztf ztf_detections.csv --tess tess_orbit.json --out orbit.json

Weights: PS1, the catalogue error with 0.08 arcsec added in quadrature and a floor of 0.12; ZTF, 1.2 arcsec at
S/N 5, scaling inversely with S/N; TESS, 6 arcsec, with the spacecraft's position given explicitly.
The output holds the fit as layup returns it (barycentric state and covariance), osculating elements
(heliocentric at two epochs, barycentric at one), and the residual of every position.
"""
import argparse
import json

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from layup.convert import convert
from layup.orbitfit import orbitfit
from layup.propagate import propagate
from layup.utilities.cache_location import default_cache_dir

from shiftstack import ephem, geom

HELIOCENTRIC_EPOCHS = (2457000.5, 2461200.5)  # JD TDB: the epoch used on the night of the search, and that of the MPC's orbit
BARYCENTRIC_EPOCH = 2460000.5                 # JD TDB: that of the barycentric elements of Han et al. (arXiv:2611.18452)
NAMES = ("a", "e", "inc", "node", "argPeri", "ma")


def elements(fit, epoch, frame, cache):
    """Osculating elements (au, deg; ecliptic J2000) of the fitted orbit at a JD TDB; frame is KEP (heliocentric) or BKEP."""
    kep = convert(propagate(fit, epoch - 2400000.5, cache), frame, cache_dir=cache, primary_id_column_name="provID")
    el = {name: round(float(kep[name][0]), 6) for name in NAMES}
    el.update({"sigma_" + name: round(float(np.sqrt(kep[f"cov_{k}_{k}"][0])), 6) for k, name in enumerate(NAMES)})
    el["q"], el["Q"] = round(el["a"] * (1 - el["e"]), 5), round(el["a"] * (1 + el["e"]), 5)
    return el


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ps1", required=True)
    ap.add_argument("--ztf", required=True)
    ap.add_argument("--tess", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    iso = lambda t: t.utc.isot + "Z"
    rows = []
    for r in pd.read_csv(args.ps1).itertuples():                     # catalogue obsTime is mid-exposure, TAI
        rows.append(dict(src="PS1", stn="F51", obsTime=iso(Time(r.obsTime, format="mjd", scale="tai")), ra=r.ra, dec=r.dec,
                         rmsRA=max(0.12, np.hypot(r.raErr, 0.08))))
    for z in pd.read_csv(args.ztf).itertuples():
        rows.append(dict(src="ZTF", stn="I41", obsTime=iso(Time(z.jd_utc, format="jd", scale="utc")), ra=z.ra, dec=z.dec,
                         rmsRA=1.2 * 5.0 / max(z.snr, 3.8)))
    for e in json.load(open(args.tess))["epochs"]:                   # TESS: geocentric position of the spacecraft, au
        t = Time(e["jd"], format="jd", scale="tdb")
        g = np.array([e["obs_x"], e["obs_y"], e["obs_z"]]) - get_body_barycentric("earth", t).xyz.to_value("au")
        rows.append(dict(src="TESS", stn="C57", obsTime=iso(t), ra=e["ra"], dec=e["dec"], rmsRA=6.0, sys="ICRF_AU", ctr=399,
                         pos1=g[0], pos2=g[1], pos3=g[2]))
    obs = pd.DataFrame(rows)
    obs["rmsDec"] = obs.rmsRA
    obs["sys"] = obs.sys.fillna("")
    obs["ctr"] = obs.ctr.fillna(0).astype(int)
    obs.insert(0, "provID", "2010 WD81")

    cache = str(default_cache_dir())
    rec = obs.drop(columns="src").to_records(index=False, column_dtypes={c: "U32" for c in ("provID", "stn", "obsTime", "sys")})
    fit = orbitfit(rec, cache, weight_data="supplied", num_workers=1)
    if not fit["converged"][0]:
        raise SystemExit("the orbit fit did not converge")

    # residuals as seen from each observer
    jd = Time(list(obs.obsTime.str.rstrip("Z")), format="isot", scale="utc").tdb.jd
    earth = get_body_barycentric("earth", Time(jd, format="jd", scale="tdb")).xyz.to_value("au").T
    site = np.array([geom.site_offset(t, s) if s in geom.SITES else np.zeros(3) for t, s in zip(jd, obs.stn)])
    a, de = ephem.layup_radec(fit, jd, earth + obs[["pos1", "pos2", "pos3"]].fillna(0).to_numpy() + site)
    obs["dRA"], obs["dDec"] = (a - obs.ra) * np.cos(np.radians(obs.dec)) * 3600, (de - obs.dec) * 3600

    heliocentric = {f"{epoch:.1f}": elements(fit, epoch, "KEP", cache) for epoch in HELIOCENTRIC_EPOCHS}
    barycentric = {f"{BARYCENTRIC_EPOCH:.1f}": elements(fit, BARYCENTRIC_EPOCH, "BKEP", cache)}
    out = dict(designation="2010 WD81", n_positions=len(obs), first=obs.obsTime.min(), last=obs.obsTime.max(),
               chi2=round(float(fit["csq"][0]), 2), dof=int(fit["ndof"][0]),
               rms_arcsec={s: dict(n=len(g), ra=round(float(np.sqrt(np.mean(g.dRA**2))), 3), dec=round(float(np.sqrt(np.mean(g.dDec**2))), 3))
                           for s, g in obs.groupby("src", sort=False)},
               elements_note="osculating, ecliptic J2000, in au and deg; keyed by epoch (JD TDB)",
               heliocentric_elements=heliocentric, barycentric_elements=barycentric,
               fit={k: (v.item() if hasattr(v, "item") else v) for k, v in pd.DataFrame(fit).iloc[0].items()},
               residuals=json.loads(obs[["src", "stn", "obsTime", "ra", "dec", "rmsRA", "dRA", "dDec"]].round(7).to_json(orient="records")))
    json.dump(out, open(args.out, "w"), indent=1)

    print(f"{len(obs)} positions, {out['first'][:10]} to {out['last'][:10]}; chi2 = {out['chi2']:.1f} for {out['dof']} degrees of freedom")
    for s, r in out["rms_arcsec"].items():
        print(f"  {s:4s} n={r['n']:2d}  rms RA {r['ra']:.3f}\"  Dec {r['dec']:.3f}\"")
    for frame, table in (("heliocentric", heliocentric), ("barycentric", barycentric)):
        for epoch, el in table.items():
            print(f"{frame} osculating elements at JD {epoch} (ecliptic J2000):")
            for name in NAMES:
                print(f"  {name:8s} = {el[name]:.5f} +- {el['sigma_' + name]:.5f}")
            print(f"  q        = {el['q']:.5f}")

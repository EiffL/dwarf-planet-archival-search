"""Blind shift-and-stack search of a TESS cube: search every tile, cluster the peaks, refine each cluster,
and match it against the catalogued distant objects.

    python src/search_tess.py --cube CUBE.fits --known Distant.txt [--region prediction.json] [--min-z 6.8] [--max-h 4.5]
        --template-lag ... --cotrending ... --stack-kernel ... --significance ... --motion-grid ... --out detections.csv

With --region, only the tiles a prediction lists are searched.  Every cluster of peaks with search z >= --min-z
is refined and matched against the catalogue.  With --max-h, as in a blind search for bright objects, the
table keeps the clusters that are a catalogued object and those that are a candidate: no catalogued match,
past the cuts of shiftstack/cuts.py, and brighter than that absolute magnitude even at the nearest distance
their motion allows.  Without it every cluster is kept.  One row per cluster kept, strongest first:

  x, y, pass, z, n_peaks     the strongest peak of the cluster (cube pixels, distance pass, search z) and its size
  x_ref, y_ref, ra, dec, jd  refined position at the middle of the sector (pixels; deg, ICRS; JD TDB)
  z_ref, snr_formal, scale   refined significance, the formal S/N it comes from, and the scatter of that formal S/N
                             among control tracks (the same path at other positions; 1 if the formal noise were right)
  flux                       e-/s
  z_half*, z_third*, z_orbit*   z_ref from halves and thirds of the sector, and from either side of its largest gap
  compact                    statistic 4-6 px off the peak relative to the peak (point sources score low)
  gamma, om_e, om_n          refined path: 1 / distance (1/au) and angular velocity (rad/day, east and north)
  rate_e, rate_n             apparent linear sky rate (arcsec/day)
  rdot_e, rdot_n             mean velocity of the spacecraft across the line of sight (au/day)
  d_min, d_circ, d_max       distances (au) at which that rate is a bound prograde orbit, and a circular one
  V_est, H_est, H_faintest   magnitude from the flux, tied to the catalogued objects recovered in this table;
                             absolute magnitude at d_circ and at d_min
  known, known_sep, known_V  catalogued object within 12 px, its separation (px) and predicted V
  obs_x, obs_y, obs_z        barycentric position of the spacecraft at jd (au, ICRF)
"""
import argparse
import json
import multiprocessing as mp
import time
import warnings

import numpy as np
import pandas as pd

from shiftstack import cuts, known, pipeline, vet
from shiftstack.cube import Cube

warnings.simplefilter("ignore")
K_GAUSS = 0.01720209895
ARCSEC = 206265.0


def kinematics(G, r):
    """Sky rate of a refined detection and the distances at which it is a bound prograde orbit."""
    g = G.tile(r["x_ref"], r["y_ref"])
    dt = G.t - g["t0"]
    A = np.c_[np.ones_like(dt), dt]
    rdot = np.array([np.linalg.lstsq(A, g[k], rcond=None)[0][1] for k in ("dRe", "dRn")])
    rate = np.array([r["om_e_ref"], r["om_n_ref"]]) - r["gamma_ref"] * rdot           # rad/day; what the stack measures
    out = dict(rate_e=rate[0] * ARCSEC, rate_n=rate[1] * ARCSEC, rdot_e=rdot[0], rdot_n=rdot[1])
    d = np.linspace(15, 400, 4000)
    om_e, om_n = rate[0] + rdot[0] / d, rate[1] + rdot[1] / d                          # angular velocity if at distance d
    om = np.hypot(om_e, om_n)
    ratio = om * d / (K_GAUSS * np.sqrt(2 / d))                                        # transverse speed / escape speed
    prograde = (om_e * g["prograde"]["dir"][0] + om_n * g["prograde"]["dir"][1]) > 0
    ok = np.where((ratio <= 1.0) & prograde)[0]
    if len(ok):
        out.update(d_min=d[ok[0]], d_circ=d[ok[np.argmin(np.abs(ratio[ok] - np.sqrt(0.5)))]], d_max=d[ok[-1]])
    return out


def _refine(cand):
    return vet.refine(_frames, _cube.t, _G, cand)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cube", required=True)
    ap.add_argument("--known", required=True)
    ap.add_argument("--region")
    ap.add_argument("--min-z", type=float, default=6.8)
    ap.add_argument("--max-h", type=float)
    ap.add_argument("--out", required=True)
    pipeline.Options.add_arguments(ap)
    args = ap.parse_args()
    opts = pipeline.Options.from_args(args)
    log = lambda m: print(time.strftime("%H:%M:%S"), m, flush=True)

    _cube = Cube(args.cube)
    tiles = None
    if args.region:
        region = json.load(open(args.region))
        if (region["sector"], region["camera"], region["ccd"]) != (_cube.sector, _cube.camera, _cube.ccd):
            raise SystemExit(f"{args.region} is for another detector than {args.cube}")
        tiles = [tuple(t) for t in region["tiles"]]
    peaks, _G = pipeline.run_ccd(_cube, opts, tiles=tiles, log=log)
    clusters = vet.cluster(peaks[peaks.z >= 5.5], radius=25.0)
    strong = clusters[clusters.z >= args.min_z]
    log(f"{len(peaks)} peaks, {len(clusters)} clusters, {len(strong)} with z >= {args.min_z}")

    _frames = _cube.frames()
    with mp.get_context("fork").Pool(6) as pool:
        refined = pool.map(_refine, [c.to_dict() for _, c in strong.iterrows()], chunksize=1)
    jd = 2457000.0 + _G.t0
    obs = _G.obs[_G.i0]
    catalogue = known.in_field(known.load_distant(args.known), jd, obs, _G.wcs, vmax=23.0, margin=20)
    rows = []
    for (_, c), r in zip(strong.iterrows(), refined):
        row = dict(sector=_cube.sector, camera=_cube.camera, ccd=_cube.ccd, x=int(c.x), y=int(c.y), z=c.z, n_peaks=int(c.nmember),
                   x_ref=r["x_ref"], y_ref=r["y_ref"], ra=r["ra_ref"], dec=r["dec_ref"], jd=jd,
                   z_ref=r["z_ref"], snr_formal=r["snr_ref"], scale=r["scale_ref"], flux=r["flux_ref"],
                   z_half1=r["z_h1"], z_half2=r["z_h2"], z_third1=r["z_q1"], z_third2=r["z_q2"], z_third3=r["z_q3"],
                   z_orbit1=r["z_orb1"], z_orbit2=r["z_orb2"], compact=r["compact"],
                   gamma=r["gamma_ref"], om_e=r["om_e_ref"], om_n=r["om_n_ref"], **kinematics(_G, r))
        row["pass"] = c.pname
        if len(catalogue):
            sep = np.hypot(catalogue.x - c.x, catalogue.y - c.y)
            j = sep.idxmin()
            if sep[j] < 12:
                row.update(known=catalogue.name[j], known_sep=float(sep[j]), known_V=float(catalogue.V[j]))
        row.update(obs_x=obs[0], obs_y=obs[1], obs_z=obs[2])
        rows.append(row)
    cols = ["sector", "camera", "ccd", "x", "y", "pass", "z", "n_peaks", "x_ref", "y_ref", "ra", "dec", "jd", "z_ref", "snr_formal",
            "scale", "flux", "z_half1", "z_half2", "z_third1", "z_third2", "z_third3", "z_orbit1", "z_orbit2", "compact",
            "gamma", "om_e", "om_n", "rate_e", "rate_n", "rdot_e", "rdot_n", "d_min", "d_circ", "d_max",
            "V_est", "H_est", "H_faintest", "known", "known_sep", "known_V", "obs_x", "obs_y", "obs_z"]
    out = pd.DataFrame(rows, columns=cols)
    # TESS magnitudes: zero point from the catalogued objects recovered here, V = zp - 2.5 log10(flux)
    anchors = out[out.known.notna() & (out.flux > 0)]
    if len(anchors):
        zp = float(np.median(anchors.known_V + 2.5 * np.log10(anchors.flux)))
        out["V_est"] = zp - 2.5 * np.log10(out.flux.clip(lower=1e-3))
        out["H_est"] = out.V_est - 5 * np.log10(out.d_circ * (out.d_circ - 1))
        out["H_faintest"] = out.V_est - 5 * np.log10(out.d_min * (out.d_min - 1))
        log(f"magnitude zero point {zp:.2f} from {len(anchors)} catalogued object(s)")
    if args.max_h is not None:
        out = out[out.known.notna() | out.index.isin(cuts.candidates(out, args.max_h).index)].reset_index(drop=True)
        log(f"kept: {int(out.known.notna().sum())} catalogued, {int(out.known.isna().sum())} candidate(s) brighter than H = {args.max_h}")
    out.to_csv(args.out, index=False, float_format="%.10g")
    print(out[["x", "y", "pass", "z", "z_ref", "z_third1", "z_third2", "z_third3", "compact", "flux", "d_min", "d_max", "H_est", "known"]]
          .round(2).to_string())

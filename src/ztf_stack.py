"""Find the object in stacks of ZTF difference-image cutouts over short time windows.

    python src/ztf_stack.py --cutouts ztf_cutouts.fits --orbit tess_orbit.json --window 40 --box 14 --threshold 5.0 --out detections.csv

The object is too faint for single ZTF exposures.  Every stamp is re-centred on the orbit's prediction and the
stamps of each window of --window days are averaged with weights from their depth.  A window gives a detection
if the highest peak of the box of +-(--box) arcsec around the prediction reaches --threshold and lies at least
2 arcsec inside the box, where its centroid can be taken: within 12 arcsec of the prediction on each axis for a
box of 14, and within 3 for a box of 5.  One row per detection: mean time (JD UTC), position (deg), peak S/N,
number of exposures, and the offset of the peak from the orbit (arcsec).
"""
import argparse
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import binary_dilation, gaussian_filter

from shiftstack.ephem import FitOrbit

warnings.simplefilter("ignore")
FILTER_WEIGHT = {"zr": 1.0, "zi": 1.0, "zg": 0.45}

ap = argparse.ArgumentParser()
ap.add_argument("--cutouts", required=True)
ap.add_argument("--orbit", required=True)
ap.add_argument("--window", type=float, required=True)
ap.add_argument("--box", type=int, required=True)
ap.add_argument("--threshold", type=float, required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
orb, win, box, thr = FitOrbit.from_json(args.orbit), args.window, args.box, args.threshold
stamps = fits.getdata(args.cutouts, 0).astype(float)
meta = Table.read(args.cutouts, hdu="EXPOSURES", character_as_bytes=False).to_pandas()

Z, keep = [], []
# Each stamp becomes a smoothed S/N image with bad pixels masked.  A pixel beyond 3.5 sigma in a single exposure
# counts as bad, which removes what stars leave behind and also the object where it is that bright.
for i, st in enumerate(stamps):
    st = st - np.nanmedian(st)
    sp = 1.4826 * np.nanmedian(np.abs(st))
    bad = binary_dilation(~np.isfinite(st) | (np.abs(st) > 3.5 * sp), iterations=2)
    if bad.mean() > 0.25:
        continue
    sm = gaussian_filter(np.where(bad, 0.0, st), 0.9)
    s = 1.4826 * np.median(np.abs(sm[~bad] - np.median(sm[~bad])))
    if not np.isfinite(s) or s <= 0:
        continue
    zz = np.clip(sm / s, -4, 4)
    zz[bad] = 0
    Z.append(zz)
    keep.append(i)
Z, meta = np.array(Z), meta.iloc[keep].reset_index(drop=True)
JD = meta.JD.values
W = meta.FILTER.map(FILTER_WEIGHT).values * 10**(0.4 * (meta.MAGLIMIT.values - 20.7))
H = Z.shape[1] // 2

# re-centre every stamp on this orbit (a whole-arcsecond shift is enough at 2 arcsec seeing)
ra, dec, _ = orb.radec(JD + 69.184 / 86400)
dE = np.rint((ra - meta.RA.values) * np.cos(np.radians(meta.DEC.values)) * 3600).astype(int)
dN = np.rint((dec - meta.DEC.values) * 3600).astype(int)
ok = (np.abs(dE) < H - box - 3) & (np.abs(dN) < H - box - 3)
print(f"{len(Z)} stamps; {ok.sum()} within reach of the orbit; orbit against stamp centres: rms {np.sqrt(np.mean(dE[ok]**2 + dN[ok]**2)):.1f} arcsec")
C = np.array([Z[i][H + dN[i] - box:H + dN[i] + box + 1, H + dE[i] - box:H + dE[i] + box + 1] for i in np.where(ok)[0]])
JD, W = JD[ok], W[ok]

edges = np.arange(JD.min() - 1, JD.max() + win, win)
rows = []
print("  mid JD     n   peak   dE     dN    (peak against the orbit, arcsec)")
for a, b in zip(edges[:-1], edges[1:]):
    m = (JD >= a) & (JD < b)
    if m.sum() < 6:
        continue
    T = (W[m][:, None, None] * C[m]).sum(axis=0) / np.sqrt((W[m]**2).sum())
    py, px = np.unravel_index(np.argmax(T), T.shape)
    detected = T[py, px] >= thr and 2 <= px < 2 * box - 1 and 2 <= py < 2 * box - 1
    if detected:
        sub = np.clip(T[py - 2:py + 3, px - 2:px + 3], 0, None)
        gy, gx = np.mgrid[-2:3, -2:3]
        cx, cy = px + (sub * gx).sum() / sub.sum() - box, py + (sub * gy).sum() / sub.sum() - box
        tm = (W[m] * JD[m]).sum() / W[m].sum()
        r0, d0, _ = orb.radec(tm + 69.184 / 86400)
        rows.append(dict(jd_utc=tm, ra=r0[0] + cx / 3600 / np.cos(np.radians(d0[0])), dec=d0[0] + cy / 3600, snr=T[py, px],
                         n=int(m.sum()), dE=cx, dN=cy))
    print(f"  {0.5 * (a + b):.0f}  {m.sum():3d}  {T[py, px]:5.2f}  {px - box:+5.1f}  {py - box:+5.1f} {'*' if detected else ''}")
pd.DataFrame(rows, columns=["jd_utc", "ra", "dec", "snr", "n", "dE", "dN"]).to_csv(args.out, index=False, float_format="%.10g")
print(len(rows), "window detections at or above", thr)

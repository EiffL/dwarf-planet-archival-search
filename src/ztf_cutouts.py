"""Download a ZTF difference-image cutout at the predicted position for every usable exposure.

    python src/ztf_cutouts.py --exposures ztf_exposures.csv --out ztf_cutouts.fits

Each cutout is resampled onto a north-up 1 arcsec/px grid of 91 x 91 pixels centred on the prediction, and
scaled to a zero point of 25.  The output holds the stamps (HDU 0, [n, 91, 91]) and one row per stamp (HDU 1).
Exposures with no difference image at IRSA, with an image that does not reach the position, or with more
than half the stamp missing, are left out and counted.
"""
import argparse
import io
import time
import warnings

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

warnings.simplefilter("ignore")
HALF = 45                                                     # stamp half-size (arcsec = pixels)
URL = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"

ap = argparse.ArgumentParser()
ap.add_argument("--exposures", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
df = pd.read_csv(args.exposures)
df = df[(df.maglimit > 20.2) & (df.seeing < 3.2) & (df.infobits == 0)].reset_index(drop=True)
print(len(df), "usable exposures")
yy, xx = np.mgrid[-HALF:HALF + 1, -HALF:HALF + 1].astype(float)


def stamp(i):
    """The stamp of exposure i, or the reason it has none."""
    r = df.iloc[i]
    ffd = str(int(r.filefracday))
    url = (f"{URL}/{ffd[:4]}/{ffd[4:8]}/{ffd[8:]}/ztf_{ffd}_{int(r.field):06d}_{r.filtercode}_c{int(r.ccdid):02d}_o_q{int(r.qid)}"
           "_scimrefdiffimg.fits.fz")
    for attempt in range(20):                                 # the archive has outages: wait up to 75 minutes in all
        try:
            q = requests.get(url, params={"center": f"{r.pra:.6f},{r.pdec:.6f}", "size": "150arcsec", "gzip": "false"}, timeout=120)
        except requests.RequestException as error:
            last = repr(error)
        else:
            if q.status_code == 200 and q.content.startswith(b"SIMPLE"):
                break
            if q.status_code == 404:
                return "no difference image"
            if q.status_code == 500 and "Cutout does not overlap image" in q.text:
                return "image does not reach the position"
            last = f"HTTP {q.status_code}, no image"
        print(f"IRSA: {last}; waiting", flush=True)
        time.sleep(min(5 * 2**attempt, 300))
    else:
        raise RuntimeError(f"download failed ({last}): {url}")
    with fits.open(io.BytesIO(q.content)) as h:
        hdu = [x for x in h if x.data is not None][0]
        img, w, zp = hdu.data.astype(float), WCS(hdu.header), hdu.header.get("MAGZP", np.nan)
    cd = np.cos(np.radians(r.pdec))
    px, py = w.all_world2pix(r.pra + xx / 3600 / cd, r.pdec + yy / 3600, 0)      # stamp x = east offset, y = north offset
    st = map_coordinates(np.nan_to_num(img), [py, px], order=1, cval=np.nan)
    if not np.isfinite(zp):
        return "no zero point"
    if np.isnan(st).mean() > 0.5:
        return "stamp more than half empty"
    return (st * 10**(-0.4 * (zp - 25.0))).astype(np.float32)


stamps = []
for i in range(len(df)):                                      # one request at a time: the archive limits the rate
    stamps.append(stamp(i))
    if (i + 1) % 100 == 0:
        print(i + 1, "of", len(df), flush=True)
keep = [i for i, s in enumerate(stamps) if not isinstance(s, str)]
rows = df.iloc[keep]
table = Table(dict(JD=rows.obsjd.values, FILTER=np.array(rows.filtercode.tolist(), dtype="U2"), MAGLIMIT=rows.maglimit.values, SEEING=rows.seeing.values,
                   RA=rows.pra.values, DEC=rows.pdec.values, FILEFRACDAY=rows.filefracday.values, FIELD=rows.field.values,
                   CCDID=rows.ccdid.values, QID=rows.qid.values))
fits.HDUList([fits.PrimaryHDU(np.stack([stamps[i] for i in keep])), fits.BinTableHDU(table, name="EXPOSURES")]).writeto(args.out, overwrite=True)
print(len(keep), "cutouts")
for reason, n in pd.Series([s for s in stamps if isinstance(s, str)], dtype=str).value_counts().items():
    print(f"left out: {n} ({reason})")

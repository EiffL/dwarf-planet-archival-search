"""Find the object among the single-exposure detections of Pan-STARRS1 DR2 (2009-2015).

    python src/ps1_detections.py --orbit tess_ztf_orbit.json --ztf ztf_detections.csv --out ps1_detections.csv

The catalogue is queried at MAST around the predicted position in 10-day steps.  The prediction reaches four to
nine years back from the first ZTF stack and is uncertain by a few arcsec, so the match takes two steps.
Candidates are the detections within GATE of the prediction whose catalogue object has at most MAX_DETECTIONS
detections among those retrieved.  The catalogue joins detections at one place into an object; a moving object
leaves at most a night's pair at one place, and a source seen there in more exposures is left out.  The orbit
is then refitted to the TESS, ZTF and candidate positions together, and the candidates within MATCH_RADIUS of
the refitted orbit are the object's: its detections agree on one orbit, and an unrelated detection does not.
The output is the catalogue's rows for those detections, with the offset from the prediction (dE, dN, sep in
arcsec), the distance from the refitted orbit (refit_sep), the AB magnitude and the S/N of the PSF flux.
"""
import argparse
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

from shiftstack.ephem import SIG_ZTF, FitOrbit, refit

URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv"
COLUMNS = "[objID,detectID,ra,dec,raErr,decErr,obsTime,filterID,psfFlux,psfFluxErr,psfQfPerfect,psfLikelihood,infoFlag,infoFlag2,infoFlag3,zp,expTime]"
JD_START, JD_END, CHUNK = 2454980.0, 2457100.0, 10.0          # May 2009 to March 2015
SEARCH_RADIUS = 0.12                                          # deg
GATE, MATCH_RADIUS = 5.0, 1.0                                 # arcsec
MAX_DETECTIONS = 2                                            # detections of the catalogue object
SIG_PS1 = 0.2                                                 # arcsec per axis, in the refit

ap = argparse.ArgumentParser()
ap.add_argument("--orbit", required=True)
ap.add_argument("--ztf", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
orb = FitOrbit.from_json(args.orbit)


def chunk(jd):
    ra, dec, _ = orb.radec(jd + CHUNK / 2)
    query = {"ra": ra[0], "dec": dec[0], "radius": SEARCH_RADIUS, "pagesize": 50000, "columns": COLUMNS,
             "obsTime.gte": jd - 2400000.5, "obsTime.lte": jd + CHUNK - 2400000.5}
    for attempt in range(10):                                 # wait up to 25 minutes in all for the archive
        try:
            r = requests.get(URL, params=query, timeout=300)
        except requests.RequestException as error:
            last = repr(error)
        else:
            if r.status_code == 200 and not r.text.strip():                           # no detection in this step
                return None
            if r.status_code == 200 and "detectID" in r.text.partition("\n")[0]:
                return pd.read_csv(io.StringIO(r.text))
            last = f"HTTP {r.status_code}, no table"
        print(f"MAST: {last}; waiting", flush=True)
        time.sleep(min(5 * 2**attempt, 300))
    raise RuntimeError(f"MAST query failed for JD {jd} ({last})")


with ThreadPoolExecutor(4) as ex:
    tables = [t for t in ex.map(chunk, np.arange(JD_START, JD_END, CHUNK)) if t is not None and len(t)]
d = pd.concat(tables).drop_duplicates("detectID").reset_index(drop=True)
jd = Time(d.obsTime.values, format="mjd", scale="tai").tdb.jd                           # obsTime: mid-exposure, TAI
ra, dec, _ = orb.radec(jd)
d["dE"] = (d.ra.values - ra) * np.cos(np.radians(dec)) * 3600
d["dN"] = (d.dec.values - dec) * 3600
d["sep"] = np.hypot(d.dE, d.dN)
d["mag"] = -2.5 * np.log10(np.clip(d.psfFlux, 1e-12, None) / 3631.0)
d["snr"] = d.psfFlux / d.psfFluxErr
d["nobj"] = d.groupby("objID").detectID.transform("size")
print(len(d), "detections in", d.obsTime.round(4).nunique(), "exposures, MJD", d.obsTime.min(), "to", d.obsTime.max())
c = d[(d.sep < GATE) & (d.nobj <= MAX_DETECTIONS)].sort_values("obsTime")

ztf = pd.read_csv(args.ztf)
sky = pd.DataFrame(dict(jd=np.r_[ztf.jd_utc + 69.184 / 86400, jd[c.index]], ra=np.r_[ztf.ra, c.ra], dec=np.r_[ztf.dec, c.dec],
                        sigma=np.r_[np.full(len(ztf), SIG_ZTF), np.full(len(c), SIG_PS1)]))
_, _, _, residual = refit(orb, json.load(open(args.orbit))["epochs"], sky)
c["refit_sep"] = np.hypot(*residual[len(ztf):].T)
m = c[c.refit_sep < MATCH_RADIUS]
m.to_csv(args.out, index=False)
print(len(c), "candidates;", len(m), "matched, on", np.floor(m.obsTime).nunique(), "nights; MJD", m.obsTime.min(), "to", m.obsTime.max())
print(c[["obsTime", "filterID", "ra", "dec", "dE", "dN", "refit_sep", "mag", "snr", "psfQfPerfect", "nobj"]].round(4).to_string(index=False))

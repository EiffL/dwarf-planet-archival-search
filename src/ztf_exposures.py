"""List the public ZTF science exposures that cover the orbit's predicted position (IRSA, 20-day chunks).

    python src/ztf_exposures.py --orbit tess_orbit.json --out ztf_exposures.csv

The output is IRSA's metadata table for those exposures, with the position predicted for the time of each
(pra, pdec) added.
"""
import argparse
import io
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

from shiftstack.ephem import FitOrbit

URL = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
JD_START, JD_END, CHUNK = 2458200.0, 2461000.0, 20.0          # March 2018 to November 2025

ap = argparse.ArgumentParser()
ap.add_argument("--orbit", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
orb = FitOrbit.from_json(args.orbit)
starts = np.arange(JD_START, JD_END, CHUNK)
centres = [orb.radec(jd + CHUNK / 2) for jd in starts]


def chunk(k):
    ra, dec, _ = centres[k]
    query = {"POS": f"{ra[0]:.5f},{dec[0]:.5f}", "ct": "csv", "WHERE": f"obsjd>{starts[k]} AND obsjd<{starts[k] + CHUNK}"}
    for attempt in range(20):                                 # the archive has outages: wait up to 75 minutes in all
        try:
            r = requests.get(URL, params=query, timeout=300)
        except requests.RequestException as error:
            last = repr(error)
        else:
            if r.status_code == 200 and "obsjd" in r.text.partition("\n")[0]:        # in an outage, 200 can carry an error document
                return pd.read_csv(io.StringIO(r.text))
            last = f"HTTP {r.status_code}, no table"
        print(f"IRSA: {last}; waiting", flush=True)
        time.sleep(min(5 * 2**attempt, 300))
    raise RuntimeError(f"IRSA query failed for JD {starts[k]} ({last})")


with ThreadPoolExecutor(2) as ex:
    tables = [t for t in ex.map(chunk, range(len(starts))) if len(t)]
df = pd.concat(tables).drop_duplicates(["filefracday", "field", "ccdid", "qid"]).sort_values(["obsjd", "field", "ccdid", "qid"])
df["pra"], df["pdec"], _ = orb.radec(df.obsjd.values + 69.184 / 86400)
# each chunk was queried at one position; keep the exposures whose footprint holds the position predicted for their own time
east = lambda ra: (ra - df.ra) * np.cos(np.radians(df.dec))
corners = [(east(df[f"ra{k}"]), df[f"dec{k}"] - df.dec) for k in (1, 2, 3, 4)]
px, py = east(df.pra), df.pdec - df.dec
side = [(bx - ax) * (py - ay) - (by - ay) * (px - ax) for (ax, ay), (bx, by) in zip(corners, corners[1:] + corners[:1])]
inside = np.all(np.array(side) > 0, axis=0) | np.all(np.array(side) < 0, axis=0)
print(len(df), "exposures listed;", int(inside.sum()), "cover the predicted position")
df = df[inside]
df.to_csv(args.out, index=False)
print(len(df), "exposures; JD", df.obsjd.min(), "to", df.obsjd.max())
print(df.groupby("filtercode").agg(n=("obsjd", "size"), maglimit=("maglimit", "median"), seeing=("seeing", "median")))

"""The candidate to follow up from a blind search: the one detection in its table that matches no catalogued object.

    python src/select_candidate.py --detections s19_detections.csv --out candidate.json

The table of a blind search (search_tess.py --max-h) holds the catalogued objects it recovered and the
detections that pass the cuts and the limit on absolute magnitude.  This step takes the one that is not
catalogued and writes it as the first epoch of a track, for the steps that follow it to later sectors.
"""
import argparse
import json

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--detections", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

d = pd.read_csv(args.detections)
new = d[d.known.isna()]
print(f"{len(d)} detections; {int(d.known.notna().sum())} catalogued; {len(new)} not")
if len(new) != 1:
    raise SystemExit("expected exactly one candidate to follow up")
c = new.iloc[0]
epoch = {k: (v.item() if hasattr(v, "item") else v) for k, v in c.items() if pd.notna(v)}
epoch["detection"] = int(new.index[0]) + 1                 # its place in the table of detections, counted from 1
json.dump(dict(epochs=[epoch]), open(args.out, "w"), indent=1)
print(f"candidate: detection {epoch['detection']}, RA {c.ra:.4f} Dec {c.dec:+.4f}, z = {c.z_ref:.1f}, {c.d_min:.0f}-{c.d_max:.0f} au, "
      f"V ~ {c.V_est:.1f}, H ~ {c.H_est:.1f} (H < {c.H_faintest:.1f})")

"""Compare the fitted orbit with the positions the Minor Planet Center has published for 2010 WD81.

    python src/identify.py --orbit orbit.json --observations data/mpc/2010_WD81_EX162.obs80 --out identification.csv

For every MPC observation in the OBS80 file, the fitted orbit's position is computed for that
time and observer.  One row per observation: date (UTC), observatory code, published and predicted position
(deg), and predicted minus published (arcsec; dRA is times cos Dec).
"""
import argparse

import numpy as np
import pandas as pd
from astropy.coordinates import Angle
from astropy.time import Time
import astropy.units as u

from shiftstack import ephem, geom

KM_PER_AU = 149597870.7
PACKED = "K10W81D"

ap = argparse.ArgumentParser()
ap.add_argument("--orbit", required=True)
ap.add_argument("--observations", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

rows, spacecraft = [], {}
for line in open(args.observations):
    if line[5:12] != PACKED or len(line.rstrip("\n")) < 80:
        continue
    y, m, day = line[15:32].split()
    date = Time(f"{y}-{m}-{int(float(day)):02d}", scale="utc") + (float(day) % 1) * u.day
    if line[14] == "s":                                               # second line of a satellite observation: its position
        if line[32] != "1":
            raise SystemExit("expected the spacecraft position in km")
        spacecraft[line[15:32]] = np.array([float(line[a:b].replace(" ", "")) for a, b in ((34, 45), (46, 57), (58, 69))]) / KM_PER_AU
    else:
        rows.append(dict(key=line[15:32], date_utc=date.isot, station=line[77:80], time=date,
                         ra=Angle(line[32:44], unit=u.hourangle).deg, dec=Angle(line[44:56], unit=u.deg).deg))
fit = ephem.layup_fit(args.orbit)
out = []
for r in rows:
    jd = r["time"].tdb.jd
    offset = spacecraft[r["key"]] if r["station"] == "C57" else geom.site_offset(jd, r["station"])
    ra, dec = ephem.layup_radec(fit, jd, geom.earth_bary(jd) + offset)
    out.append(dict(date_utc=r["date_utc"], station=r["station"], ra=r["ra"], dec=r["dec"], ra_predicted=ra[0], dec_predicted=dec[0],
                    dRA=(ra[0] - r["ra"]) * np.cos(np.radians(r["dec"])) * 3600, dDec=(dec[0] - r["dec"]) * 3600))
out = pd.DataFrame(out)
out.round(dict(ra=7, dec=7, ra_predicted=7, dec_predicted=7, dRA=3, dDec=3)).to_csv(args.out, index=False)
for station, g in out.groupby("station", sort=False):
    print(f"{station}: {len(g)} positions, rms RA {np.sqrt(np.mean(g.dRA**2)):.2f}\"  Dec {np.sqrt(np.mean(g.dDec**2)):.2f}\"; "
          f"largest {np.hypot(g.dRA, g.dDec).max():.2f}\"")

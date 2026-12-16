"""Figure: the object in each of the single Pan-STARRS1 exposures it was found in.

    python src/plot_ps1_cutouts.py --ps1 ps1_detections.csv --orbit orbit.json --out ps1_cutouts.png

One panel per detection, in order of time.  A panel is 20 arcsec of the exposure, north up and east left,
centred on the position the fitted orbit gives for the middle of that exposure, so a source at the centre
of every panel is one that follows the orbit.  The images are the single exposures ("warps") of
Pan-STARRS1 DR2, cut out by the image server at STScI.  For display each is smoothed with a Gaussian of
SMOOTH pixels and shown from 2 sigma below its sky level to 7 sigma above, sigma being the scatter of the
smoothed sky.  The last EDGE pixels along the edge of a detector's data are shown as having none.
"""
import argparse
import io
import time
from concurrent.futures import ThreadPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import binary_erosion, gaussian_filter

from shiftstack import ephem, geom

SERVER = "https://ps1images.stsci.edu/cgi-bin/"
SIZE, SCALE = 80, 0.25                                        # pixels across a panel, arcsec per pixel
SAME_EXPOSURE = 2e-3                                          # days between the catalogue's time and an image's
SMOOTH = 1.0                                                  # pixels: Gaussian sigma of the smoothing for display
EDGE = 1                                                      # pixels left out along the edge of an exposure's data
COLUMNS = 5
INK, INK_SECONDARY, AXIS, MARK, NO_DATA = "#191919", "#666666", "#c2c2c2", "#1b64be", "#dbe6f4"


def get(page, **query):
    for attempt in range(8):                                  # wait up to ten minutes in all for the server
        try:
            r = requests.get(SERVER + page, params=query, timeout=180)
        except requests.RequestException as error:
            last = repr(error)
        else:
            if r.status_code == 200 and r.content:
                return r.content
            last = f"HTTP {r.status_code}"
        print(f"image server: {last}; waiting", flush=True)
        time.sleep(min(5 * 2**attempt, 150))
    raise SystemExit(f"the image server did not answer: {last}")


def exposure(d):
    """The exposure of detection d around the orbit's position.  The sky is divided into overlapping cells and an
    exposure has an image in each cell it touches; the one with the most of the panel in it is taken."""
    listed = pd.read_csv(io.BytesIO(get("ps1filenames.py", ra=d.ra_orbit, dec=d.dec_orbit, filters=d.band, type="warp")), sep=" ")
    listed = listed[np.abs(listed.mjd.astype(float) - d.obsTime) < SAME_EXPOSURE]
    best = None
    for name in listed.filename:
        image = fits.getdata(io.BytesIO(get("fitscut.cgi", ra=d.ra_orbit, dec=d.dec_orbit, size=SIZE, format="fits", red=name))).astype(float)
        if image.shape == (SIZE, SIZE) and (best is None or np.isfinite(image).sum() > np.isfinite(best).sum()):
            best = image
    return best


def smoothed(image):
    """The image smoothed over its pixels that have data; a pixel without data stays without.  The pixels along
    the edge of a detector's data are not reliable and are left out as well."""
    has = binary_erosion(np.isfinite(image), iterations=EDGE, border_value=1)
    weight = gaussian_filter(has.astype(float), SMOOTH)
    return np.where(has, gaussian_filter(np.where(has, image, 0.0), SMOOTH) / np.maximum(weight, 1e-6), np.nan)


ap = argparse.ArgumentParser()
ap.add_argument("--ps1", required=True)
ap.add_argument("--orbit", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

det = pd.read_csv(args.ps1).sort_values("obsTime").reset_index(drop=True)
det["band"] = [" grizy"[f] for f in det.filterID]
when = Time(det.obsTime.values, format="mjd", scale="tai")                             # the catalogue's time is mid-exposure, TAI
fit = ephem.layup_fit(args.orbit)
position = [ephem.layup_radec(fit, jd, geom.earth_bary(jd) + geom.site_offset(jd, "F51")) for jd in when.tdb.jd]
det["ra_orbit"], det["dec_orbit"] = [p[0][0] for p in position], [p[1][0] for p in position]
det["dE"] = (det.ra - det.ra_orbit) * np.cos(np.radians(det.dec_orbit)) * 3600         # catalogue position from the orbit's, arcsec
det["dN"] = (det.dec - det.dec_orbit) * 3600
with ThreadPoolExecutor(5) as pool:
    images = list(pool.map(exposure, det.itertuples()))

plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": INK, "axes.edgecolor": AXIS})
grey = plt.get_cmap("gray_r").with_extremes(bad=NO_DATA)
rows = -(-len(det) // COLUMNS)
fig, axes = plt.subplots(rows, COLUMNS, figsize=(2.05 * COLUMNS, 2.38 * rows + 0.68), squeeze=False)
half = SIZE * SCALE / 2
for ax, d, image, t in zip(axes.flat, det.itertuples(), images, when.utc):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"{t.strftime('%Y %b')} {t.datetime.day}, {t.strftime('%H:%M')} UT", fontsize=9, color=INK, loc="left", pad=15)
    ax.text(0, 1.03, f"{d.band} band, mag {d.mag:.1f}", transform=ax.transAxes, fontsize=8, color=INK_SECONDARY)
    if image is None or not np.isfinite(image).any():
        ax.text(0.5, 0.5, "no image", transform=ax.transAxes, ha="center", va="center", color=INK_SECONDARY)
        print(f"{t.isot[:16]} {d.band}: no image")
        continue
    shown = smoothed(image)
    sky = np.nanmedian(shown)
    sigma = 1.4826 * np.nanmedian(np.abs(shown - sky))
    ax.imshow(shown, origin="lower", cmap=grey, vmin=sky - 2 * sigma, vmax=sky + 7 * sigma, extent=[half, -half, -half, half],
              interpolation="nearest")
    ax.plot([-1.6, -4.2], [0, 0], color=MARK, lw=1.1)                                  # two ticks beside the orbit's position
    ax.plot([0, 0], [1.6, 4.2], color=MARK, lw=1.1)
    print(f"{t.isot[:16]} {d.band}: catalogue detection {np.hypot(d.dE, d.dN):.2f}\" from the orbit's position, "
          f"{100 * np.isfinite(image).mean():.0f}% of the panel has data")
for ax in axes.flat[len(det):]:
    ax.axis("off")
fig.suptitle("Each panel is 20 arcsec of one Pan-STARRS1 exposure, north up, east left. The marks point at the position the fitted orbit gives.\n"
             "Pale blue is where the exposure has no data.", x=0.012, y=0.995, ha="left", va="top", fontsize=9, color=INK_SECONDARY, linespacing=1.5)
fig.subplots_adjust(left=0.012, right=0.988, bottom=0.01, top=1 - 0.80 / fig.get_figheight(), wspace=0.06, hspace=0.26)
fig.savefig(args.out, dpi=200, facecolor="white", metadata={"Software": None})

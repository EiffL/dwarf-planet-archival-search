"""Figure: the object in the stack of each TESS sector, taken along its own path.

    python src/plot_tess_stacks.py --track tess_orbit.json --cubes tess_s19.fits tess_s59.fits tess_s73.fits
        --template-lag ... --cotrending ... --stack-kernel ... --significance ... --motion-grid ... --out tess_stacks.png

One panel per epoch of the track.  A panel shows the significance of a point source at each position of a
25 x 25 pixel grid centred on the refined position, every position stacked along the object's refined path
through the sector.  The significance is the one the search reports: the formal S/N of the stack against
the same stack at control positions.
"""
import argparse
import json
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.time import Time
from matplotlib.colors import LinearSegmentedColormap

from shiftstack import pipeline, search, vet
from shiftstack.cube import Cube

warnings.simplefilter("ignore")
HALF = 12                                                     # px: half-size of a panel
INK, INK_SECONDARY, AXIS = "#191919", "#666666", "#c2c2c2"
RAMP = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])


def significance_map(cube, opts, e):
    """Significance on the grid of positions around epoch e's refined position, along its refined path."""
    G = pipeline.Geometry(cube, opts)
    cfg = G.passes[e["pass"]]
    g = G.tile(e["x_ref"], e["y_ref"])
    path = search.path_pix(e["gamma"], e["om_e"], e["om_n"], cube.t - g["t0"], g["dRe"], g["dRn"], g["dRr"], g["J"])
    R = vet.Region(cube.frames(), cube.t, G, e["x_ref"], e["y_ref"], cfg["lo"], cfg["hi"], half=int(np.ceil(np.abs(path).max())) + 48)
    motion = (e["gamma"], e["om_e"], e["om_n"])
    control = R.controls(e["x_ref"], e["y_ref"], *motion)
    centre, scale = np.median(control), 1.4826 * np.median(np.abs(control - np.median(control)))
    offsets = np.arange(-HALF, HALF + 1)
    snr = np.array([[R.stat(e["x_ref"] + dx, e["y_ref"] + dy, *motion)[0] for dx in offsets] for dy in offsets])
    return (snr - centre) / scale


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--track", required=True)
    ap.add_argument("--cubes", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    pipeline.Options.add_arguments(ap)
    args = ap.parse_args()
    opts = pipeline.Options.from_args(args)
    cubes = {c.sector: c for c in map(Cube, args.cubes)}
    epochs = json.load(open(args.track))["epochs"]
    maps = [significance_map(cubes[e["sector"]], opts, e) for e in epochs]
    top = max(m.max() for m in maps)

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "text.color": INK, "axes.edgecolor": AXIS,
                         "axes.labelcolor": INK_SECONDARY, "xtick.color": INK_SECONDARY, "ytick.color": INK_SECONDARY})
    fig, axes = plt.subplots(1, len(maps), figsize=(3.0 * len(maps) + 0.9, 3.55), sharey=True, constrained_layout=True)
    for ax, e, m in zip(axes, epochs, maps):
        image = ax.imshow(m, origin="lower", cmap=RAMP, vmin=-3, vmax=top, extent=[-HALF - 0.5, HALF + 0.5, -HALF - 0.5, HALF + 0.5])
        date = Time(e["jd"], format="jd", scale="tdb").utc.strftime("%B %Y")
        ax.set_title(f"Sector {e['sector']}, {date}", fontsize=10, color=INK, loc="left", pad=16)
        ax.text(0, 1.02, f"significance {m[HALF, HALF]:.1f} at the centre", transform=ax.transAxes, fontsize=8.5, color=INK_SECONDARY)
        ax.set_xticks([-10, 0, 10])
        ax.set_yticks([-10, 0, 10])
        ax.tick_params(length=3, width=0.6)
        ax.set_xlabel("offset in x (pixels of 21 arcsec)")
        print(f"sector {e['sector']}: significance {m[HALF, HALF]:.2f} at the centre, {m.max():.2f} at most; "
              f"rms elsewhere {np.std(m[np.hypot(*np.mgrid[-HALF:HALF + 1, -HALF:HALF + 1]) > 5]):.2f}")
    axes[0].set_ylabel("offset in y (pixels)")
    bar = fig.colorbar(image, ax=axes, shrink=0.86, pad=0.02, aspect=22)
    bar.set_label("significance of a point source moving with the object")
    bar.outline.set_edgecolor(AXIS)
    bar.ax.tick_params(length=3, width=0.6)
    fig.savefig(args.out, dpi=200, facecolor="white", metadata={"Software": None})

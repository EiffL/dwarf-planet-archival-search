"""Blind shift-and-stack search of one TESS detector-sector, tile by tile.

  run_tile : padded tile -> difference imaging (lag set per distance pass) -> two-stage search
  run_ccd  : all tiles x passes in a process pool -> table of peaks

The options of the analysis's decisions about the search (astra.yaml) are passed in as `Options`.
"""
from __future__ import annotations

import multiprocessing as mp
import time
import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import geom, prep, search
from .cube import Cube

# The options this code implements, by decision.
IMPLEMENTED = {
    "template_lag": ("speed_scaled", "fixed"),
    "cotrending": ("none",),
    "stack_kernel": ("narrow", "wide"),
    "significance": ("empirical",),
    "motion_grid": ("bound_orbits",),
}
LO_PX, HI_PX = 1.0, 2.4            # speed_scaled: template from when the object was 1.0 to 2.4 px away
FIXED_LAG = (0.5, 1.25)            # fixed: template from 0.5 to 1.25 days before and after, in days
KERNEL_SIGMA = {"narrow": 0.55, "wide": 0.9}                    # px, 3 x 3 Gaussian
PASS_EDGES = [28.0, 34.0, 41.0, 50.0, 62.0, 80.0, 110.0, 160.0]  # au: seven distance passes
PASS_NSEG = [12, 10, 8, 8, 6, 6, 6]                              # time segments of the two-stage search
TILE = 256
CLAMP = 6.0                        # difference pixels are clamped at this many sigma
BG_BOX = 16                        # px: block size of the background removed from each difference frame


@dataclass(frozen=True)
class Options:
    template_lag: str
    cotrending: str
    stack_kernel: str
    significance: str
    motion_grid: str

    def __post_init__(self):
        for decision, options in IMPLEMENTED.items():
            if getattr(self, decision) not in options:
                raise ValueError(f"{decision}: option {getattr(self, decision)!r} is not implemented")

    @staticmethod
    def add_arguments(parser):
        for decision, options in IMPLEMENTED.items():
            parser.add_argument("--" + decision.replace("_", "-"), choices=options, required=True)

    @classmethod
    def from_args(cls, args):
        return cls(**{decision: getattr(args, decision) for decision in IMPLEMENTED})


def nominal_speed(d):
    """Apparent opposition speed (px/day) of a circular prograde orbit at heliocentric distance d (au)."""
    return 168.95 / (d - 1.0) - 168.95 / d**1.5


def make_passes(opts, speed_factor=1.0):
    """Pass table. Residual starlight is strongly correlated in time, so the template should come from as
    close in time as the object's motion allows: with `speed_scaled` the lag is set, pass by pass, by how
    long an object at that distance takes to move LO_PX..HI_PX pixels.  speed_factor is (apparent speed in
    this field) / (opposition speed): fields away from opposition move more slowly, so their lags stretch."""
    out = {}
    for j in range(len(PASS_EDGES) - 1):
        d0, d1 = PASS_EDGES[j], PASS_EDGES[j + 1]
        v = nominal_speed(np.sqrt(d0 * d1)) * speed_factor
        lo, hi = (LO_PX / v, HI_PX / v) if opts.template_lag == "speed_scaled" else FIXED_LAG
        out[f"P{j}"] = dict(d_min=d0, d_max=d1, lo=lo, hi=hi, nseg=PASS_NSEG[j], speed=v)
    return out


def tile_region(frames, x0, y0, T, P):
    """Padded region [bins, T+2P, T+2P]; pixels outside the detector are NaN."""
    N = T + 2 * P
    reg = np.full((frames.shape[0], N, N), np.nan, np.float32)
    ya, yb = max(0, y0 - P), min(2048, y0 + T + P)
    xa, xb = max(0, x0 - P), min(2048, x0 + T + P)
    reg[:, ya - (y0 - P):yb - (y0 - P), xa - (x0 - P):xb - (x0 - P)] = frames[:, ya:yb, xa:xb]
    return reg


class Geometry:
    """Per detector-sector geometry: mid-time WCS, spacecraft track and the pass table."""

    def __init__(self, cube, opts):
        self.opts = opts
        self.t = cube.t
        self.i0 = int(np.argmin(np.abs(self.t - 0.5 * (self.t.min() + self.t.max()))))
        self.t0 = float(self.t[self.i0])
        self.wcs = cube.wcs
        self.obs = cube.obs
        self.kernel = prep.gauss_kernel(KERNEL_SIGMA[opts.stack_kernel], 1)
        self.speed_factor = self._speed_factor()
        # fields within 8% of the opposition speed use the opposition table
        self.passes = make_passes(opts, 1.0 if abs(self.speed_factor - 1.0) <= 0.08 else self.speed_factor)

    def _speed_factor(self, d=45.0):
        """Apparent speed of a circular prograde orbit at heliocentric distance d at the detector centre,
        relative to nominal_speed(d) (the opposition value the pass table assumes)."""
        ra, dec, J = search.tile_jacobian(self.wcs, 1024.0, 1024.0)
        dRe, dRn, dRr = search.observer_offsets(self.obs, ra, dec, self.i0)
        e, n = geom.tangent_basis(ra, dec)
        nc = geom.unit(ra, dec)
        R = self.obs[self.i0]
        b = R @ nc
        rho = -b + np.sqrt(b * b - (R @ R - d * d))            # observer distance of a point at heliocentric d
        lam = geom.prograde_direction(nc)
        w = search.K_GAUSS / np.sqrt(d) / rho                   # rad/day, along increasing ecliptic longitude
        pp = search.path_pix(1.0 / rho, w * (lam @ e), w * (lam @ n), self.t - self.t0, dRe, dRn, dRr, J)
        k = max(1, int(round(1.0 / np.median(np.diff(self.t)))))       # ~1-day baseline: averages over the orbit wiggle
        v = np.hypot(*(pp[k:] - pp[:-k]).T) / (self.t[k:] - self.t[:-k])
        return float(np.median(v) / nominal_speed(d))

    def tile(self, xc, yc):
        """Sky position, pixel scale and spacecraft parallax track at a detector position."""
        ra, dec, J = search.tile_jacobian(self.wcs, xc, yc)
        dRe, dRn, dRr = search.observer_offsets(self.obs, ra, dec, self.i0)
        e, n = geom.tangent_basis(ra, dec)
        nc = geom.unit(ra, dec)
        lam = geom.prograde_direction(nc)
        prograde = dict(dir=(float(lam @ e), float(lam @ n)), beta=float(np.degrees(np.arcsin(nc @ geom.ECLIPTIC_POLE))))
        return dict(ra=ra, dec=dec, J=J, dRe=dRe, dRn=dRn, dRr=dRr, t0=self.t0, prograde=prograde)

    def difference(self, tp, lo, hi, crop=0):
        """Difference imaging of a prepared tile for one pass (see prep.difference)."""
        return prep.difference(tp, lo, hi, crop, BG_BOX, CLAMP, self.kernel)


def pad_for(hyp, g, t):
    pp = search.path_pix(hyp[0], hyp[1], hyp[2], t - g["t0"], g["dRe"], g["dRn"], g["dRr"], g["J"])
    return int(np.ceil(np.abs(pp).max())) + 4


def run_tile(frames, t, G, x0, y0, thresh=5.0, T=TILE):
    """Search one tile in every distance pass. Returns the peaks and the number of paths tried per pass."""
    g = G.tile(x0 + T / 2, y0 + T / 2)
    hyps = {p: search.make_hypotheses(t - g["t0"], g["dRe"], g["dRn"], g["dRr"], g["J"], cfg["d_min"], cfg["d_max"],
                                      prograde=g["prograde"]) for p, cfg in G.passes.items()}
    rnd = lambda P: int(np.ceil((T + 2 * P) / BG_BOX) * BG_BOX - T) // 2      # padded size a multiple of BG_BOX
    pads = {p: rnd(pad_for(hyps[p], g, t)) for p in G.passes}
    P = max(pads.values())
    tp = prep.TilePrep(tile_region(frames, x0, y0, T, P), t)
    cands, npaths = [], {}
    for p, cfg in G.passes.items():
        Pp = pads[p]
        psi, phi2d, fw, good, sp = G.difference(tp, cfg["lo"], cfg["hi"], crop=P - Pp)
        hyp = hyps[p]
        gg = dict(g)
        for key in ("dRe", "dRn", "dRr"):
            gg[key] = g[key][good]
        res = search.search_tile(psi, phi2d, fw, t[good], hyp, gg, Pp, T, nseg=cfg["nseg"])
        ys, xs = search.local_maxima(res["zmax"], thresh)
        for y, x in zip(ys, xs):
            h = res["hbest"][y, x]
            cands.append(dict(x=int(x0 + x), y=int(y0 + y), z=float(res["zmax"][y, x]),
                              snr_formal=float(res["sbest"][y, x]), flux=float(res["fbest"][y, x]),
                              gamma=float(hyp[0][h]), om_e=float(hyp[1][h]), om_n=float(hyp[2][h]),
                              scale=float(res["hscale"][h]), pname=p))
        npaths[p] = len(hyp[0])
        del psi, res
    return cands, npaths


_W = {}


def _init_worker(path, opts):
    warnings.simplefilter("ignore")
    cube = Cube(path)
    _W["frames"], _W["t"], _W["G"] = cube.frames(), cube.t, Geometry(cube, opts)


def _tile_task(args):
    x0, y0, thresh = args
    cands, npaths = run_tile(_W["frames"], _W["t"], _W["G"], x0, y0, thresh=thresh)
    return x0, y0, cands, npaths


def run_ccd(cube, opts, tiles=None, nproc=12, thresh=5.0, log=print):
    """Blind search of a detector-sector (or of the given tiles of it). Returns the table of peaks."""
    G = Geometry(cube, opts)
    log(f"[search] s{cube.sector} {cube.camera}-{cube.ccd}: {len(cube.t)} bins; apparent speed = {G.speed_factor:.2f} x opposition")
    if tiles is None:
        tiles = [(x0, y0) for y0 in range(0, 2048, TILE) for x0 in range(0, 2048, TILE)]
    tic = time.time()
    peaks, most = [], {}
    with mp.get_context("fork").Pool(nproc, initializer=_init_worker, initargs=(cube.path, opts), maxtasksperchild=8) as pool:
        for k, (x0, y0, cands, npaths) in enumerate(pool.imap_unordered(_tile_task, [(x, y, thresh) for x, y in tiles])):
            peaks += cands
            most = {p: max(n, most.get(p, 0)) for p, n in npaths.items()}
            if (k + 1) % 16 == 0 or k + 1 == len(tiles):
                log(f"[search]   {k + 1}/{len(tiles)} tiles, {len(peaks)} peaks >= {thresh}, "
                    f"max z = {max([c['z'] for c in peaks], default=0):.1f}, {time.time() - tic:.0f}s")
    log("[search] most paths tried on one tile, by pass: " + ", ".join(f"{p} {n}" for p, n in most.items()))
    df = pd.DataFrame(peaks, columns=["x", "y", "z", "snr_formal", "flux", "gamma", "om_e", "om_n", "scale", "pname"])
    return df.sort_values(["z", "y", "x"], ascending=[False, True, True]).reset_index(drop=True), G

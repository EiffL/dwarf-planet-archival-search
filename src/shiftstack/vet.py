"""Candidate clustering, sub-pixel refinement and vetting.

refine() re-does the difference imaging on a small region around a candidate and maximises the
detection statistic over continuous (x, y, gamma, omega) with bilinear sampling, calibrates its
significance against control tracks (same motion, offset positions), and measures how consistent the
signal is between parts of the sector.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from numba import njit
from scipy.optimize import minimize

from . import pipeline, prep, search


def cluster(df, radius=25.0):
    """Greedy clustering of search peaks: the strongest peak absorbs neighbours within `radius` px."""
    df = df.sort_values("z", ascending=False).reset_index(drop=True)
    used = np.zeros(len(df), bool)
    rows = []
    xy = df[["x", "y"]].values.astype(float)
    for i in range(len(df)):
        if used[i]:
            continue
        d = np.hypot(xy[:, 0] - xy[i, 0], xy[:, 1] - xy[i, 1])
        m = (d <= radius) & ~used
        used |= m
        r = df.iloc[i].to_dict()
        r["nmember"] = int(m.sum())
        r["passes"] = ",".join(sorted(set(df.pname[m])))
        rows.append(r)
    return pd.DataFrame(rows, columns=list(df.columns) + ["nmember", "passes"])


@njit(cache=True, fastmath=True)
def _track_stat(psi, phi, fw, px, py):
    """Sum of bilinearly sampled psi and phi along a track. Returns num, den, nused."""
    T, N, _ = psi.shape
    num = 0.0
    den = 0.0
    n = 0
    for f in range(T):
        x = px[f]
        y = py[f]
        ix = int(np.floor(x))
        iy = int(np.floor(y))
        if ix < 0 or iy < 0 or ix >= N - 1 or iy >= N - 1:
            continue
        fx = x - ix
        fy = y - iy
        w00 = (1 - fx) * (1 - fy)
        w01 = fx * (1 - fy)
        w10 = (1 - fx) * fy
        w11 = fx * fy
        num += w00 * psi[f, iy, ix] + w01 * psi[f, iy, ix + 1] + w10 * psi[f, iy + 1, ix] + w11 * psi[f, iy + 1, ix + 1]
        den += fw[f] * (w00 * phi[iy, ix] + w01 * phi[iy, ix + 1] + w10 * phi[iy + 1, ix] + w11 * phi[iy + 1, ix + 1])
        n += 1
    return num, den, n


class Region:
    """Difference-imaged region around a position for one lag setting, with exact track evaluation."""

    def __init__(self, frames, t, G, xc, yc, lo, hi, half=128):
        self.half = half = int(np.ceil(half / pipeline.BG_BOX) * pipeline.BG_BOX)
        self.x0, self.y0 = int(round(xc)) - half, int(round(yc)) - half
        self.g = G.tile(xc, yc)
        tp = prep.TilePrep(pipeline.tile_region(frames, self.x0, self.y0, 2 * half, 0), t)
        self.psi, self.phi, self.fw, self.good, self.sp = G.difference(tp, lo, hi)
        self.t = t[self.good]
        self.dt = self.t - self.g["t0"]
        self.dRe, self.dRn, self.dRr = (self.g[k][self.good] for k in ("dRe", "dRn", "dRr"))
        self.J = self.g["J"]

    def path(self, gamma, om_e, om_n):
        return search.path_pix(gamma, om_e, om_n, self.dt, self.dRe, self.dRn, self.dRr, self.J)

    def stat(self, x, y, gamma, om_e, om_n, sel=None):
        """Formal S/N and flux for a track whose t0 position is (x, y) in detector coordinates."""
        pp = self.path(gamma, om_e, om_n)
        px, py = x - self.x0 + pp[:, 0], y - self.y0 + pp[:, 1]
        if sel is None:
            num, den, n = _track_stat(self.psi, self.phi, self.fw, px, py)
        else:
            num, den, n = _track_stat(self.psi[sel], self.phi, self.fw[sel], px[sel], py[sel])
        if den <= 0:
            return 0.0, 0.0, n
        return num / np.sqrt(den), num / den, n

    def controls(self, x, y, gamma, om_e, om_n, sel=None, step=5, excl=8, rmax=None):
        """Formal S/N of the same track shape at offset positions (the empirical null distribution)."""
        rmax = rmax or (self.half - 12)
        pp = self.path(gamma, om_e, om_n)
        ext = np.abs(pp).max(axis=0)
        out = []
        if sel is not None:                      # slice once, not per control position
            psi_s, fw_s, pp = self.psi[sel], self.fw[sel], pp[sel]
        else:
            psi_s, fw_s = self.psi, self.fw
        for dy in np.arange(-rmax, rmax + 1, step):
            for dx in np.arange(-rmax, rmax + 1, step):
                if abs(dx) < excl and abs(dy) < excl:
                    continue
                xx, yy = x + dx - self.x0, y + dy - self.y0
                if xx - ext[0] < 2 or yy - ext[1] < 2 or xx + ext[0] > 2 * self.half - 3 or yy + ext[1] > 2 * self.half - 3:
                    continue
                num, den, n = _track_stat(psi_s, self.phi, fw_s, xx + pp[:, 0], yy + pp[:, 1])
                if den > 0:
                    out.append(num / np.sqrt(den))
        return np.array(out)

    def zscore(self, x, y, gamma, om_e, om_n, sel=None):
        s, f, n = self.stat(x, y, gamma, om_e, om_n, sel)
        c = self.controls(x, y, gamma, om_e, om_n, sel)
        if len(c) < 30:
            return np.nan, s, f, np.nan
        med = np.median(c)
        sc = 1.4826 * np.median(np.abs(c - med))
        return (s - med) / sc, s, f, sc


def refine(frames, t, G, cand):
    """Sub-pixel refinement of a search candidate. Returns a dict of refined quantities."""
    cfg = G.passes[cand["pname"]]
    gam0, oe0, on0 = cand["gamma"], cand["om_e"], cand["om_n"]
    g = G.tile(cand["x"], cand["y"])
    pp = search.path_pix(gam0, oe0, on0, t - g["t0"], g["dRe"], g["dRn"], g["dRr"], g["J"])
    ext = int(np.ceil(np.abs(pp).max()))
    R = Region(frames, t, G, cand["x"], cand["y"], cfg["lo"], cfg["hi"], half=ext + 48)
    # scales for the optimiser: 1 px over the sector in rate, the pass width in gamma
    Ttot = R.dt.max() - R.dt.min()
    s_om = 1.0 / (np.sqrt(abs(np.linalg.det(R.J))) * Ttot)
    glo, ghi = 1.0 / (cfg["d_max"] * 1.15), 1.0 / (cfg["d_min"] / 1.15)

    def neg(p):
        gam = np.clip(p[2], glo, ghi)
        return -R.stat(cand["x"] + p[0], cand["y"] + p[1], gam, oe0 + p[3] * s_om, on0 + p[4] * s_om)[0]

    best = None
    for gtry in np.linspace(glo, ghi, 3):
        # for each trial distance, shift omega so the mean linear rate stays that of the search solution
        A = np.c_[np.ones_like(R.dt), R.dt]
        lin0 = np.linalg.lstsq(A, R.path(gam0, oe0, on0), rcond=None)[0][1]
        lin1 = np.linalg.lstsq(A, R.path(gtry, oe0, on0), rcond=None)[0][1]
        dom = np.linalg.solve(R.J, (lin0 - lin1))            # rad/day correction (east, north)
        p0 = np.array([0.0, 0.0, gtry, dom[0] / s_om, dom[1] / s_om])
        r = minimize(neg, p0, method="Nelder-Mead",
                     options=dict(xatol=0.02, fatol=0.01, maxiter=250,
                                  initial_simplex=p0 + np.vstack([np.zeros(5), np.diag([0.7, 0.7, 0.15 * (ghi - glo), 0.7, 0.7])])))
        if best is None or r.fun < best.fun:
            best = r
    p = best.x
    x, y = cand["x"] + p[0], cand["y"] + p[1]
    gam, oe, on = float(np.clip(p[2], glo, ghi)), oe0 + p[3] * s_om, on0 + p[4] * s_om
    z, s, f, sc = R.zscore(x, y, gam, oe, on)
    out = dict(x_ref=x, y_ref=y, gamma_ref=gam, om_e_ref=oe, om_n_ref=on, d_ref=1.0 / gam, z_ref=z, snr_ref=s,
               flux_ref=f, scale_ref=sc, nframes=int(len(R.t)))
    # point-likeness: statistic 4-6 px away from the peak relative to the peak (streaks/blobs score high)
    offs = [(a * np.cos(th), a * np.sin(th)) for a in (4.0, 6.0) for th in np.arange(8) * np.pi / 4]
    side = [R.stat(x + dx, y + dy, gam, oe, on)[0] for dx, dy in offs]
    out["compact"] = float(max(side) / s) if s > 0 else np.nan
    # time-split consistency: halves and thirds
    tt = R.t
    for name, edges in (("h", np.quantile(tt, [0, 0.5, 1.0])), ("q", np.quantile(tt, [0, 1 / 3, 2 / 3, 1.0]))):
        for k in range(len(edges) - 1):
            sel = (tt >= edges[k]) & (tt <= edges[k + 1])
            zz, ss, ff, _ = R.zscore(x, y, gam, oe, on, sel)
            out[f"z_{name}{k + 1}"] = zz
            out[f"flux_{name}{k + 1}"] = ff
    # largest gap: split at the orbit gap as well
    gi = int(np.argmax(np.diff(tt)))
    for k, sel in enumerate([np.arange(len(tt)) <= gi, np.arange(len(tt)) > gi]):
        zz, ss, ff, _ = R.zscore(x, y, gam, oe, on, sel)
        out[f"z_orb{k + 1}"] = zz
        out[f"flux_orb{k + 1}"] = ff
    ra, dec = G.wcs.all_pix2world([[x, y]], 0)[0]
    out["ra_ref"], out["dec_ref"] = float(ra), float(dec)
    return out

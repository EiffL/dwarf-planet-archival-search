"""Blind hierarchical shift-and-stack search for slow movers in a TESS FFI tile.

Trajectory model (exact for an object with constant barycentric velocity and zero radial velocity
over one sector):  the object is at topocentric distance rho = 1/gamma along the tile-centre direction
n_c at the reference time t0, with transverse angular rate omega (rad/day, east/north).  Seen from the
moving spacecraft its tangent-plane offset from its t0 position is

    xi(t)  = (om_e * dt - gamma * dR_e(t)) / (1 - gamma * dR_r(t))
    eta(t) = (om_n * dt - gamma * dR_n(t)) / (1 - gamma * dR_r(t))

where dR(t) = R_obs(t) - R_obs(t0) resolved on (east, north, radial).  Pixel shift = J @ (xi, eta).

Search: two-stage.  Stage 1 builds, for every short time segment and every integer end-to-end
displacement u needed, the partial sums of psi = (D/var) (*) P and phi = (1/var) (*) P^2 along straight
lines.  Stage 2 assembles every (gamma, omega) hypothesis from one partial stack per segment.
Detection statistic: S = sum(psi)/sqrt(sum(phi)), re-normalised per hypothesis by the robust scatter
of S over the tile (the formal noise is optimistic because residuals are red).
"""
from __future__ import annotations

import numpy as np
from numba import njit

K_GAUSS = 0.01720209895          # au^1.5 / day


# ----------------------------------------------------------------------------- geometry
def tile_jacobian(wcs, xc, yc):
    """Sky position of cube pixel (xc, yc) and Jacobian d(pix x, pix y)/d(xi, eta) [pix / rad]."""
    ra, dec = wcs.all_pix2world([[xc, yc]], 0)[0]
    h = 0.02  # deg
    cd = np.cos(np.radians(dec))
    p0 = wcs.all_world2pix([[ra, dec]], 0)[0]
    pe = wcs.all_world2pix([[ra + h / cd, dec]], 0)[0]
    pn = wcs.all_world2pix([[ra, dec + h]], 0)[0]
    J = np.stack([(pe - p0), (pn - p0)], axis=1) / np.radians(h)   # columns: d/dxi (east), d/deta (north)
    return float(ra), float(dec), J


def observer_offsets(obs_pos, ra, dec, i0):
    """dR(t) = R(t) - R(t0) resolved on east, north, radial at (ra, dec). obs_pos: [T, 3] au."""
    from .geom import tangent_basis, unit
    e, n = tangent_basis(ra, dec)
    nc = unit(ra, dec)
    dR = obs_pos - obs_pos[i0]
    return dR @ e, dR @ n, dR @ nc


def path_pix(gamma, om_e, om_n, dt, dRe, dRn, dRr, J):
    """Pixel displacement [.., T, 2] relative to the t0 position. gamma, om_* broadcast over leading dims."""
    g = np.asarray(gamma)[..., None]
    den = 1.0 - g * dRr
    xi = (np.asarray(om_e)[..., None] * dt - g * dRe) / den
    eta = (np.asarray(om_n)[..., None] * dt - g * dRn) / den
    return np.stack([J[0, 0] * xi + J[0, 1] * eta, J[1, 0] * xi + J[1, 1] * eta], axis=-1)


def make_hypotheses(dt, dRe, dRn, dRr, J, d_min, d_max, step_px=1.0, curv_tol_px=0.5, vmargin=1.10,
                    prograde=None, psi_max_deg=60.0):
    """Grid of (gamma, om_e, om_n) covering bound orbits with topocentric distance d_min..d_max (au).

    prograde : optional dict(dir=(east, north) unit vector of increasing ecliptic longitude, beta=deg).
               If given (and |beta| < 70 deg) the angular-velocity disc is restricted to directions within
               psi_max_deg of prograde-ecliptic, which contains every orbit with inclination <= psi_max_deg
               (cos psi = cos i / cos beta).  Slow motions (|omega| < 0.3 omega_esc) are always kept.
    """
    Ttot = dt.max() - dt.min()
    Jinv = np.linalg.inv(J)
    # curvature of the unit-gamma parallax track, in pixels (residual about a straight line)
    par = np.stack([-(J[0, 0] * dRe + J[0, 1] * dRn), -(J[1, 0] * dRe + J[1, 1] * dRn)], axis=1)
    A = np.c_[np.ones_like(dt), dt]
    res = par - A @ np.linalg.lstsq(A, par, rcond=None)[0]
    curv = np.abs(res).max()                       # px per unit gamma
    lin = np.linalg.norm(par[-1] - par[0])         # px per unit gamma, end-to-end
    gam, ome, omn = [], [], []
    g = 1.0 / d_min
    g_end = 1.0 / d_max
    while True:
        rho = 1.0 / g
        w_esc = vmargin * K_GAUSS * np.sqrt(2.0 / max(rho - 1.0, 1.0)) / rho       # rad/day
        # disc radius in pixel end-to-end units
        rpx = w_esc * Ttot * np.sqrt(abs(np.linalg.det(J)))
        dg_cover = max(rpx, 1.0) * 1.2 / lin
        dg = min(curv_tol_px / curv, dg_cover)
        m = int(np.ceil((rpx + 0.5 * dg * lin) / step_px)) + 1
        mx, my = np.meshgrid(np.arange(-m, m + 1), np.arange(-m, m + 1))
        opx = np.stack([mx.ravel(), my.ravel()], axis=1) * step_px / Ttot           # px/day
        osky = opx @ Jinv.T                                                         # rad/day (east, north)
        keep = np.hypot(osky[:, 0], osky[:, 1]) <= w_esc + 0.5 * dg * lin / Ttot / np.sqrt(abs(np.linalg.det(J)))
        if prograde is not None and abs(prograde["beta"]) < 70.0:
            wn = np.hypot(osky[:, 0], osky[:, 1])
            cosp = (osky[:, 0] * prograde["dir"][0] + osky[:, 1] * prograde["dir"][1]) / np.maximum(wn, 1e-30)
            keep &= (cosp >= np.cos(np.radians(psi_max_deg))) | (wn <= 0.3 * w_esc)
        gam.append(np.full(keep.sum(), g))
        ome.append(osky[keep, 0])
        omn.append(osky[keep, 1])
        if g <= g_end:
            break
        g = max(g - dg, g_end)
    return np.concatenate(gam), np.concatenate(ome), np.concatenate(omn)


# ----------------------------------------------------------------------------- stage 1/2 kernels
@njit(cache=True, fastmath=True)
def _shift_add(dst, src, sy, sx):
    """dst[y, x] += src[y + sy, x + sx] over the valid overlap."""
    N = dst.shape[0]
    y0 = max(0, -sy)
    y1 = min(N, N - sy)
    x0 = max(0, -sx)
    x1 = min(N, N - sx)
    for y in range(y0, y1):
        for x in range(x0, x1):
            dst[y, x] += src[y + sy, x + sx]


@njit(cache=True, fastmath=True)
def _shift_add_scaled(dst, src, sy, sx, scale):
    """dst[y, x] += scale * src[y + sy, x + sx] over the valid overlap."""
    N = dst.shape[0]
    y0 = max(0, -sy)
    y1 = min(N, N - sy)
    x0 = max(0, -sx)
    x1 = min(N, N - sx)
    for y in range(y0, y1):
        for x in range(x0, x1):
            dst[y, x] += scale * src[y + sy, x + sx]


@njit(cache=True, fastmath=True)
def _stage1(psi, phi, fw, sub_start, sub_frames, sub_tau, W, U, uw, cj, A, B, SA, SB):
    """Two-level partial stacks for one segment.

    Level 1: for each of m sub-segments j and each sub-displacement W[iw], sum frames shifted by
             round(W[iw] * tau) (tau in [-0.5, 0.5] within the sub-segment).
    Level 2: A[iu] = sum_j SA[j, uw[iu]] shifted by round(U[iu] * cj[j]).
    sub_start[j]..sub_start[j+1] index sub_frames / sub_tau.
    """
    m = cj.shape[0]
    nW = W.shape[0]
    for j in range(m):
        for iw in range(nW):
            SA[j, iw, :, :] = 0.0
            SB[j, iw, :, :] = 0.0
            for k in range(sub_start[j], sub_start[j + 1]):
                f = sub_frames[k]
                sx = int(np.rint(W[iw, 0] * sub_tau[k]))
                sy = int(np.rint(W[iw, 1] * sub_tau[k]))
                _shift_add(SA[j, iw], psi[f], sy, sx)
                _shift_add_scaled(SB[j, iw], phi, sy, sx, fw[f])
    for iu in range(U.shape[0]):
        A[iu, :, :] = 0.0
        B[iu, :, :] = 0.0
        for j in range(m):
            sx = int(np.rint(U[iu, 0] * cj[j]))
            sy = int(np.rint(U[iu, 1] * cj[j]))
            _shift_add(A[iu], SA[j, uw[iu]], sy, sx)
            _shift_add(B[iu], SB[j, uw[iu]], sy, sx)


@njit(cache=True, fastmath=True)
def _stage2(A, B, useg, offs, P, T, sub, zmax, hbest, sbest, fbest, hscale):
    """Assemble every hypothesis; keep per-pixel best robust z, its hypothesis, formal S/N and flux."""
    H, S = useg.shape
    num = np.zeros((T, T), np.float32)
    den = np.zeros((T, T), np.float32)
    snr = np.zeros((T, T), np.float32)
    nsub = sub.shape[0]
    buf = np.zeros(nsub, np.float32)
    for h in range(H):
        num[:, :] = 0.0
        den[:, :] = 0.0
        for s in range(S):
            a = A[s, useg[h, s]]
            b = B[s, useg[h, s]]
            oy = P + offs[h, s, 1]
            ox = P + offs[h, s, 0]
            for y in range(T):
                for x in range(T):
                    num[y, x] += a[y + oy, x + ox]
                    den[y, x] += b[y + oy, x + ox]
        for y in range(T):
            for x in range(T):
                d = den[y, x]
                snr[y, x] = num[y, x] / np.sqrt(d) if d > 0 else 0.0
        for i in range(nsub):
            buf[i] = snr[sub[i, 0], sub[i, 1]]
        med = np.median(buf)
        for i in range(nsub):
            buf[i] = abs(buf[i] - med)
        sc = 1.4826 * np.median(buf)
        if sc <= 0:
            sc = 1.0
        hscale[h] = sc
        for y in range(T):
            for x in range(T):
                z = (snr[y, x] - med) / sc
                if z > zmax[y, x]:
                    zmax[y, x] = z
                    hbest[y, x] = h
                    sbest[y, x] = snr[y, x]
                    fbest[y, x] = num[y, x] / den[y, x] if den[y, x] > 0 else 0.0


def search_tile(psi, phi, fw, t, hyp, geom, P, T, nseg=8, nsub=4096, seed=1, msub=4):
    """Run the two-stage search on one padded tile.

    psi      : [Tn, N, N] float32 with N = T + 2P;  phi : [N, N] with per-frame weights fw [Tn]
    t        : [Tn] times (days) of the frames
    hyp      : (gamma, om_e, om_n) arrays
    geom     : dict with t0, dRe, dRn, dRr (arrays aligned with t) and J
    Returns dict with zmax, hbest, sbest, fbest maps (T x T) and the per-hypothesis scale.
    """
    gam, ome, omn = hyp
    H = len(gam)
    t0 = geom["t0"]
    J = geom["J"]
    tmin, tmax = t.min(), t.max()
    Tseg = (tmax - tmin) / nseg
    tc = tmin + Tseg * (np.arange(nseg) + 0.5)
    # path position at segment centres and segment end-to-end displacement, per hypothesis
    te = np.concatenate([tc, tc - 0.5 * Tseg, tc + 0.5 * Tseg])
    dRe = np.interp(te, t, geom["dRe"])
    dRn = np.interp(te, t, geom["dRn"])
    dRr = np.interp(te, t, geom["dRr"])
    pp = path_pix(gam, ome, omn, te - t0, dRe, dRn, dRr, J)        # [H, 3*nseg, 2]
    cen = pp[:, :nseg]
    u = np.rint(pp[:, 2 * nseg:] - pp[:, nseg:2 * nseg]).astype(np.int32)   # [H, nseg, 2]
    offs = np.rint(cen).astype(np.int32)
    maxoff = np.abs(offs).max() + (np.abs(u).max() + 1) // 2 + 1
    if maxoff > P:
        raise ValueError(f"pad {P} too small for max shift {maxoff}")
    useg = np.zeros((H, nseg), np.int32)
    Ulist = []
    for s in range(nseg):
        uu, inv = np.unique(u[:, s], axis=0, return_inverse=True)
        Ulist.append(uu)
        useg[:, s] = inv.ravel()
    nU = max(len(x) for x in Ulist)
    N = psi.shape[1]
    A = np.zeros((nseg, nU, N, N), np.float32)
    B = np.zeros((nseg, nU, N, N), np.float32)
    m = msub
    cj = (np.arange(m) + 0.5) / m - 0.5
    for s in range(nseg):
        U = Ulist[s].astype(np.int64)
        Wall = np.rint(U / m).astype(np.int64)
        W, uw = np.unique(Wall, axis=0, return_inverse=True)
        uw = uw.ravel().astype(np.int64)
        ts0 = tc[s] - 0.5 * Tseg
        frames, taus, starts = [], [], [0]
        for j in range(m):
            a, b = ts0 + j * Tseg / m, ts0 + (j + 1) * Tseg / m
            sel = np.where((t >= a) & ((t < b) | ((j == m - 1) & (s == nseg - 1) & (t <= b + 1e-9))))[0]
            frames.append(sel)
            taus.append((t[sel] - 0.5 * (a + b)) / (Tseg / m))
            starts.append(starts[-1] + len(sel))
        frames = np.concatenate(frames).astype(np.int64)
        taus = np.concatenate(taus).astype(np.float64)
        SA = np.zeros((m, len(W), N, N), np.float32)
        SB = np.zeros((m, len(W), N, N), np.float32)
        _stage1(psi, phi, fw, np.array(starts, np.int64), frames, taus, W, U, uw, cj, A[s], B[s], SA, SB)
        del SA, SB
    rng = np.random.default_rng(seed)
    sub = rng.integers(0, T, size=(nsub, 2)).astype(np.int64)
    zmax = np.full((T, T), -np.inf, np.float32)
    hbest = np.zeros((T, T), np.int32)
    sbest = np.zeros((T, T), np.float32)
    fbest = np.zeros((T, T), np.float32)
    hscale = np.zeros(H, np.float32)
    _stage2(A, B, useg, offs, P, T, sub, zmax, hbest, sbest, fbest, hscale)
    return dict(zmax=zmax, hbest=hbest, sbest=sbest, fbest=fbest, hscale=hscale)


def local_maxima(zmax, thresh, rad=3):
    """Peaks of the max-z map above thresh that are maxima within a (2rad+1)^2 window."""
    from scipy.ndimage import maximum_filter
    mx = maximum_filter(zmax, size=2 * rad + 1, mode="constant", cval=-np.inf)
    ys, xs = np.where((zmax >= thresh) & (zmax == mx))
    order = np.argsort(-zmax[ys, xs])
    return ys[order], xs[order]

"""Star subtraction for one tile of a TESS cube, ahead of the shift-and-stack search.

The static sky is removed by difference imaging: from every frame is subtracted the mean of the frames
taken a set lag before and after it.  A moving object has left the pixel by then; a star has not.  What is
left is cleaned of row, column and large-scale background residuals, weighted by its noise and convolved
with the stack kernel.  Each step is a plain function on a [T, Y, X] float32 array.
"""
from __future__ import annotations

import numpy as np
from numba import njit
from scipy.ndimage import zoom


def block_background(img, box=32):
    """Smooth background: median in box x box blocks, bilinearly interpolated to full size."""
    ny, nx = img.shape
    by, bx = ny // box, nx // box
    blk = img[:by * box, :bx * box].reshape(by, box, bx, box).transpose(0, 2, 1, 3).reshape(by, bx, box * box)
    med = np.nanmedian(blk, axis=2)
    bg = zoom(med, (ny / by, nx / bx), order=1, mode="nearest", grid_mode=True)
    return bg.astype(np.float32)


def to_uniform(cube, t, dt=None):
    """Place frames on a uniform time grid (NaN frames where data are missing). Returns grid cube, grid t, index map."""
    t = np.asarray(t)
    if dt is None:
        dt = np.median(np.diff(t))
    k = np.round((t - t[0]) / dt).astype(int)
    n = k[-1] + 1
    out = np.full((n,) + cube.shape[1:], np.nan, dtype=np.float32)
    out[k] = cube
    return out, t[0] + dt * np.arange(n), k, dt


def gauss_kernel(sigma=0.9, half=2):
    y, x = np.mgrid[-half:half + 1, -half:half + 1]
    k = np.exp(-0.5 * (x * x + y * y) / sigma**2)
    return (k / k.sum()).astype(np.float32)


class TilePrep:
    """Uniform-time-grid cumulative sum of one padded tile with outliers clipped.

    The template for a frame is the mean of the frames lo..hi days before and lo..hi days after
    (two-sided only), computed for any (lo, hi) from one cumulative sum.  Outliers (asteroids, flares,
    glitches) are winsorised once against a centred running median so the linear lagged means stay robust.
    """

    def __init__(self, reg, t, clip_win=1.25, clip_k=5.0):
        import bottleneck as bn
        self.valid = np.isfinite(reg[len(reg) // 2])
        reg = np.where(self.valid[None], reg, 0.0).astype(np.float32)
        g, self.tg, self.k, self.dt = to_uniform(reg, t)
        del reg
        n = g.shape[0]
        W = max(5, int(round(clip_win / self.dt)) | 1)
        med = bn.move_median(g, window=W, min_count=max(3, W // 4), axis=0)
        h = W // 2
        med[:n - h] = med[h:]                       # centre the trailing window
        g -= med                                     # residual
        s = 1.4826 * bn.nanmedian(np.abs(g), axis=0)
        s = np.maximum(s, 1e-3)
        np.clip(g, -clip_k * s, clip_k * s, out=g)
        g += med                                     # NaN where frame missing or median undefined
        del med
        self.fin = np.isfinite(g[:, g.shape[1] // 2, g.shape[2] // 2])
        g[~self.fin] = 0.0
        np.cumsum(g, axis=0, out=g)
        self.C = g
        self.cnt = np.cumsum(self.fin.astype(np.int32))
        self.n = n


def interp_weights(n, box):
    """[n, n//box] linear-interpolation matrix from block centres to pixels (constant beyond the ends)."""
    nb = n // box
    c = (np.arange(nb) + 0.5) * box - 0.5
    x = np.arange(n)
    j = np.clip(np.searchsorted(c, x) - 1, 0, nb - 2)
    f = np.clip((x - c[j]) / (c[j + 1] - c[j]), 0.0, 1.0)
    W = np.zeros((n, nb), np.float32)
    W[x, j] = 1 - f
    W[x, j + 1] += f
    return W


def conv3x3(a, k):
    """Convolve each frame of a [T, N, N] array with a 3x3 kernel (zero padding)."""
    out = np.zeros_like(a)
    N = a.shape[1]
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            kv = k[1 + dy, 1 + dx]
            ys, yd = (slice(max(0, dy), N + min(0, dy)), slice(max(0, -dy), N + min(0, -dy)))
            xs, xd = (slice(max(0, dx), N + min(0, dx)), slice(max(0, -dx), N + min(0, -dx)))
            out[:, yd, xd] += kv * a[:, ys, xs]
    return out


@njit(cache=True, fastmath=True)
def _diff_frames(C, ii, L1, L2, cb, ca, crop, d):
    """d[f] = frame ii[f] minus the mean of its two lagged windows, from the cumulative sum C."""
    n, N, _ = C.shape
    M = N - 2 * crop
    for f in range(ii.shape[0]):
        i = ii[f]
        a0 = i - L2 - 1
        hb = 0.5 / cb[f]
        ha = 0.5 / ca[f]
        for y in range(M):
            for x in range(M):
                yy = y + crop
                xx = x + crop
                cur = C[i, yy, xx] - (C[i - 1, yy, xx] if i > 0 else 0.0)
                sb = C[i - L1, yy, xx] - (C[a0, yy, xx] if a0 >= 0 else 0.0)
                sa = C[i + L2, yy, xx] - C[i + L1 - 1, yy, xx]
                d[f, y, x] = cur - hb * sb - ha * sa


@njit(cache=True, fastmath=True)
def _var_t(d, out):
    T, N, _ = d.shape
    out[:, :] = 0.0
    for f in range(T):
        for y in range(N):
            for x in range(N):
                out[y, x] += d[f, y, x] * d[f, y, x]
    for y in range(N):
        for x in range(N):
            out[y, x] /= max(T, 1)


@njit(cache=True, fastmath=True)
def _clean_frames(d, w, Wm, box):
    """Per frame: weighted row/column mean removal, then weighted block-mean background (bilinear)."""
    T, N, _ = d.shape
    nb = N // box
    wr = np.zeros(N, np.float32)
    wc = np.zeros(N, np.float32)
    for y in range(N):
        for x in range(N):
            wr[y] += w[y, x]
            wc[x] += w[y, x]
    den = np.zeros((nb, nb), np.float32)
    for y in range(N):
        for x in range(N):
            den[y // box, x // box] += w[y, x]
    num = np.zeros((nb, nb), np.float32)
    tmp = np.zeros((N, nb), np.float32)
    cm = np.zeros(N, np.float32)
    for f in range(T):
        fr = d[f]
        for y in range(N):
            s = 0.0
            for x in range(N):
                s += fr[y, x] * w[y, x]
            s /= max(wr[y], 1e-20)
            for x in range(N):
                fr[y, x] -= s
        cm[:] = 0.0
        for y in range(N):
            for x in range(N):
                cm[x] += fr[y, x] * w[y, x]
        for x in range(N):
            cm[x] /= max(wc[x], 1e-20)
        num[:, :] = 0.0
        for y in range(N):
            for x in range(N):
                fr[y, x] -= cm[x]
                num[y // box, x // box] += fr[y, x] * w[y, x]
        for a in range(nb):
            for b in range(nb):
                num[a, b] /= max(den[a, b], 1e-20)
        # bilinear: tmp = Wm @ num ; bg = tmp @ Wm.T
        for y in range(N):
            for b in range(nb):
                s = 0.0
                for a in range(nb):
                    s += Wm[y, a] * num[a, b]
                tmp[y, b] = s
        for y in range(N):
            for x in range(N):
                b0 = min(max((x - box // 2) // box, 0), nb - 2)
                fr[y, x] -= Wm[x, b0] * tmp[y, b0] + Wm[x, b0 + 1] * tmp[y, b0 + 1]


@njit(cache=True, fastmath=True)
def _finish_frames(d, sp, validf, clamp, k, psi, st):
    """Per-frame noise scale, clamping, inverse-variance weighting and 3x3 convolution -> psi."""
    T, N, _ = d.shape
    nv = 0.0
    for y in range(N):
        for x in range(N):
            nv += validf[y, x]
    nv = max(nv, 1.0)
    buf = np.zeros((N, N), np.float32)
    for f in range(T):
        s2 = 0.0
        for y in range(N):
            for x in range(N):
                z = d[f, y, x] / sp[y, x]
                if z > 4.0:
                    z = 4.0
                elif z < -4.0:
                    z = -4.0
                s2 += z * z * validf[y, x]
        s = max(np.sqrt(s2 / nv) / 0.9866, 0.3)
        st[f] = s
        fw = 1.0 / (s * s)
        for y in range(N):
            for x in range(N):
                lim = clamp * sp[y, x] * s
                v = d[f, y, x]
                if v > lim:
                    v = lim
                elif v < -lim:
                    v = -lim
                buf[y, x] = v * validf[y, x] * fw / (sp[y, x] * sp[y, x])
        for y in range(N):
            for x in range(N):
                acc = 0.0
                for dy in range(-1, 2):
                    yy = y + dy
                    if yy < 0 or yy >= N:
                        continue
                    for dx in range(-1, 2):
                        xx = x + dx
                        if xx < 0 or xx >= N:
                            continue
                        acc += k[1 + dy, 1 + dx] * buf[yy, xx]
                psi[f, y, x] = acc


def difference(tp, lo, hi, crop, box, clamp, kernel, min_frac=0.6):
    """Difference imaging of a prepared tile with a template lag of lo..hi days.

    Returns psi [ngood, N, N] = (d / var) convolved with the kernel, phi2d [N, N] = (1 / sigma_pix^2)
    convolved with the squared kernel, the per-frame weights fw = 1 / s_t^2 (so phi_t = fw[t] * phi2d),
    the mask of the frames that have a template on both sides, and the per-pixel sigma.
    """
    L1 = max(1, int(round(lo / tp.dt)))
    L2 = max(L1 + 1, int(round(hi / tp.dt)))
    nwin = L2 - L1 + 1
    i = tp.k
    inside = ((i - L2) >= 0) & ((i + L2) <= tp.n - 1) & tp.fin[i]
    ii = i[inside]
    cb = tp.cnt[ii - L1] - np.where(ii - L2 > 0, tp.cnt[np.maximum(ii - L2 - 1, 0)], 0)
    ca = tp.cnt[ii + L2] - tp.cnt[ii + L1 - 1]
    ok = (cb >= min_frac * nwin) & (ca >= min_frac * nwin)
    good = np.zeros(len(i), bool)
    good[np.where(inside)[0][ok]] = True
    ii, cb, ca = ii[ok].astype(np.int64), cb[ok].astype(np.float32), ca[ok].astype(np.float32)
    N = tp.C.shape[1]
    M = N - 2 * crop
    valid = tp.valid[crop:N - crop, crop:N - crop]
    d = np.empty((len(ii), M, M), np.float32)
    _diff_frames(tp.C, ii, L1, L2, cb, ca, crop, d)
    var = np.empty((M, M), np.float32)
    _var_t(d, var)
    med = np.median(var[valid]) if valid.any() else 1.0
    w = np.where(valid, 1.0 / np.maximum(var, 0.25 * med), 0.0).astype(np.float32)
    _clean_frames(d, w, interp_weights(M, box), box)
    _var_t(d, var)
    med = np.median(var[valid]) if valid.any() else 1.0
    sp = np.sqrt(np.maximum(var, 0.25 * med)).astype(np.float32)
    psi = np.empty_like(d)
    st = np.empty(len(ii), np.float32)
    _finish_frames(d, sp, valid.astype(np.float32), clamp, kernel.astype(np.float32), psi, st)
    del d
    w2 = np.where(valid, 1.0 / sp**2, 0.0).astype(np.float32)
    phi2d = conv3x3(w2[None], kernel * kernel)[0]
    return psi, phi2d, (1.0 / st**2).astype(np.float32), good, sp

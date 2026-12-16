"""Download one TESS detector-sector straight into 1-hour binned, background-subtracted frames.

Raw full-frame images are never stored: each worker process downloads the frames of one time bin, averages
the usable ones, subtracts a smooth background and writes the result into a shared scratch array, which is
written out as one FITS cube at the end (see cube.py).
"""
from __future__ import annotations

import os
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timedelta

import numpy as np

from . import cube, geom, prep, tessio

USABLE_MASK = ~2048          # scattered-light-only frames are kept (down-weighted later by their noise)
DT_BIN = 1.0 / 24.0          # days


def _fname_time(key):
    """Approximate UTC time (days since 2018-01-01) encoded in an FFI file name."""
    m = re.search(r"tess(\d{4})(\d{3})(\d{2})(\d{2})(\d{2})-", key)
    y, doy, hh, mm, ss = (int(v) for v in m.groups())
    d = datetime(y, 1, 1) + timedelta(days=doy - 1, hours=hh, minutes=mm, seconds=ss)
    return (d - datetime(2018, 1, 1)).total_seconds() / 86400.0


def _bin_worker(args):
    scratch, slot, keys = args
    imgs, tmid, used, header = [], [], [], None
    for k in keys:
        meta, hdr, img = tessio.fetch_ffi(k)
        q = meta["DQUALITY"] or 0
        if (q & USABLE_MASK) != 0 or meta["TSTART"] is None or not np.isfinite(img).all():
            continue
        imgs.append(img)
        tmid.append(0.5 * (meta["TSTART"] + meta["TSTOP"]))
        used.append(k)
        if header is None:
            header = hdr
    if not imgs:
        return slot, None
    img = np.mean(imgs, axis=0, dtype=np.float32)
    img -= prep.block_background(img, 32)
    out = np.load(scratch, mmap_mode="r+")
    out[slot] = img
    out.flush()
    del out
    return slot, dict(t=float(np.mean(tmid)), n=len(imgs), nskip=len(keys) - len(imgs), header=header, key=used[0])


def fetch_binned(sector, cam, ccd, path, nproc=12, dt_bin=DT_BIN, log=print):
    """Download and bin a detector-sector into the FITS cube at `path`."""
    t0 = time.time()
    ffis = tessio.list_ffis(sector, cam, ccd)
    if not ffis:
        raise RuntimeError(f"no full-frame images listed for sector {sector}, camera {cam}, CCD {ccd}")
    tt = np.array([_fname_time(k) for k, _ in ffis])
    jd_start = 2458119.5 + tt.min()                                    # 2018-01-01 is JD 2458119.5
    spacecraft = geom.Observer(jd_start - 1.0, jd_start + (tt.max() - tt.min()) + 1.0)
    b = np.floor((tt - tt.min()) / dt_bin + 1e-6).astype(int)
    groups = [[ffis[i][0] for i in np.where(b == u)[0]] for u in np.unique(b)]
    nb = len(groups)
    log(f"[fetch] s{sector} {cam}-{ccd}: {len(ffis)} FFIs -> {nb} bins ({len(ffis) / nb:.1f}/bin), "
        f"~{len(ffis) * tessio.HDU01_BYTES / 1e9:.0f} GB transfer")
    scratch = path + ".bins.npy"
    out = np.lib.format.open_memmap(scratch, mode="w+", dtype=np.float32, shape=(nb, 2048, 2048))
    del out
    metas = [None] * nb
    done = 0
    with ProcessPoolExecutor(nproc) as ex:
        futs = [ex.submit(_bin_worker, (scratch, j, g)) for j, g in enumerate(groups)]
        for f in as_completed(futs):
            j, m = f.result()
            metas[j] = m
            done += 1
            if done % 100 == 0 or done == nb:
                dt = time.time() - t0
                log(f"[fetch]   {done}/{nb} bins  {done / nb * len(ffis) * tessio.HDU01_BYTES / 1e6 / dt:.0f} MB/s  {dt:.0f}s")
    keep = [j for j in range(nb) if metas[j] is not None]              # bins with no usable frame are dropped
    ms = [metas[j] for j in keep]
    t = np.array([m["t"] for m in ms])
    if not np.all(np.diff(t) > 0):
        raise RuntimeError("bins are not in time order")
    i0 = int(np.argmin(np.abs(t - 0.5 * (t.min() + t.max()))))
    obs = spacecraft.pos(2457000.0 + t)
    bins = dict(TJD=t, N_FRAMES=np.array([m["n"] for m in ms], np.int16), N_SKIPPED=np.array([m["nskip"] for m in ms], np.int16),
                FIRST_FFI=[os.path.basename(m["key"]) for m in ms], OBS_X=obs[:, 0], OBS_Y=obs[:, 1], OBS_Z=obs[:, 2])
    meta = dict(TELESCOP=("TESS", ""), SECTOR=(sector, ""), CAMERA=(cam, ""), CCD=(ccd, ""),
                BINDAYS=(dt_bin, "bin width in days"), N_FFI=(len(ffis), "full-frame images listed for the detector"),
                WCSBIN=(i0, "bin (from 0) whose WCS this header carries"),
                SOURCE=(f"s3://stpubdata/tess/public/ffi/s{sector:04d}/", "calibrated FFIs"))
    arr = np.load(scratch, mmap_mode="r")
    cube.write(path, (arr[j] for j in keep), bins, meta, ms[i0]["header"])
    del arr
    os.remove(scratch)
    log(f"[fetch] s{sector} {cam}-{ccd}: {len(ms)} bins kept of {nb} in {time.time() - t0:.0f}s")

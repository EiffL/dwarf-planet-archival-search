"""TESS full-frame-image access: list the calibrated FFIs of one detector in one sector in the public
STScI bucket on AWS, and download the calibrated image of one of them.

Only the calibrated image HDU of each SPOC `ffic` file is fetched (HTTP range request for the first half
of the file), which halves the transfer.

An FFI is 2078 rows x 2136 columns, of which the science pixels are FITS columns 45..2092 and rows 1..2048.
Those 2048 x 2048 pixels are what is kept: cube pixel (x, y) is the zero-indexed full-frame pixel (x + 44, y).
"""
from __future__ import annotations

import io
import re
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
from astropy.io import fits

BUCKET = "https://stpubdata.s3.amazonaws.com/"
SCI_X0 = 44          # zero-indexed first science column in the full frame
NSCI = 2048
HDU01_BYTES = 2880 + 17772480   # primary HDU + first (calibrated) image HDU of an ffic file

_session = None


def _sess():
    global _session
    if _session is None:
        s = requests.Session()
        ad = requests.adapters.HTTPAdapter(pool_connections=64, pool_maxsize=64, max_retries=0)
        s.mount("https://", ad)
        _session = s
    return _session


def _get(url, params=None, headers=None, tries=8, timeout=120):
    last = None
    for k in range(tries):
        try:
            r = _sess().get(url, params=params, headers=headers, timeout=timeout)
            if r.status_code in (200, 206):
                return r
            last = RuntimeError(f"HTTP {r.status_code} for {url}")
        except requests.RequestException as e:
            last = e
        time.sleep(1.5 * 2**k)
    raise last


def s3_list(prefix, delimiter=None):
    """List keys (and common prefixes) under an S3 prefix of the public STScI bucket."""
    keys, prefixes, token = [], [], None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if delimiter:
            params["delimiter"] = delimiter
        if token:
            params["continuation-token"] = token
        t = _get(BUCKET, params=params).text
        for m in re.finditer(r"<Contents><Key>(.*?)</Key>.*?<Size>(\d+)</Size>", t, flags=re.S):
            keys.append((m.group(1), int(m.group(2))))
        prefixes += re.findall(r"<CommonPrefixes><Prefix>(.*?)</Prefix>", t)
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", t)
        if not m:
            break
        token = m.group(1)
    return keys, prefixes


def list_ffis(sector, cam, ccd):
    """Sorted list of (key, size) for calibrated FFIs of one detector in one sector."""
    root = f"tess/public/ffi/s{sector:04d}/"
    _, years = s3_list(root, delimiter="/")
    out = []
    days = []
    for y in years:
        _, d = s3_list(y, delimiter="/")
        days += d
    with ThreadPoolExecutor(16) as ex:
        for keys, _ in ex.map(lambda d: s3_list(f"{d}{cam}-{ccd}/"), days):
            out += [k for k in keys if k[0].endswith("_ffic.fits")]
    out.sort()
    return out


HDR_KEYS = ["TSTART", "TSTOP", "DQUALITY"]


def fetch_ffi(key):
    """Fetch the calibrated image HDU. Returns (meta dict, its header as text, 2048 x 2048 float32)."""
    r = _get(BUCKET + key, headers={"Range": f"bytes=0-{HDU01_BYTES - 1}"})
    with fits.open(io.BytesIO(r.content), ignore_missing_end=True, lazy_load_hdus=True) as h:
        hd = h[1].header
        img = np.asarray(h[1].data[:NSCI, SCI_X0:SCI_X0 + NSCI], dtype=np.float32)
        meta = {k: hd.get(k) for k in HDR_KEYS}
        wcs_txt = hd.tostring(sep="\n")
    return meta, wcs_txt, img

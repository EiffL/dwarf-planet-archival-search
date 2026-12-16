"""The binned cube of one TESS detector-sector, as one FITS file.

HDU 0  FLUX  [bins, 2048, 2048] float32: mean frame of each time bin (e-/s), smooth background removed.
             Its header carries the WCS of the bin nearest the middle of the sector, for cube pixels.
HDU 1  BINS  one row per bin: TJD (mid-time, JD - 2457000), N_FRAMES, N_SKIPPED, FIRST_FFI, and the
             barycentric position of the spacecraft OBS_X, OBS_Y, OBS_Z (au, ICRF) from JPL Horizons.
"""
from __future__ import annotations

import warnings

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from . import tessio

NPIX = tessio.NSCI


def cube_wcs_cards(ffi_header_text):
    """WCS cards for cube pixels from the header of a calibrated FFI (whose science columns start at 44)."""
    ffi = fits.Header.fromstring(ffi_header_text, sep="\n")
    ffi["CRPIX1"] -= tessio.SCI_X0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return WCS(ffi).to_header(relax=True)


def write(path, frames, bins, meta, ffi_header_text):
    """Write the cube: `frames` yields the [2048, 2048] float32 frame of each bin, `bins` is the BINS table."""
    hdr = fits.Header()
    hdr["SIMPLE"], hdr["BITPIX"], hdr["NAXIS"] = True, -32, 3
    hdr["NAXIS1"], hdr["NAXIS2"], hdr["NAXIS3"] = NPIX, NPIX, len(bins["TJD"])
    hdr["EXTEND"] = True
    hdr["EXTNAME"] = "FLUX"
    hdr["BUNIT"] = "electron/s"
    for key, (value, comment) in meta.items():
        hdr[key] = (value, comment)
    hdr.update(cube_wcs_cards(ffi_header_text))
    out = fits.StreamingHDU(path, hdr)
    for frame in frames:
        out.write(np.ascontiguousarray(frame, dtype=np.float32))
    out.close()
    table = fits.BinTableHDU(Table(bins), name="BINS")
    fits.append(path, table.data, table.header, verify=False)


class Cube:
    """A binned cube on disk: memory-mapped frames, bin times, WCS and spacecraft positions."""

    def __init__(self, path):
        self.path = path
        with fits.open(path, memmap=True) as h:
            self.header = h[0].header
            self._offset = h.fileinfo(0)["datLoc"]
            bins = Table(h["BINS"].data)
        self.sector, self.camera, self.ccd = (int(self.header[k]) for k in ("SECTOR", "CAMERA", "CCD"))
        self.t = np.array(bins["TJD"], float)                      # bin mid-times, JD - 2457000
        self.obs = np.c_[bins["OBS_X"], bins["OBS_Y"], bins["OBS_Z"]].astype(float)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.wcs = WCS(self.header, naxis=2)

    def frames(self):
        """The [bins, 2048, 2048] frames, memory-mapped (big-endian float32, as FITS stores them)."""
        return np.memmap(self.path, dtype=">f4", mode="r", offset=self._offset, shape=(len(self.t), NPIX, NPIX))

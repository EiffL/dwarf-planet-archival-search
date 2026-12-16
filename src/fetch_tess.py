"""Download one TESS detector-sector from the public STScI bucket as a cube of 1-hour binned frames.

    python src/fetch_tess.py <sector> <camera> <ccd> <out.fits>

The cube is about 10 GB.  The download is about 20 GB for a sector observed at 30-minute cadence and about
200 GB for one at 200-second cadence; nothing but the cube is kept.
"""
import sys
import time

from shiftstack import fetch

sector, camera, ccd = (int(v) for v in sys.argv[1:4])
fetch.fetch_binned(sector, camera, ccd, sys.argv[4], log=lambda m: print(time.strftime("%H:%M:%S"), m, flush=True))

# Acknowledgments

The [MIT license](LICENSE) covers the code in this repository. Third-party data, images and publications retain their original terms.

- **TESS and MAST.** NASA’s Science Mission Directorate funded TESS. The full-frame images from sectors 19, 59 and 73 came from the [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/publishing/data-use) at the Space Telescope Science Institute, operated by AURA for NASA.
- **Pan-STARRS1.** We thank the University of Hawaiʻi Institute for Astronomy, the PS1 Science Consortium and their partners for the [Pan-STARRS1 Surveys](https://outerspace.stsci.edu/display/PANSTARRS/). We used DR2 catalogue detections from MAST and single-exposure cutouts from the [STScI image service](https://ps1images.stsci.edu/).
- **Zwicky Transient Facility.** ZTF observations at Palomar Observatory are supported by the National Science Foundation and the ZTF collaboration. The exposure metadata and cutouts came from the [NASA/IPAC Infrared Science Archive](https://irsa.ipac.caltech.edu/Missions/ztf.html) at Caltech.
- **JPL Horizons.** NASA’s Jet Propulsion Laboratory provided the TESS ephemerides through [Horizons](https://ssd.jpl.nasa.gov/horizons/).

## Minor Planet Center data

The [Minor Planet Center](https://www.minorplanetcenter.net/iau/WWWPolicy.html) supplied both files in [`data/mpc/`](data/mpc/).

- [Distant_2026-11-09.txt](data/mpc/Distant_2026-11-09.txt) is the November 9, 2026 snapshot of [Distant.txt](https://www.minorplanetcenter.net/iau/MPCORB/Distant.txt).
- [2010_WD81_EX162.obs80](data/mpc/2010_WD81_EX162.obs80) contains 29 positions and six spacecraft location lines from the [MPC observations API](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/). On December 16, 2026 (UTC), we queried `GET https://data.minorplanetcenter.net/api/get-obs` with `{"desigs":["2010 WD81"],"output_format":["OBS80"]}`. We kept the 80-column lines with `K10W81D` in columns 6–12 and `EX162` in columns 73–77, in API order. The reference identifies [MPEC 2026-X162](https://www.minorplanetcenter.net/mpec/K26/K26XG2.html).

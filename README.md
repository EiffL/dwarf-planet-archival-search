# The archival discovery of 2010 WD81, reconstructed

2010 WD81 is a dwarf-planet candidate beyond Neptune, found in November 2026 in telescope images that had
been public for years. This repository reconstructs the search that found it, from one detector of the TESS
space telescope to an orbit across fourteen years of archives.

It is written as an [ASTRA](https://astra-spec.org) analysis. [astra.yaml](astra.yaml) declares every
result, the command that makes it, what it reads and the choices behind it. `.astra/records/` records how
each file in `results/` was made.

The search was run by Claude, at the request of Nolan Koblischke, on 2026 November 9, as told in
[A new dwarf planet, hidden in public data](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data).
The object first appeared in its output 4 hours 47 minutes after the request. Under three hours later it
had been found again in two more TESS sectors, in ZTF and in Pan-STARRS1, and had an orbit. This repository
was written five weeks later, on December 15, from the code and the log of that session. Its search of the
TESS images is the same code with the same settings. Around that it differs, as set out
[below](#how-this-differs-from-the-original-search).

A team at MIT led by Te Han found the same object in parallel, as TESS TNO-2 in their survey of eight years
of TESS images ([arXiv:2611.18452](https://arxiv.org/abs/2611.18452)); the search here started from their
earlier paper ([arXiv:2610.40106](https://arxiv.org/abs/2610.40106)). The Minor Planet Center designated the
object 2010 WD81 in [MPEC 2026-X162](https://www.minorplanetcenter.net/mpec/K26/K26XG2.html), on
observations from both groups.

![2010 WD81 in the stack of each of three TESS sectors](results/baseline/tess_stacks.png)

*2010 WD81 in three TESS sectors. Each panel is a month of images added along the object's path; it is too
faint to see in any one image. The figure computes each stack again around the refined position, so a
significance can differ in the last digit from the table's (15.2 against 15.1 in Sector 59). The pale lobes
on either side are where the template subtracted the object from itself.*

## From TESS to an orbit

Each row is one or more outputs of [astra.yaml](astra.yaml), each made by one script in `src/`. The results
are in `results/baseline/`.

| | Output | What it is |
|---|---|---|
| 1 | `tess_s19` | TESS Sector 19, camera 1, CCD 4 (December 2019): 1,155 full-frame images as a cube of one-hour frames |
| 2 | [`s19_detections`](results/baseline/s19_detections.csv) | Blind shift-and-stack search of the detector, along 18,000 to 24,000 paths for each 256-pixel tile. It keeps the catalogued objects it recovers, (84922) 2003 VS2 and (19521) Chaos, and one detection that matches none, passes the cuts and would be brighter than H = 4.5 at any distance its motion allows. |
| 3 | [`candidate`](results/baseline/candidate.json) | That detection, as the start of a track. Its motion is that of a bound orbit only at 52 to 65 au |
| 4 | [`s59_prediction`](results/baseline/s59_prediction.json) | Where the orbits with that motion, up to the escape speed, put the object in Sector 59, three years later: a strip of one detector |
| 5 | `tess_s59`, [`s59_detections`](results/baseline/s59_detections.csv) | The same search on that strip. It returns 5 detections. |
| 6 | [`s59_link`](results/baseline/s59_link.json) | One detection fits an orbit with the candidate, and no other does |
| 7 | [`s73_prediction`](results/baseline/s73_prediction.json), `tess_s73`, [`s73_detections`](results/baseline/s73_detections.csv) | Sector 73, a year later, where the two-epoch orbit predicts the object to a few pixels. It returns 4 detections. |
| 8 | [`tess_orbit`](results/baseline/tess_orbit.json), [`tess_stacks`](results/baseline/tess_stacks.png) | Orbit from the three TESS detections, and the figure above |
| 9 | [`ztf_exposures`](results/baseline/ztf_exposures.csv), [`ztf_cutouts`](results/baseline/ztf_cutouts.fits) | ZTF difference images along that orbit, 2018 to 2025. 1,109 exposures cover the predicted position, and 431 of them give a usable cutout. |
| 10 | [`ztf_first_detections`](results/baseline/ztf_first_detections.csv), [`tess_ztf_orbit`](results/baseline/tess_ztf_orbit.json), [`ztf_detections`](results/baseline/ztf_detections.csv) | The object in stacks of 40 days of ZTF images, the orbit refitted with those positions, and the stacks again along the refined orbit. 7 windows show it in the first pass and 15 in the second. |
| 11 | [`ps1_detections`](results/baseline/ps1_detections.csv) | The object in single Pan-STARRS1 exposures: catalogue detections near the refined orbit's prediction that fit one orbit with the TESS and ZTF positions. 25 detections on 14 nights, from 2010 November 10 to 2014 December 3. |
| 12 | [`orbit`](results/baseline/orbit.json), [`ps1_cutouts`](results/baseline/ps1_cutouts.png) | N-body fit to all of these positions. 43 positions over 14.4 years. The figure below shows each Pan-STARRS1 exposure around the orbit's position. |
| 13 | [`absolute_magnitude`](results/baseline/absolute_magnitude.json) | H_V = 3.73 ± 0.06 from the Pan-STARRS1 g and r magnitudes, and the colours |
| 14 | [`identification`](results/baseline/identification.csv) | The fitted orbit against the positions the Minor Planet Center published for 2010 WD81. All 23 ground-based positions lie within 0.3″ of it. |

![2010 WD81 in each of the Pan-STARRS1 exposures it was found in](results/baseline/ps1_cutouts.png)

*2010 WD81 in the 25 Pan-STARRS1 exposures, 2010 to 2014. Here the object is in single exposures, and
each panel is centred on where the fitted orbit puts it at that time. In the first two it lies at the edge
of a gap between detectors. The images are smoothed for display.*

## The orbit

Barycentric osculating elements at JD 2460000.5 (ecliptic J2000), from
[`orbit.json`](results/baseline/orbit.json), next to those that Han et al. give for TESS TNO-2 in the same
frame and at the same epoch:

| | This analysis | Han et al. |
|---|---|---|
| Semi-major axis (au) | 62.638 ± 0.007 | 62.645 ± 0.020 |
| Eccentricity | 0.45096 ± 0.00009 | 0.45106 ± 0.00017 |
| Inclination (deg) | 16.40041 ± 0.00008 | 16.40040 ± 0.00010 |
| Perihelion distance (au) | 34.391 | 34.388 ± 0.006 |
| H_V | 3.73 ± 0.06 | 3.6 |

The period is 495 years. The fit has 43 positions from 2010 November 10 to 2025 March 23: 25 from
Pan-STARRS1 (rms 0.14″ in right ascension and 0.08″ in declination), 15 from ZTF stacks (0.59″, 0.32″)
and 3 from TESS stacks (1.7″, 3.1″).

The orbit in the circular is heliocentric, at JD 2461200.5, from 29 positions between 2010 and 2023:
a = 63.219 au, e = 0.45266, i = 16.3846°. At that epoch this fit has a = 63.191 ± 0.007 au,
e = 0.45230 ± 0.00009, i = 16.3845°. The circular gives no uncertainties; its orbit has uncertainty
parameter U = 6, and after 2014 it rests on the six TESS positions alone, where this fit also has the ZTF
stacks. The semi-major axes differ by 0.028 au, 4 times the formal uncertainty of this fit.

## The absolute magnitude

H_V = 3.73 ± 0.06, from the magnitudes the Pan-STARRS1 catalogue gives for the 25 detections
([`absolute_magnitude.json`](results/baseline/absolute_magnitude.json), made by
[`absolute_magnitude.py`](src/absolute_magnitude.py)):

1. Each PSF magnitude m is reduced to 1 au from the Sun and from the Earth, m − 5 log₁₀(r Δ). The
   distances r and Δ at the time of the exposure are from the fitted orbit; r went from 59.7 to 61.2 au.
2. The reduced magnitudes of each filter are averaged, weighted by their uncertainties (0.05 mag at least):

   | Filter | Detections | Mean reduced magnitude |
   |---|---|---|
   | g | 3 | 4.00 ± 0.11 |
   | r | 7 | 3.48 ± 0.05 |
   | i | 10 | 3.27 ± 0.04 |
   | z | 5 | 2.98 ± 0.08 |

3. V comes from g and r with the relation of Tonry et al. (2012), V = r + 0.006 + 0.474 (g − r), which gives
   H_V = 3.73. The uncertainty is from those of the two means and the 0.012 mag scatter of the relation.

The colours are g − r = 0.53 ± 0.12 and r − i = 0.21 ± 0.06. No correction is made for phase
angle, which was 0.52° on average; a coefficient of 0.14 mag per degree would make H_V 0.07 mag brighter
(the decision `phase_coefficient`). For an albedo of 0.11 this is a body about 720 km across.

The catalogue has the object only in the exposures where it was detected. Near the detection threshold
those are the ones where noise made it brighter, so the value errs on the bright side, in g most of all.

The Minor Planet Center's circular gives H = 3.44, derived from the magnitudes reported with the positions;
Han et al. give 3.6.

## How this differs from the original search

The same, checked against the session's files:

- the search code and its settings, which the session fixed with tests on injected sources before it
  searched the sky;
- the list of catalogued objects, which is the file the session downloaded that day;
- the peaks of the Sector 19 search above its threshold, in the same order and at the same pixels;
- the detections linked in Sectors 59 and 73, and the orbit from the three sectors (a = 63.1 au, e = 0.449);
- the 431 ZTF exposures;
- the 25 Pan-STARRS1 detections, by their catalogue identifiers.

Different:

| | The session, November 9 | This repository | What it changes |
|---|---|---|---|
| Fields searched | 18 detector-sectors queued along the northern Milky Way; the object was on the fourth | That one detector | Nothing here; what the others returned is not in this repository |
| Checks for known objects | The Minor Planet Center's list of distant objects, then JPL's identification service and the Minor Planet Center's isolated tracklets | The same list | The same two catalogued objects are identified |
| Choosing the candidate | Read from a table ranked by H, then an image and a JPL query | A rule: brighter than H = 4.5 at every distance its motion allows | The same detection |
| TESS magnitudes | Tied to (470443) 2007 XV50, found on the neighbouring detector | Tied to (84922) 2003 VS2 and (19521) Chaos, on this one | 0.3 mag brighter here |
| Sector 59 | Six tiles set by hand, six detections | The four tiles the predicted positions fall on, 5 detections | The 5 are the same; the sixth, at 6.6, was not the linked one |
| Linking the sectors | After two methods that failed, a fit to the strongest detection | The same kind of fit for every detection | χ² of 0.05 and 2.23 then, 0.04 and 2.2 here; that all others fail is new |
| Significance in the three sectors | 17.5, 15.1, 11.9 | 17.6, 15.1, 11.9 | The search's own value, 13.59 in Sector 19, is identical; the refined one differs in the third digit |
| ZTF windows with the object | 9, then 17 | 7, then 15 | See the notes |
| Pan-STARRS1 match | Within 1.3″ of the prediction | A joint refit of the orbit | The same 25 detections; the radius would keep 21 with the prediction here |
| Final orbit | The session's own integrator, 45 positions: a = 63.029 ± 0.007 au | layup, 43 positions: a = 63.037 ± 0.007 au | About 1σ (heliocentric, JD 2457000.5) |
| H_V | 3.73 ± 0.08, reported as 3.70 ± 0.10 | 3.73 ± 0.06 | The session's formula counted the error in r twice |

Not repeated here: the tests on injected sources, the looks at images, and the checks against JPL's
catalogue and the isolated tracklets. Where `astra.yaml` gives a number from them, it is quoted from the
session's log.

Three times the session changed course on what it found, and `astra.yaml` keeps each as a decision:

- On the detector searched just before this one, a detection at a significance of 11 would have been a
  body between Pluto and Eris in size. Its image showed a streak beside a saturated star. The session added
  a cut on the shape of a detection, minutes before this detector's detections were ranked (`point_likeness`).
- Linking Sector 59 took three attempts. Solving for the orbit from the two positions gave a hyperbola,
  and a grid of bound orbits missed by 95″. A fit to positions and motions together worked (`linking`).
- The first ZTF stacks, over whole observing seasons, showed nothing, and neither did a search over orbits
  drawn from the fit. Stacks over a month at a time did (`ztf_stack`).

## Reading it with ASTRA

```
uv sync
uv run astra validate
uv run astra status
uv run astra view baseline
```

`astra validate` checks `astra.yaml` against the specification (astra-spec 0.1.0, with astra-tools 0.3.0).
`astra status` checks every result against its record, and the evidence of every finding.
`astra view baseline` prints each command with the choices of the one universe filled in.

`astra.yaml` names thirteen decisions. Each has the option taken and the ones set aside with the reason,
and a tag for when it was made:

- `before-discovery` (five): the template lag, cotrending, the width of the matched filter, how
  significance is measured and which paths are searched. The session settled these with tests on injected
  sources before it searched the sky.
- `during-search` (two): the cut on shape and the ZTF windows, above.
- `reconstruction` (six): choosing the candidate, where to search in the later sectors, linking, the
  Pan-STARRS1 match, the orbit fitter and the phase correction. These were made on December 15, and each
  has the session's own way as the option set aside.

There is one universe, `baseline`: the reconstruction of the discovery search. To run an option that was
set aside and is implemented (the fixed lag, the wide kernel, the phase coefficient), add a universe that
selects it, commit, and run `uv run python run.py`; its results go to `results/<universe>/`.

`astra.yaml` ends with seven findings. Each states one thing the analysis concludes and cites the result it
rests on, down to the row of a table where that helps.

The three TESS cubes are 10 GB each and are not in git. Their records are, so `astra status` shows them as
unchanged, with their bytes absent. The download and the search have each been run more than once: the
Sector 19 cube came out with the same hash every time, and the Sector 59 table with the same bytes.

The quotes behind the prior insights can be checked against the papers they cite:

```
uv run astra paper add 10.48550/arXiv.2610.40106 --version 1
uv run astra paper add 10.48550/arXiv.2010.13791 --version 4
uv run astra paper add 10.48550/arXiv.2611.18452 --version 1
uv run astra validate --verify-evidence
```

## Running it

```
uv sync
uv run layup bootstrap
uv run python run.py
```

[run.py](run.py) is the runner. It builds what is missing or stale, in order, from a clean checkout of one
commit, and writes the records. In a fresh clone nothing is missing or stale except the bytes of the three
cubes, so it runs nothing. `uv run python run.py tess_s19` downloads that cube again; if its bytes are no
longer the recorded ones, the next `uv run python run.py` builds again what reads it.

A result is stale when `astra.yaml` declares its recipe differently or when what the recipe reads has other
bytes. The code is recorded, by its commit, and not compared: after editing a script, delete its result and
the record of the same name under `.astra/records/`, and run again.

A full run takes two to two and a half hours on 12 cores, with 64 GB of memory and 45 GB of free
disk. It downloads 400 GB of TESS full-frame images from the public archive at MAST without keeping them,
and queries JPL Horizons, IRSA (ZTF) and MAST (Pan-STARRS1). `layup bootstrap` downloads the ephemeris
files (1.4 GB) of [layup](https://github.com/Smithsonian/layup), which fits the final orbit. The archives
have outages; a run that stops can be started again, and continues with what is missing. The session took
longer to reach its orbit, seven and a half hours: it wrote and tested the search first, and went through
three other detectors before this one.

## Notes

- The table of Sector 19 has what the search keeps: the catalogued objects it recovers and what passes
  its cuts and the limit on H. Its other peaks are not listed and were not vetted. The tables of
  Sectors 59 and 73 list every peak above the threshold in the strip searched; the ones that do not link
  to the object were not vetted either.
- The ZTF stacks give a position in 7 windows and then in 15 here, and gave 9 and then 17 in the
  session, from the same exposures. A stack leaves out any pixel beyond 3.5σ in a single exposure, which
  is meant for what stars leave behind and also takes out the object where it is that bright. Cutouts
  centred a tenth of an arcsecond differently put a few of its exposures on the other side of that cut.
  In 12 of the 15 windows the peak is within 0.5″ of the refined orbit's prediction. The second
  pass is not independent of the first, whose windows the refined orbit was fitted to.
- The ZTF and TESS positions come from stacks, not from single exposures, and the uncertainties are formal.
- The magnitudes in the TESS tables are rough: they rest on two catalogued objects.
- Confirmations in images from Subaru and the Isaac Newton Telescope, and the positions measured for the
  Minor Planet Center, came after the search and are not part of this analysis. Only the last step uses the
  [MPC observations](ACKNOWLEDGMENTS.md#minor-planet-center-data) to check the orbit. The blog post's "about four times the precision" of the MIT team's
  first orbit is for the two groups' measurements combined, those from Subaru and the Isaac Newton
  Telescope included; the table above is this analysis alone.

Data: TESS full-frame images (NASA; MAST at STScI), ZTF (IRSA), Pan-STARRS1 DR2 (MAST), the Minor Planet
Center's orbit catalogue and observations, and JPL Horizons. The stacking of TESS images follows Han et al.
([arXiv:2610.40106](https://arxiv.org/abs/2610.40106)); Rice & Laughlin
([arXiv:2010.13791](https://arxiv.org/abs/2010.13791)) searched this sector blind before, along the paths
of objects at 70 to 800 au; this one, at 58 au, moves along a path they did not try.

The code is under the [MIT license](LICENSE). See [Acknowledgments](ACKNOWLEDGMENTS.md) for the data sources and terms.

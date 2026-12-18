# Archival detection of 2010 WD81

In November 2026, Nolan Koblischke asked Claude to conduct a blind search for dwarf-planet candidates beyond Neptune using archival images from the Transiting Exoplanet Survey Satellite (TESS). The search identified a moving source in TESS Sector 19 (November–December 2019). This reconstruction traces the source, now designated 2010 WD81, over [{astra:value col=value where="id=arc" sig=3}`outputs.orbit_and_magnitude` years](#tbl-orbit) of observations.

The analysis adapted a {astra}`shift-and-stack method <prior_insights.shift_and_stack>` from an earlier TESS study by Te Han and colleagues. In a parallel survey of eight years of TESS data, the same group independently detected 2010 WD81 in Sectors 19, 59, and 73 and reported it as {astra}`TESS TNO-2 <prior_insights.independent_discovery>`.

## Detection in TESS images

2010 WD81 was too faint to detect in individual TESS exposures. For each trial trajectory, the search shifted the sky-subtracted images to align the predicted positions of a moving source and combined them with inverse-variance weights. For the correct trajectory, the signal accumulates at a single position in the stack. Since the motion was unknown, the search tested {astra}`18,000–24,000 trajectories <decisions.motion_grid>` in each 256 × 256 pixel region of Sector 19. [Figure 1](#fig-tess) shows the stacks at the three TESS epochs.

:::{astra} outputs.tess_stacks
:label: fig-tess
:caption: TESS stacks for Sectors 19, 59, and 73. The colour scale gives the local significance in units of σ for a point source following the fitted trajectory at each spatial offset. The central peak corresponds to 2010 WD81. The pale regions on either side result from partial subtraction of the moving source in the sky template.
:::

The trajectories were those of {astra}`bound, prograde orbits <decisions.motion_grid.bound_orbits>` at distances of 28 to 160 au. {astra:cite:t}`prior_insights.parallax_search` searched the same sector for objects at 70 to 800 au, along straight paths with the lengths that parallax gives circular orbits. That is {astra}`a good approximation <decisions.motion_grid.parallax_only>` at those distances. For brighter objects nearer than 70 au, the {astra}`object's own motion <prior_insights.orbital_motion_matters>` and the eccentricity of its orbit change the path by several pixels over a sector.

:::{astra} decisions.motion_grid
:::

Three settings of the image processing were fixed before the search, in tests on injected sources. The sky template for each image came from {astra}`images taken 0.2 to 2 days earlier and later <decisions.template_lag>`, with the lag scaled to the speed of the trajectory: a template from closer in time leaves less of the stars, and one from too close removes the moving source as well. {astra}`Removing shared trends as principal components <decisions.cotrending.pca>` was dropped, because the components absorbed the flux of the sources along with the trends: the mean significance of 32 injected sources fell from 5.6σ to between 3.4σ and 3.9σ. The {astra}`matched filter <decisions.stack_kernel>` was a Gaussian with a standard deviation of 0.55 pixel, narrower than the point-spread function: the mean significance of the injected sources fell from 4.8σ to 3.0σ as the filter widened from 0.7 to 1.1 pixels.

On CCD 4 of Camera 1 in Sector 19, the {astra}`local detection significance <decisions.significance>` of 2010 WD81 was [{astra:value col=z_ref where="x=385 y=1734" sig=3}`outputs.s19_detections`σ](#tbl-sector19), comparable to the [{astra:value col=z_ref where="x=1174 y=229" sig=3}`outputs.s19_detections`σ](#tbl-sector19) measured for the known trans-Neptunian object (19521) Chaos. Following {astra:cite:t}`prior_insights.control_tracks`, the noise scale σ was estimated from the scatter in the detection statistic along the same trajectory at nearby positions. The {astra}`formal signal-to-noise ratio <decisions.significance.formal>` from the pixel variances overstates a detection, because the noise left by stars is correlated in time: in a first test on the known object 2026 ED138 it was about seven times the measured one. These local significances do not include a correction for the number of trajectories tested.

In the original search, an 11σ peak on CCD 3 passed the initial selection criteria. The stacked image showed a streak extending along a detector row beside a saturated star. To reject such artifacts, Claude added a {astra}`compactness criterion <decisions.point_likeness>` before ranking the detections on CCD 4.

The test sampled the stack at eight equally spaced angles at each of two radii, 4 and 6 pixels from the peak. A detection passed if none of the 16 samples exceeded half the peak signal. For 2010 WD81, the largest off-peak signal was [{astra:value col=compact where="x=385 y=1734" sig=2}`outputs.s19_detections`](#tbl-sector19) times the peak signal.

:::{table} Detections retained in the Sector 19 reconstruction. The distance intervals assume bound, prograde orbits. The off-peak fraction is the largest of the 16 samples divided by the peak signal.
:label: tbl-sector19

| Object | Significance | Off-peak fraction | Distance (au) |
| :--- | ---: | ---: | ---: |
| (84922) 2003 VS2 | {astra:value col=z_ref where="x=684 y=711" sig=3}`outputs.s19_detections`σ | {astra:value col=compact where="x=684 y=711" sig=2}`outputs.s19_detections` | {astra:value col=d_min where="x=684 y=711" sig=2}`outputs.s19_detections`–{astra:value col=d_max where="x=684 y=711" sig=2}`outputs.s19_detections` |
| (19521) Chaos | {astra:value col=z_ref where="x=1174 y=229" sig=3}`outputs.s19_detections`σ | {astra:value col=compact where="x=1174 y=229" sig=2}`outputs.s19_detections` | {astra:value col=d_min where="x=1174 y=229" sig=2}`outputs.s19_detections`–{astra:value col=d_max where="x=1174 y=229" sig=2}`outputs.s19_detections` |
| 2010 WD81 | {astra:value col=z_ref where="x=385 y=1734" sig=3}`outputs.s19_detections`σ | {astra:value col=compact where="x=385 y=1734" sig=2}`outputs.s19_detections` | {astra:value col=d_min where="x=385 y=1734" sig=2}`outputs.s19_detections`–{astra:value col=d_max where="x=385 y=1734" sig=2}`outputs.s19_detections` |
:::

Of the three {astra}`retained detections <outputs.s19_detections>`, {astra}`only 2010 WD81 lacked a counterpart <findings.blind_detection>` in the {astra}`Minor Planet Center catalogue of distant objects <inputs.mpc_distant>` at the time of the search.

## Linking the TESS detections

The apparent motion in 2019 constrained the distance to [{astra:value col=d_min where="x=385 y=1734" sig=2}`outputs.s19_detections`–{astra:value col=d_max where="x=385 y=1734" sig=2}`outputs.s19_detections` au](#tbl-sector19) for a bound, prograde orbit. Propagating the allowed orbits to December 2022 restricted the {astra}`search region <decisions.follow_up_region>` to a narrow strip on one TESS detector.

A common orbit must reproduce both the position and the apparent motion at each epoch. In the original search, solving for the distance and radial velocity that connected the 2019 and 2022 positions yielded a hyperbolic orbit. A grid search restricted to bound orbits left a residual of 95 arcseconds in declination. A {astra}`joint fit to the positions and angular velocities <decisions.linking>` allowed the 2019 angular velocity to vary within its measurement uncertainty and yielded a bound orbit.

The resulting orbit predicted the position in December 2023 to within a few TESS pixels. The reconstruction tested {astra}`all five detections <outputs.s59_detections>` in the 2022 search region and {astra}`all four <outputs.s73_detections>` in 2023. At each epoch, {astra}`only one detection <findings.tess_recovery>` was consistent with the earlier observations.

## Recovery in ground-based surveys

The orbit derived from TESS predicted the position of 2010 WD81 in Zwicky Transient Facility (ZTF) images with an uncertainty of several arcseconds. The initial {astra}`season-long stacks <decisions.ztf_stack>` yielded no detection because the prediction error changed over the season, smearing the signal. Over shorter intervals the offset remained nearly constant, so the source appeared as a point displaced from the predicted position.

:::{astra} decisions.ztf_stack
:::

In the reconstruction, {astra}`seven detections in 40-day stacks <outputs.ztf_first_detections>` constrained the orbit further. Stacking the images again along the revised trajectory yielded {astra}`15 positions in 30-day intervals <findings.ztf_stacks>` from November 2018 to March 2025.

Extrapolating the revised orbit back to 2010 allowed a search of the Pan-STARRS1 catalogue. A {astra}`joint fit <decisions.ps1_match>` to the TESS, ZTF, and candidate Pan-STARRS1 positions identified {astra}`25 individual detections on 14 nights <findings.ps1_single_exposures>` between 2010 and 2014 ([Figure 2](#fig-ps1)). The earliest detection, on 2010 November 10, had a $g$-band magnitude of [{astra:value col=mag where="obsTime=55510.6120246" sig=4}`outputs.ps1_detections`](https://github.com/NolanKoblischke/dwarf-planet-archival-search/blob/bef86d039af99136d5b7aa186ef84848baff7a8b/results/baseline/ps1_detections.csv).

:::{astra} outputs.ps1_cutouts
:label: fig-ps1
:caption: Individual Pan-STARRS1 exposures of 2010 WD81 in chronological order. Each panel is 20 arcseconds across, with north up and east to the left. The ticks mark the position predicted by the fitted orbit. The first two exposures place the source near a detector gap. The images have been smoothed for display.
:::

## Orbit and absolute magnitude

The {astra}`final fit <decisions.orbit_fit>` used [{astra:value col=value where="id=positions"}`outputs.orbit_and_magnitude` positions spanning {astra:value col=value where="id=arc" sig=3}`outputs.orbit_and_magnitude` years](#tbl-orbit). This arc covers about 3% of the estimated orbital period of [{astra:value col=value where="id=period" sig=3}`outputs.orbit_and_magnitude` years](#tbl-orbit). The {astra}`fitted barycentric semimajor axis <findings.fourteen_year_orbit>` at epoch JD 2460000.5 is [{astra:value col=value where="id=a" sig=5}`outputs.orbit_and_magnitude` ± {astra:value col=uncertainty where="id=a" sig=1}`outputs.orbit_and_magnitude` au](#tbl-orbit), consistent with the value of $62.645 \pm 0.020$ au reported by {astra:cite:t}`prior_insights.independent_discovery` for TESS TNO-2.

Four observations from the Isaac Newton Telescope on 2014 August 30 provide an independent check. The {astra}`predicted positions <findings.now_called_2010_wd81>` agree {astra}`to within 0.3 arcseconds <outputs.identification>` with all four measurements, none of which entered the fit. The Minor Planet Center published {astra}`these positions <inputs.mpc_observations>` in the [discovery circular](https://www.minorplanetcenter.net/mpec/K26/K26XG2.html) assigning the designation 2010 WD81.

The Pan-STARRS1 {astra}`catalogue photometry <findings.catalogue_h_v>` in the $g$ and $r$ bands, corrected for heliocentric and geocentric distance, yields an absolute magnitude of [$H_V$ = {astra:value col=value where="id=h_v" sig=3}`outputs.orbit_and_magnitude` ± {astra:value col=uncertainty where="id=h_v" sig=1}`outputs.orbit_and_magnitude`](#tbl-orbit) with {astra}`no phase correction <decisions.phase_coefficient>`; a {astra}`linear phase coefficient of 0.14 mag per degree <decisions.phase_coefficient.linear_0p14>` would brighten it by about 0.07 mag. Near the detection threshold, positive noise fluctuations favour inclusion in the catalogue and may bias this estimate towards brighter magnitudes.

:::{astra} outputs.orbit_and_magnitude
:label: tbl-orbit
:caption: Orbit and absolute magnitude of 2010 WD81. The elements are barycentric and osculating at the epoch given, in the ecliptic frame of J2000. The period follows from the semimajor axis by Kepler's third law.
:::

At fixed albedo, larger objects reflect more sunlight. The search therefore used a brightness threshold of $H_V < 4.5$ to identify dwarf-planet candidates. The [diameter inferred from absolute magnitude](https://cneos.jpl.nasa.gov/tools/ast_size_est.html) depends on the geometric albedo, which these observations do not constrain. The photometry alone cannot establish the size or shape of 2010 WD81.

## About this reconstruction

This reconstruction uses the code and log from the November 2026 search. It repeats the blind search only on the detector where 2010 WD81 was found. The original search selected the candidate by inspecting a ranked table and images, then tested the strongest detection in each later TESS field. The reconstruction applies an explicit {astra}`brightness criterion <decisions.candidate_selection>` and tests every unidentified detection in the later search regions. The [comparison with the original search](https://github.com/NolanKoblischke/dwarf-planet-archival-search/blob/bef86d039af99136d5b7aa186ef84848baff7a8b/README.md#how-this-differs-from-the-original-search) documents the differences.

[ASTRA record](https://github.com/NolanKoblischke/dwarf-planet-archival-search/blob/bef86d039af99136d5b7aa186ef84848baff7a8b/astra.yaml) · [Code and results](https://github.com/NolanKoblischke/dwarf-planet-archival-search/tree/bef86d039af99136d5b7aa186ef84848baff7a8b) · [Discovery account](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data)

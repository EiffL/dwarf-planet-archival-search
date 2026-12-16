# Finding 2010 WD81 in the archives

In November 2026, Nolan Koblischke asked Claude to search for a dwarf-planet candidate beyond Neptune. The first clue came from TESS images taken in 2019. Following the object forward to 2022 and 2023 eventually led back to a single exposure taken in **2010**.

The search adapted {astra}`a stacking method <prior_insights.shift_and_stack>` from an earlier study by Te Han and colleagues. That team found the same object in parallel in their own survey and reported it as {astra}`TESS TNO-2 <prior_insights.independent_discovery>`.

:::{astra} outputs.tess_stacks
:label: fig-tess
:caption: The dark blue spot in each panel is 2010 WD81. Shifting a month of TESS images along the object's path before adding them together brings out a signal too faint to see in any one exposure.
:::

In the reconstructed search, the new source had a {astra}`local detection significance <decisions.significance>` of {astra:value col=z_ref where="x=385 y=1734" sig=3}`outputs.s19_detections`σ, almost identical to the {astra:value col=z_ref where="x=1174 y=229" sig=3}`outputs.s19_detections`σ measured for the known object Chaos. But a strong signal alone could be misleading.

## A streak or a point?

On the previous detector, a promising signal turned out to be a streak beside a saturated star. Minutes before ranking the detections on the next detector, Claude added a {astra}`shape test <decisions.point_likeness>`. At 16 locations four to six pixels from the centre, the signal could be at most half the peak. For 2010 WD81, the strongest of those samples was only {astra:value col=compact where="x=385 y=1734" sig=2}`outputs.s19_detections` times the peak.

The object matched nothing in the {astra}`catalogue of distant objects <inputs.mpc_distant>`. Its motion allowed a bound, prograde orbit at distances of {astra:value col=d_min where="x=385 y=1734" sig=2}`outputs.s19_detections` to {astra:value col=d_max where="x=385 y=1734" sig=2}`outputs.s19_detections` au. That narrowed the search three years later to a strip of one detector.

## An orbit from three visits

The first attempt to connect the 2019 and 2022 positions gave a hyperbola. A grid of bound orbits missed by 95 arcseconds. The {astra}`successful fit <decisions.linking>` used both positions and apparent motions, allowing the first motion to vary within its uncertainty. A third visit in 2023 put the orbit to another test. In the reconstruction, {astra}`only one detection in each later sector fit <findings.tess_recovery>`.

The Zwicky Transient Facility (ZTF) had photographed the same sky. Adding up {astra}`whole observing seasons <decisions.ztf_stack.seasons>` blurred the object away because the error in the predicted path changed over time. Over a month, the error stayed nearly constant. The object could appear a few arcseconds off centre and still add up to a sharp peak.

:::{astra} decisions.ztf_stack
:::

## Looking back to 2010

The ZTF stacks yielded {astra}`15 positions <findings.ztf_stacks>` in the reconstruction. The refined orbit led to **25 individual exposures on 14 nights** in the Pan-STARRS1 archive. The {astra}`earliest match <decisions.ps1_match>`, on 10 November 2010, was a source of magnitude {astra:value col=mag where="obsTime=55510.6120246" sig=4}`outputs.ps1_detections` in the $g$ band.

:::{astra} outputs.ps1_cutouts
:label: fig-ps1
:caption: One Pan-STARRS1 exposure per panel, ordered by date. The ticks mark the fitted position. The object lies near a detector gap in the first two exposures. The images are smoothed for display.
:::

The {astra}`catalogue photometry <findings.catalogue_h_v>` gives an absolute magnitude of $H_V = 3.73 \pm 0.06$ without a phase correction. Near the detection limit, noise can lift a faint object into the catalogue and bias the estimate toward brighter values.

## A check on the orbit

The {astra}`final fit <decisions.orbit_fit>` used 43 positions from the three surveys. Together they cover only a small fraction of the object's estimated 495-year orbit.

:::{astra} findings.fourteen_year_orbit
:show: claim
:::

The Minor Planet Center later published four positions from the Isaac Newton Telescope that were never used in the fit. The {astra}`predicted positions <findings.now_called_2010_wd81>` agreed with all four to within **0.3 arcseconds**. The [discovery circular](https://www.minorplanetcenter.net/mpec/K26/K26XG2.html) gave the object its designation, 2010 WD81.

## About this reconstruction

This reconstruction covers the detector where the object was found. It applies a {astra}`brightness rule <decisions.candidate_selection>` where the original search inspected a ranked table, and tests every candidate in the later TESS fields. The [comparison with the original search](https://github.com/NolanKoblischke/dwarf-planet-archival-search/blob/bef86d039af99136d5b7aa186ef84848baff7a8b/README.md#how-this-differs-from-the-original-search) details the differences.

[ASTRA record](https://github.com/NolanKoblischke/dwarf-planet-archival-search/blob/bef86d039af99136d5b7aa186ef84848baff7a8b/astra.yaml) · [Code and results](https://github.com/NolanKoblischke/dwarf-planet-archival-search/tree/bef86d039af99136d5b7aa186ef84848baff7a8b) · [Discovery account](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data)

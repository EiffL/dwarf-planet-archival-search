# Archival detection of 2010 WD81

[![ASTRA validity](https://github.com/NolanKoblischke/dwarf-planet-archival-search/raw/astra-badges/validity.svg)](https://github.com/NolanKoblischke/dwarf-planet-archival-search/actions/workflows/astra.yml)

A reconstruction of the [search that found the dwarf-planet candidate 2010 WD81](https://www.anthropic.com/research/new-dwarf-planet-hidden-in-public-data) in public telescope archives, from one detector of TESS to an orbit over 14.4 years, written as an [ASTRA](https://astra-spec.org/) analysis.

**[Read the write-up](https://mystviewer.org/NolanKoblischke/dwarf-planet-archival-search)**, rendered from this repository by [MyST Viewer](https://mystviewer.org). Its numbers are read from the results, and its links open the decisions, findings and results of the record.

## What is here

| | |
|---|---|
| [`index.md`](index.md) | The write-up, in [MySTRA](https://github.com/astra-project/MySTRA) |
| [`astra.yaml`](astra.yaml) | The record: every result with the command that makes it, the choices behind it, the findings and the literature they rest on |
| [`src/`](src/) | The code, one script for each result |
| [`results/`](results/), [`.astra/records/`](.astra/records/) | The results, and for each one how it was made |
| [`data/mpc/`](data/mpc/) | The two files of the Minor Planet Center that the analysis reads |

## Check it and run it

```bash
uv run astra validate            # the record holds to the specification
uv run astra status              # each result still matches its record
uv run python run.py             # build every result that is missing or stale
uv run python run.py orbit       # or one output, and what it needs
myst start                       # the write-up on this machine, with mystmd installed
```

[`run.py`](run.py) runs each recipe in the environment of `uv.lock` and writes its record. The three TESS cubes are 10 GB each and are not in git: it downloads the images and builds them again. The orbit fit needs the ephemeris files of layup, which `layup bootstrap` downloads once.

The code is under the [MIT license](LICENSE). The surveys and services the analysis draws on are named in the [acknowledgments](ACKNOWLEDGMENTS.md).

# simc

Simulates the surface clutter that planetary sounding radars record, on Mars, the Moon, Earth and other bodies.

![SHARAD radar image of Olympus Mons above its clutter simulation](docs/s_00168902.png)

*Orbit 1689, observation 02, climbing Olympus Mons. Above: what the SHARAD radar recorded. Below: what simc
predicts from the shape of the surface alone. Each image has its own contrast and covers 97 microseconds from
top to bottom.*

## Why simulate clutter

A sounding radar looks for layers below the ground. It can tell how far away an echo is, but not which
direction it came from. An echo from a crater wall to the side can arrive at the same time as one from a buried
layer, and look like it.

simc works out when the surface alone should echo. If an echo in the radar image is also in the simulation,
the surface explains it. If it is missing from the simulation, it may come from below the ground.

The **timing** of the echoes is physical. Their **brightness** is a rough guide, because the model has no surface
roughness, material or radar processing in it. Do not subtract a simulation from a radar image.

## Quick start

Install [uv](https://docs.astral.sh/uv/), then:

```sh
git clone https://github.com/oconnellj2/clutter-simulator
cd clutter-simulator
uv run simc run s_00168901
```

This downloads the track and the terrain from NASA's Planetary Data System (PDS), simulates the observation and
writes images and tables to `output/`. The first run downloads about 130 MB of terrain for each quarter of a
latitude band that the track crosses. Later runs use the cache.

`s_00168901` is orbit 1689, observation 01. SHARAD can record several observations in an orbit. You can find IDs
in the [PDS index](https://pds-geosciences.wustl.edu/mro/mro-m-sharad-5-radargram-v2/mrosh_2101/index/).

With [Nix](https://nixos.org), `nix run . -- run s_00168901` does the same, and `nix develop` opens a shell with
Python, uv and all packages.

## Commands

| Command | What it does |
| --- | --- |
| `simc run ID` | Simulate a SHARAD (`s_00168901`) or MARSIS (`e_08700`) observation |
| `simc CONFIG -n TRACK -d TERRAIN -o FOLDER` | Simulate your own track and terrain |
| `simc fetch ID` | Download the inputs of an observation |
| `simc fetch moon` | Download the global LOLA terrain of the Moon (531 MB) |
| `simc validate ID` | Compare a SHARAD simulation with the one in the PDS |
| `simc cache path\|list\|verify\|clear` | Look after the downloaded files |

Set `SIMC_CACHE` to keep the cache somewhere else.

## Your own data

`CONFIG` is an `.ini` file, or the name of one in [`src/simc/configs`](src/simc/configs). Copy the one closest to
your instrument. These are the settings that matter most:

| Setting | Meaning |
| --- | --- |
| `navfunc` | The format of the track file. [`navigation.py`](src/simc/navigation.py) lists them |
| `navsys` | The coordinate system of the track, as a PROJ string |
| `body` | `mars`, `moon`, `earth`, `ceres` or `europa` |
| `dt`, `traceSamples` | Length of a time sample in seconds, and how many to record |
| `atDist`, `ctDist` | How far to look along and across the track, in meters |
| `atStep`, `ctStep` | Size of the surface facets, in meters |
| `demInterp` | `False`: terrain in steps. `cells`: straight lines between pixels. `True`: a cubic surface |

The terrain can be any raster that GDAL reads, if it has a coordinate system. **Its heights must be above the
ellipsoid of that coordinate system**, not above a geoid or areoid. Track heights must be above the ellipsoid of
`navsys`. simc cannot detect a mistake here, and it moves every echo.

## Outputs

| File | Content |
| --- | --- |
| `combined.img` | Simulated power, 32-bit floats, one row per time sample |
| `combined.png`, `left.png`, `right.png` | Images of the power, in total and from each side of the track |
| `combinedAdj.png` | With more contrast, the point straight below in cyan and the first return in magenta |
| `echomap.png`, `echomapAdj.png`, `echomap.tif` | Where on the ground the echoes come from |
| `nadir.csv`, `firstReturn.csv` | Position, height and time sample of those two points |
| `out.h5`, `fcalc_*.csv` | Range, angles and power of every facet, if `exportFacetsArrayH5` or `exportFacetsArray` is on |
| `simLog.txt` | Settings and warnings of the run |

## Is it right?

The tests compare simc with the original simc on Mars, the Moon and Earth, with the simulations that NASA
archives, and with answers that follow from geometry. [docs/validation.md](docs/validation.md) has the results,
the limits and the open questions.

## Development

```sh
uv sync
uv run pre-commit install
uv run pytest              # no network connection needed
uv run pytest -m network   # compares whole observations with the PDS
```

## History and credits

- **MultiSim and simc** by Michael Christoffersen, with Roberto Aguilar and the TAPIR lab at the University of
  Arizona's Lunar and Planetary Laboratory: [lpl-tapir/simc](https://github.com/lpl-tapir/simc). This repository
  continues that code and keeps its history. [CHANGELOG.md](CHANGELOG.md) lists what changed.
- **The first clutter-simulator** in this repository, by James O'Connell, is at the tag `legacy-multisim`.
- **The method** follows Choudhary, Holt and Kempf (2016), *Surface clutter and echo location analysis for the
  interpretation of SHARAD data from Mars*, IEEE Geoscience and Remote Sensing Letters.
- **Archived simulations**: [MRO SHARAD clutter simulations](https://doi.org/10.17189/nbdh-2k53), PDS Geosciences Node.
- **Terrain and tracks**: MOLA, LOLA, SHARAD and MARSIS teams, through the PDS. Test terrain of Earth: USGS.

If you use simc in a paper, cite the original: [10.5281/zenodo.10595006](https://zenodo.org/doi/10.5281/zenodo.10595006).

MIT license. See [LICENSE.txt](LICENSE.txt).

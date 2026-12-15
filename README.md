# simc

Simulates the surface clutter that planetary sounding radars record, on Mars, the Moon, Earth and other bodies.

![SHARAD radar image of Olympus Mons above its clutter simulation](.github/olympus-mons.png)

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
make run ID=s_00168901
```

This downloads the track and the terrain from NASA's Planetary Data System (PDS), simulates the observation and
writes images and tables to `output/`. The first run downloads about 130 MB of terrain for each map tile that the
track crosses. Later runs use the cache.

`s_00168901` is orbit 1689, observation 01. SHARAD can record several observations in an orbit. You can find IDs
in the [PDS index](https://pds-geosciences.wustl.edu/mro/mro-m-sharad-5-radargram-v2/mrosh_2101/index/).

With [Nix](https://nixos.org) you need nothing else, not even a clone:

```sh
nix run github:oconnellj2/clutter-simulator -- run s_00168901
```

## Commands

`make run` is a shortcut for the first of these. To type `simc` yourself, allow [direnv](https://direnv.net) in this
folder once with `direnv allow`, or run `source .venv/bin/activate` after `make setup`.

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

`CONFIG` is the name of an instrument in [`instruments.toml`](src/instruments.toml), or your own `.toml` file.
To make one, copy the lines of the closest instrument and change them. That file explains the settings.
The `.ini` files of simc 1 also work. [`navigation.py`](src/navigation.py) reads the track formats.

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
| `out.h5`, `fcalc_*.csv` | Range, angles and power of every facet, if `outputs` has `exportFacetsArrayH5` or `exportFacetsArray` |
| `simLog.txt` | Settings and warnings of the run |

## Development

The code in `src/` is installed as the Python package `simc`. `make` lists the commands. The main ones are
`make setup`, `make check` and `make format`.

| Tool | What it does here |
| --- | --- |
| uv | Installs Python and the exact packages in `uv.lock`, and runs every tool |
| make | Names the commands. The pre-commit hooks, CI and Nix call the same ones |
| direnv | Optional. Loads the tools when you enter the folder, from Nix if you have it and otherwise from uv |
| Nix | Optional. `nix develop` opens a shell with everything in `uv.lock`. `make nix` builds and tests it in a sandbox |

CI runs the hooks and tests on Linux and macOS with Python 3.13 and 3.14, the Nix build, and the comparison with the
archive. The comparison also runs every Monday.

## History and credits

- **Simulators**: MultiSim and [simc](https://github.com/lpl-tapir/simc) by Michael Christoffersen, with Roberto Aguilar,
  Brandon S. Tober and the TAPIR lab at the University of Arizona. The first clutter-simulator by James O'Connell. This repository
  continues both and keeps their commits. See the [changelog](CHANGELOG.md).
- **The method** follows Choudhary, Holt and Kempf (2016), *Surface clutter and echo location analysis for the
  interpretation of SHARAD data from Mars*, IEEE Geoscience and Remote Sensing Letters.
- **Archived simulations**: [MRO SHARAD clutter simulations](https://doi.org/10.17189/nbdh-2k53), PDS Geosciences Node.
- **Terrain and tracks**: MOLA, LOLA, SHARAD and MARSIS teams, through the PDS. Test terrain of Earth: USGS.

If you use simc in a paper, cite the original: [10.5281/zenodo.10595006](https://zenodo.org/doi/10.5281/zenodo.10595006).

MIT license. See [LICENSE.txt](LICENSE.txt).

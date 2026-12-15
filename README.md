# Clutter Simulator

Simulates the surface clutter that planetary sounding radars record, on Mars, the Moon, Earth and other bodies.

![Radar image of the north polar ice cap of Mars, colored by what the surface explains](.github/polar-cap.jpg)

*The edge of the north polar ice cap of Mars, seen by the SHARAD radar in orbit 5522. Orange echoes are explained by the
shape of the surface, and blue ones are not. The blue bands on the right are layers of ice below the ground. The orange
lines that cross them look like layers too, but come from slopes beside the track.*

## Why simulate clutter

A sounding radar looks for layers below the ground. It can tell how far away an echo is, but not which
direction it came from. An echo from a crater wall to the side can arrive at the same time as one from a buried
layer, and look like it.

simc works out when the surface alone should echo. If an echo in the radar image is also in the simulation,
the surface explains it. If it is missing from the simulation, it may come from below the ground.

The **timing** of the echoes is physical. Their **brightness** is a rough guide, because the model has no surface
roughness, material or radar processing in it. Do not subtract a simulation from a radar image. Blue
in the overlay is a reason to look closer, not proof of something buried.

## Use it

Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then:

```sh
uv tool install git+https://github.com/oconnellj2/clutter-simulator
simc run s_00552201
```

This downloads everything that it needs, simulates the observation in the picture above, and writes images and tables
to `output/`. The first run downloads about 130 MB of terrain for each map tile that the track crosses. Later runs use
the cache.

| Command | What it does |
| --- | --- |
| `simc find --near 18.6 226` | Find SHARAD observations near a latitude and east longitude. Also takes `--since` and `--until` |
| `simc run ID` | Simulate an observation of SHARAD (`s_00552201`), MARSIS (`e_08700`) or Kaguya (`LRS_SWH_RV20_20080620001958`) |
| `simc CONFIG -n TRACK -d TERRAIN -o FOLDER` | Simulate your own track and terrain |
| `simc fetch ID` | Only download the inputs. `simc fetch moon` gets the terrain of the Moon (531 MB) |
| `simc validate ID` | Compare a SHARAD simulation with the one in NASA's archive |
| `simc cache path\|list\|verify\|clear` | Look after the downloaded files. Set `SIMC_CACHE` to keep them somewhere else |

Kaguya IDs are the file names in [JAXA's archive](https://data.darts.isas.jaxa.jp/pub/pds3/sln-l-lrs-5-sndr-ss-high-v2.0/).
Its images are not focused along the track, so echoes have long tails that the simulation does not show.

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
| `overlay.png` | The real radar image. Orange where the surface explains the echoes, blue where it does not |
| `combined.img` | Simulated power, 32-bit floats, one row per time sample |
| `combined.png`, `left.png`, `right.png` | Images of the power, in total and from each side of the track |
| `combinedAdj.png` | With more contrast, the point straight below in cyan and the first return in magenta |
| `echomap.png`, `echomapAdj.png`, `echomap.tif` | Where on the ground the echoes come from |
| `nadir.csv`, `firstReturn.csv` | Position, height and time sample of those two points |
| `out.h5`, `fcalc_*.csv` | Range, angles and power of every facet, if `outputs` has `exportFacetsArrayH5` or `exportFacetsArray` |
| `simLog.txt` | Settings and warnings of the run |

## Work on the code

```sh
git clone https://github.com/oconnellj2/clutter-simulator
cd clutter-simulator
make setup
make check
```

`make setup` installs everything, and `make check` runs the same checks as CI. `make` lists the rest. `uv run simc`
runs your changed code, or only `simc` if you use [direnv](https://direnv.net). The code in `src/` is installed as the
Python package `simc`. With [Nix](https://nixos.org), `nix develop` replaces `make setup`.

## History and credits

- **Simulators**: MultiSim and [simc](https://github.com/lpl-tapir/simc) by Michael Christoffersen, with Roberto Aguilar,
  Brandon S. Tober and the TAPIR lab at the University of Arizona. The first clutter-simulator by James O'Connell. This repository
  continues both and keeps their commits. See the [changelog](CHANGELOG.md).
- **The method** follows Choudhary, Holt and Kempf (2016), *Surface clutter and echo location analysis for the
  interpretation of SHARAD data from Mars*, IEEE Geoscience and Remote Sensing Letters.
- **Archived simulations**: [MRO SHARAD clutter simulations](https://doi.org/10.17189/nbdh-2k53), PDS Geosciences Node.
- **Terrain, tracks and radar images**: MOLA, LOLA, SHARAD and MARSIS teams, through the PDS. Kaguya LRS team, through
  JAXA's DARTS. Test terrain of Earth: USGS.

If you use simc in a paper, cite the original: [10.5281/zenodo.10595006](https://zenodo.org/doi/10.5281/zenodo.10595006).

MIT license. See [LICENSE.txt](LICENSE.txt).

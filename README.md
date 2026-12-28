# Clutter Simulator

Simulates the surface clutter that subsurface sounding radars record, on Mars, the Moon, Earth and other bodies.
[See how it works](https://oconnellj2.github.io/clutter-simulator), step by step on real observations.

![Radargram of the north polar ice cap of Mars in gray, with the echoes that the surface explains in orange](.github/polar-cap.jpg)

*The north polar ice cap of Mars, in SHARAD observation `s_01294501`. The surface explains the orange echoes, but not the
gray ones. The gray bands inside the cap are layers of ice. The short orange streaks between them look buried, but come
from slopes beside the track.*

## Why simulate clutter

A subsurface sounding radar looks for layers below the ground. It measures how long an echo takes, but not which
direction it came from. A slope to the side can echo at the same time as a buried layer, and look just like it in the
radar image, or radargram. That is surface clutter.

The simulator works out from an elevation model when the surface alone should echo. If an echo in the radargram is also in
the simulation, the surface explains it. If it is not, it may come from below the ground.

- **Travel time is accurate, echo power is approximate.** The model has no surface roughness, composition or radar
  processing in it, so do not subtract a simulation from a radargram.
- **Gray is not proof of something buried.** The elevation model can miss the slope that an echo came from.
- **Orange does not rule out a layer.** A real one can echo at the same time as the surface.

## Get started

It runs on Linux and macOS, with `make` and `git`. Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then:

```sh
git clone https://github.com/oconnellj2/clutter-simulator
cd clutter-simulator
make run s_01294501
```

This installs and downloads everything that it needs, simulates the observation in the picture above, and opens the result.
Every observation gets its own folder, such as `output/s_01294501/`. The first run downloads about 130 MB of terrain for each map tile that the track crosses. Later
runs use the cache.

| Command | What it does |
| --- | --- |
| `make find Olympus Mons` | Find observations of a place on Mars or the Moon, or a glacier in Alaska. Also takes `SINCE=2007` and `UNTIL=2009` |
| `make find NEAR="18.6 226"` | The same for a latitude and east longitude. Add `BODY=moon` or `BODY=earth` for the others, and `WITHIN=100` to search 100 km around |
| `make run ID` | Simulate an observation, and compare it with the real radargram |
| `make simulate CONFIG=… TRACK=… TERRAIN=…` | Simulate your own track and terrain |
| `make fetch ID` | Only download the inputs. `make fetch moon` gets the terrain of the Moon (531 MB) |
| `make validate ID` | Check a simulation: against NASA's own for SHARAD, and against the radargram for the others |
| `make cache` | List the downloads. Also `make cache verify`, `clear` and `path`. Set `SIMC_CACHE` to move them |

These radars work, and none of them needs an account:

| Mission / radar | Where | Example | Good to know |
| --- | --- | --- | --- |
| Mars Reconnaissance Orbiter (MRO) / SHARAD | Mars | `s_01294501` | |
| Mars Express / MARSIS | Mars | `e_08700` | `make find` does not list it. The ID is the orbit number. Sunlight on the upper atmosphere delays the echoes, which is corrected with an estimate from the radar's two frequencies |
| Kaguya (SELENE) / LRS | Moon | `LRS_SWH_RV20_20080620001958` | Not focused along the track, so echoes have long tails that the simulation does not show |
| Operation IceBridge (DHC-3 Otter airplane) / ARES | Alaska | `IRARES1B_20160525-210510` | The overlay uses NASA's preview, with half the resolution. The band right below the surface is mostly the outgoing pulse, not ice. Some recordings do not show the ground |

## Use your own data

`CONFIG` is the name of an instrument in [`instruments.toml`](src/instruments.toml), or your own `.toml` file.
To make one, copy the lines of the closest instrument and change them. That file explains the settings.
The `.ini` files of simc 1 also work. [`navigation.py`](src/navigation.py) reads the track formats. All results go to
`output/`, and their names start with the name of the track file.

The terrain can be any raster that GDAL reads, if it has a coordinate system. **Its heights must be above the
ellipsoid of that coordinate system**, not above a geoid or areoid. Track heights must be above the ellipsoid of
`navsys`. The simulator cannot detect a mistake here, and it moves every echo.

## Outputs

| File | Content |
| --- | --- |
| `overlay.png` | The real radargram in gray, with the echoes that the surface explains in orange |
| `combined.img` | Simulated power, 32-bit floats, one row per time sample |
| `combined.png` | Image of the simulated power, or cluttergram |
| `combinedAdj.png` | The same with more contrast, the point straight below in cyan and the first return in magenta |
| `echomap.png` | Where the echoes come from: the ground along the track, seen from above, with the left side at the top |
| `echomapColored.png` | The same with more contrast. The track is the green line, and the first return is magenta |
| `nadir.csv`, `firstReturn.csv` | Position, height and time sample of those two points |
| `simLog.txt` | Settings and warnings of the run |

More are available for your own instrument. Add their names to its `outputs`: `left` and `right` for each side of the track,
`echomapAdj` for the echo map without color, `echomapGeoref` for one that fits on a map, and `exportFacetsArrayH5` or
`exportFacetsArray` for every single facet.

## Contributing

`make format` fixes the style and reports what it cannot fix, and `make test` runs the tests. Both install what they need, and
a git hook that checks the style on every commit. CI does the same. `make` lists every command.

The code in `src/` is installed as the Python package `simc`, which also has a command of that name with more options. See
`uv run simc run --help`. With [Nix](https://nixos.org), `nix develop` loads the tools, and [direnv](https://direnv.net) does so
when you enter the folder.

Each public archive has one file in [`src/archives/`](src/archives/). To add a radar, write another one like them, and add
its settings to `instruments.toml`. `pipeline.simulate()` returns a result without writing files, for use in other programs.

## Acknowledgments

- **Simulators**: MultiSim and [simc](https://github.com/lpl-tapir/simc) by Michael Christoffersen, with Roberto Aguilar,
  Brandon S. Tober and the TAPIR lab at the University of Arizona. The first clutter-simulator by James O'Connell. This repository
  continues both and keeps their commits. See the [changelog](CHANGELOG.md).
- **The method** follows Choudhary, Holt and Kempf (2016), *Surface clutter and echo location analysis for the
  interpretation of SHARAD data from Mars*, IEEE Geoscience and Remote Sensing Letters.
- **Archived simulations**: [MRO SHARAD clutter simulations](https://doi.org/10.17189/nbdh-2k53), PDS Geosciences Node.
- **Terrain, tracks and radargrams**: MOLA, LOLA, SHARAD and MARSIS teams, through the PDS. Kaguya LRS team, through
  JAXA's DARTS. Test terrain of Earth: USGS. Place names: IAU and USGS.
- **Alaska**: Holt, Truffer, Larsen, Christoffersen and Tober (2021), [IceBridge ARES L1B Geolocated Radar Echo Strength
  Profiles](https://doi.org/10.5067/X2H7MP5DBTYP), NASA NSIDC DAAC. Terrain: Porter et al. (2023),
  [ArcticDEM Mosaics, Version 4.1](https://doi.org/10.7910/DVN/3VDC4W), Polar Geospatial Center.

If you use simc in a paper, cite the original: [10.5281/zenodo.10595006](https://zenodo.org/doi/10.5281/zenodo.10595006).

MIT license. See [LICENSE.txt](LICENSE.txt).

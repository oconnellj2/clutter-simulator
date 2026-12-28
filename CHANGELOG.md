# Changelog

## December 2026

- Merged simc into this repository and rebuilt it on current libraries
- `overlay.png` shows the real radargram in gray, with the echoes that the surface explains in orange
- `make find` finds observations of Mars, the Moon and Alaska by place name, coordinates and date
- Every observation gets its own folder in `output/`, and its picture opens at the end
- Lunar radar images of Kaguya, from JAXA's archive
- Flights over Alaska with the ARES radar, without an Earthdata login
- Simulations run on all CPU cores, about five times as fast and with less memory
- `make run ID` downloads, checks and caches its data from NASA's Planetary Data System (PDS)
- `make validate ID` compares a simulation with the one in the PDS, or with the radar image for the other radars
- MARSIS has an overlay, with the delay of the ionosphere removed
- Positions of Kaguya come from JAXA's SPICE kernels, because those in its images are off
- Fewer pictures by default. The others are a setting
- 15 config files became `instruments.toml`. Old `.ini` files still work
- Added tests against the original simc and the PDS, CI, pre-commit hooks, uv, make, Nix and direnv
- Echoes after the recorded time no longer appear at the top of the image
- Fixed Mars echoes that arrived 190 m early, because of a wrong reference radius
- Fixed the HDF5 facet export, which wrote zeros
- Fixed swapped nadir coordinates on EPSG:4326 terrain, and facets lost at terrain edges
- Fixed `demInterp` running out of memory on terrain in degrees
- Track formats are chosen from a fixed list of readers, instead of evaluating the name in the config file
- Removed scripts and settings that only worked on lab computers

## 2024 to August 2026

- simc released as a Python package, January 2024 (Michael Christoffersen)
- Drone radar, Ceres and Europa (Roberto Aguilar)
- Support for current versions of pyproj (Brandon S. Tober)
- Dipole antenna, swath angle and georeferenced echo maps (Roberto Aguilar)

## 2023

- Lunar simulations, with every facet exported (Roberto Aguilar)

## October 2021

- [MRO SHARAD Clutter Simulations](https://doi.org/10.17189/nbdh-2k53) published in the PDS, by M. Christoffersen,
  J. Holt, S. Kempf, J. O'Connell and R. Aguilar. Still updated about every three months

## April 2020

- First version of [simc](https://github.com/lpl-tapir/simc) (Michael Christoffersen)
- Airborne radar over Alaska, added in June

## May 2019 to January 2020

- First version of clutter-simulator, in Python and C, as undergraduate research at the University of Arizona's Lunar
  and Planetary Laboratory (James O'Connell)

## Before 2019

- MultiSim, for several planets and instruments (Michael Christoffersen)
- UTSIM, in C, for SHARAD
- [Choudhary, Holt and Kempf (2016)](https://doi.org/10.1109/LGRS.2016.2581799), the power equation that simc uses

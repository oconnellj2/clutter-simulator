# Validation

Three kinds of checks run in the tests. The first two run offline, on every change.

## 1. Against the original simc

`tests/data` holds four small cases with the output of the original simc (commit `f061413`):

| Case | Track | Terrain |
| --- | --- | --- |
| Mars | Real: the first 80 columns of SHARAD `s_00168901` | MOLA |
| Moon | Made up: 30 km above the area around Tycho | LOLA |
| Earth | Made up: a flight over the Grand Canyon | USGS |
| Drone | Made up: a low flight with a dipole antenna | USGS |

Simulated power matches to one millionth of the peak in every sample. Images match to one gray level. On a full
track (`s_01294501`, 4,719 columns), 2 of 17 million samples differ by more: one facet falls on the edge between
two time samples, and rounding puts it in the other one.

The original needed two changes to run the Mars case, because it reads a raster that only exists in the lab and
assumes the wrong radius for MOLA. `scripts/make_fixtures.py` shows both, and rebuilds the data. The tests leave
out results that are wrong in the original, and name the reason. `echomap.tif` is not compared with the original,
which counts only one facet per pixel and column there.

## 2. Against geometry

On flat ground the first echo must come from straight below, at the right distance, with equal power from both
sides. A hill on the right must echo from the right, at its slanted distance. Higher ground must echo sooner.
Most of these run on Mars, the Moon, Earth, Ceres and Europa.

## 3. Against NASA's archive

`simc validate` compares a whole observation with the simulation in the PDS.

| Observation | Columns | Median shift, samples | First returns, 90% within | Correlation | Power ratio |
| --- | --- | --- | --- | --- | --- |
| `s_00168901` | 582 | +4 | 1 | 0.974 | 0.9997 |
| `s_00168902` | 2,177 | +4 | 2 | 0.976 | 0.9997 |
| `s_00440901` | 872 | -1 | 1 | 0.980 | 1.0001 |
| `s_01204501` | 1,341 | -1 | 5 | 0.965 | 1.0000 |
| `s_01294501` | 4,719 | +2 | 2 | 0.976 | 0.9999 |
| `s_02535601` | 1,739 | +3 | 4 | 0.979 | 0.9997 |
| `s_04043102` | 1,201 | +4 | 1 | 0.980 | 0.9997 |
| `s_04913501` | 1,346 | +4 | 1 | 0.976 | 0.9997 |
| `s_06969401` | 340 | -1 | 1 | 0.986 | 1.0001 |
| `s_07521301` | 8,248 | -1 | 3 | 0.975 | 1.0000 |
| `s_07850501` | 5,826 | +3 | 1 | 0.980 | 0.9997 |
| `s_08680503` | 5,626 | +2 | 1 | 0.988 | 0.9998 |

A sample is 37.5 ns, or 5.6 m of height. The correlation is of the logarithm of the power, without empty rows.

**What this does and does not show.** The archive was made with a terrain model that is not public, so an exact
match is not possible. Three choices were made with the archive in view:

- **The comparison changed.** The first version allowed 2 samples of unexplained shift in 95% of the columns and
  needed a correlation of 0.99 over the whole image. Four of nine observations failed it. The causes were the two
  points below and a single shift for a whole image, where the real one changes along the track. The comparison now
  follows that change, leaves out empty rows, and passes at 5 samples in 90% of the columns and a correlation
  of 0.96. These limits were set after seeing results. `s_04043102` and `s_06969401` were first run afterwards.
- **The terrain is moved to match the archive**, 2 pixels east and half a pixel south, only in `simc validate`
  and the archive test. `simc run` uses the position that MOLA's label gives.
- **Terrain between pixels follows straight lines** (`demInterp = cells`), as the archive's user guide describes.
  `simc run` uses this for SHARAD too. The original used steps.

## Open questions

- **Why is the archive's terrain 2 pixels (930 m at the equator) east of MOLA's label?** The archived heights below
  the spacecraft fit MOLA best with that offset on nearly every observation checked. The USGS mosaic of MOLA agrees
  with the label to about a pixel. A comparison with three real radar images did not favor either position.
- **Why do its heights differ from MOLA** by up to some 30 m, smoothly with latitude? This moves echoes by up to
  4 samples in the table above.
- **Cliffs.** On the flank of Olympus Mons (`s_00168902`, near 22° N) some blocks of 50 columns only
  correlate at 0.6 to 0.8 with the archive, in the earlier whole-block measure.

The people who made the archive may know the answers.

## Not checked

- MARSIS runs on a real orbit (`e_08700`) and its surface echo falls in the recorded window. There is no archived
  simulation to compare it with. Its latest echoes wrap around to the top of the image, as in the original.
- No real lunar or airborne track was tested. Those tracks in the tests are made up.
- The readers for QDA, Ceres and Europa tracks, and the configs for them, have not been run on real files.

## Speed and memory

`s_01294501` (4,719 columns) with the same config and files, on an Apple M2 Pro with 12 cores. Second of two runs:

| | Time | Peak memory |
| --- | --- | --- |
| Original | 46 s | 6.6 GB |
| simc 2, one process | 17 s | 2.8 GB |
| simc 2, default | 9 s | 2.0 GB, without the worker processes |

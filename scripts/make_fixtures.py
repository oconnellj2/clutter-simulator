# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy", "pandas", "rasterio", "h5py", "pillow", "requests"]
# ///
"""Rebuild the test fixtures in tests/data.

Each case holds a small piece of real terrain, a flight track, a config file and
the output of the original simc (lpl-tapir/simc at UPSTREAM) for those inputs.
The Mars case also holds the matching columns of the simulation that NASA's
Planetary Data System (PDS) archives.

    uv run scripts/make_fixtures.py

The Mars and Earth terrain downloads take about 200 MB, kept in a temporary folder.
"""

import subprocess
import tempfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import rasterio as rio
import requests
from PIL import Image
from rasterio.transform import from_origin
from rasterio.windows import Window

UPSTREAM = "f0614130b1a8b1e1da070c1b7aa009d7cce2b679"
DATA = Path(__file__).parent.parent / "tests" / "data"
PDS = "https://pds-geosciences.wustl.edu"
RADARGRAMS = f"{PDS}/mro/mro-m-sharad-5-radargram-v2/mrosh_2101/data"
SIMULATIONS = f"{PDS}/mro/urn-nasa-pds-mro_sharad_simulations/data"
MOLA = f"{PDS}/mgs/mgs-m-mola-5-megdr-l3-v1/mgsl_300x/meg128"
LOLA = f"{PDS}/lro/lro-l-lola-3-rdr-v1/lrolol_1xxx/data/lola_gdr/cylindrical/img"
USGS = "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1/TIFF/current"
COLUMNS = 80  # columns of the Mars track to keep

EVERY_OUTPUT = """
[outputs]
showNadir = True
showFret = True
combinedAdj = True
combined = True
combinedColored = True
left = True
right = True
binary = True
echomap = True
echomapAdj = True
echomapColored = True
echomapGeoref = True
nadir = True
fret = True
exportFacetsArray = False
exportFacetsArrayH5 = False
"""


def config(navigation, sim, facets):
    sections = {"paths": {"sigPath": ""}, "navigation": navigation}
    sections["simParams"] = {"speedLight": 299792458, "centerPlane": True, **sim}
    sections["facetParams"] = dict(zip(("atDist", "ctDist", "atStep", "ctStep"), facets, strict=True))
    text = ""
    for name, values in sections.items():
        text += f"[{name}]\n" + "".join(f"{k} = {v}\n" for k, v in values.items()) + "\n"
    return text + EVERY_OUTPUT.lstrip()


def download(url, path, first=None, count=None):
    headers = {} if first is None else {"Range": f"bytes={first}-{first + count - 1}"}
    reply = requests.get(url, headers=headers, timeout=60)
    reply.raise_for_status()
    path.write_bytes(reply.content)


def write_dem(path, heights, crs, transform):
    profile = {"driver": "GTiff", "count": 1, "dtype": heights.dtype, "crs": crs, "transform": transform}
    profile |= {"height": heights.shape[0], "width": heights.shape[1], "nodata": -32768}
    with rio.open(path, "w", compress="deflate", predictor=1, **profile) as dem:
        dem.write(heights, 1)


def cylindrical(radius):
    return f"+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=180 +x_0=0 +y_0=0 +R={radius} +units=m +no_defs"


def mars(work, case):
    """SHARAD orbit 1689, observation 01, over MOLA radius. The archived product is the reference."""
    track = "s_00168901"
    download(f"{RADARGRAMS}/geom/{track[:6]}xx/{track}_geom.tab", work / "track.tab")
    lines = (work / "track.tab").read_bytes().splitlines(keepends=True)[:COLUMNS]
    (case / f"{track}_geom.tab").write_bytes(b"".join(lines))

    for suffix in ("img", "lbl"):
        download(f"{MOLA}/megr88n180hb.{suffix}", work / f"mola.{suffix}")
    heights = np.fromfile(work / "mola.img", ">i2").reshape(5632, 11520).astype(np.int16)
    pixel = 2 * np.pi * 3396000 / 360 / 128
    window = Window(6250, 2990, 440, 180)
    transform = rio.windows.transform(window, from_origin(0, 88 * 128 * pixel, pixel, pixel))
    write_dem(case / "dem.tif", heights[window.toslices()], cylindrical(3396000), transform)

    folder = f"{SIMULATIONS}/{track[:6]}xx/{track}/{track}"
    download(f"{folder}_sim.img", work / "sim.img")
    download(f"{folder}_rtrn.csv", work / "rtrn.csv")
    archive = np.fromfile(work / "sim.img", "<f4").reshape(3, 3600, -1)[:, :, :COLUMNS]
    returns = pd.read_csv(work / "rtrn.csv").iloc[:COLUMNS]
    np.savez_compressed(
        case / "archive.npz", left=archive[0], right=archive[1], **{c: returns[c] for c in returns}
    )
    (case / "config.ini").write_text(
        config(
            {"navsys": "+proj=longlat +a=3396190 +no_defs", "navfunc": "GetNav_FPBgeom"},
            {"dt": 37.5e-9}
            | {"traceSamples": 3600, "body": "mars", "demBump": True, "demInterp": False, "swathAngle": 6},
            (400, 45000, 200, 30),
        )
    )


def moon(work, case):
    """A made-up circular orbit 30 km above real LOLA terrain near Tycho crater."""
    first, count, width = (90 + 40) * 64, 8 * 64, 23040
    download(f"{LOLA}/ldem_64.img", work / "lola.img", first * width * 2, count * width * 2)
    heights = np.fromfile(work / "lola.img", "<i2").reshape(count, width) * np.float32(0.5)
    pixel = 2 * np.pi * 1737400 / 360 / 64
    window = Window(345 * 64, 0, 8 * 64, count)
    transform = rio.windows.transform(
        window, from_origin(-180 * 64 * pixel, (90 * 64 - first) * pixel, pixel, pixel)
    )
    window_heights = np.rint(heights[window.toslices()]).astype(np.int16)
    write_dem(case / "dem.tif", window_heights, cylindrical(1737400), transform)

    latitude = np.radians(np.linspace(-43.5, -42.9, 60))
    longitude = np.radians(np.linspace(348.9, 348.8, 60))
    r = 1737400 + 30000
    xyz = (np.cos(latitude) * np.cos(longitude), np.cos(latitude) * np.sin(longitude), np.sin(latitude))
    pd.DataFrame(dict(zip("xyz", (r * v for v in xyz), strict=True))).to_csv(
        case / "track.csv", index=False, float_format="%.3f"
    )
    (case / "config.ini").write_text(
        config(
            {"navsys": "+proj=geocent +a=1737400 +b=1737400 +no_defs", "navfunc": "GetNav_LRS"},
            {"dt": 37.5e-9}
            | {"traceSamples": 5500, "body": "moon", "demBump": False, "demInterp": True, "swathAngle": 6},
            (300, 30000, 100, 60),
        )
    )


def earth(work, case):
    """A made-up flight over real USGS terrain at the Grand Canyon, with repeated fixes."""
    with rio.open(f"/vsicurl/{USGS}/n37w113/USGS_1_n37w113.tif") as dem:
        window = rio.windows.from_bounds(-112.25, 36.0, -112.0, 36.2, dem.transform)
        window = window.round_offsets().round_lengths()
        heights = np.rint(dem.read(1, window=window)).astype(np.int16)
        transform = dem.window_transform(window)
    write_dem(case / "dem.tif", heights, "EPSG:4326", transform)

    fixes = np.zeros(40, dtype=[("lat", "f8"), ("lon", "f8"), ("hgt", "f8")])
    fixes["lat"] = np.linspace(36.07, 36.13, 40)
    fixes["lon"] = np.linspace(-112.15, -112.10, 40)
    fixes["hgt"] = 3600
    fixes[21] = fixes[20]
    with h5py.File(case / "track.h5", "w") as file:
        file["ext/nav0"] = fixes
    (case / "config.ini").write_text(
        config(
            {"navsys": "+proj=longlat +datum=WGS84 +no_defs", "navfunc": "GetNav_akHDF"},
            {"dt": 10e-9}
            | {"traceSamples": 5000, "body": "earth", "demBump": True, "demInterp": False, "swathAngle": 20},
            (600, 4500, 30, 30),
        )
    )


def drone(work, case):
    """A made-up drone flight with a dipole antenna, on the Earth terrain."""
    (case / "dem.tif").write_bytes((case.parent / "earth" / "dem.tif").read_bytes())
    with rio.open(case / "dem.tif") as dem:
        latitude, longitude = np.linspace(36.10, 36.1006, 20), np.linspace(-112.12, -112.1194, 20)
        ground = np.array([v[0] for v in dem.sample(zip(longitude, latitude, strict=True))])
    pd.DataFrame({"lon": longitude, "lat": latitude, "hgt": ground.max() + 10.0}).to_csv(
        case / "track.csv", index=False, float_format="%.8f"
    )
    (case / "config.ini").write_text(
        config(
            {"navsys": "+proj=longlat +datum=WGS84 +no_defs", "navfunc": "GetNav_DJI"},
            {"dt": 0.78125e-9, "traceSamples": 768, "body": "earth", "demBump": False, "demInterp": False}
            | {"antenna_pattern": "half_wave_dipole", "swathAngle": 20},
            (60, 60, 2, 2),
        )
    )


# Changes the Mars case makes to the original, as (file, old, new).
MARS_PATCHES = (
    # The areoid raster only exists in the lab. The track file holds the same areoid radius.
    ("parseNav.py", '1000.0 * df["elev"] - 3396000.0 - zval', '1000.0 * df["elev"] - 1000.0 * df["marsRad"]'),
    # MOLA heights are relative to a 3,396,000 m sphere.
    ("ingest.py", "+proj=geocent +R=3396190", "+proj=geocent +R=3396000"),
)


def install_upstream(work, name):
    target = work / name
    pins = ["numpy<2", "rasterio<1.4", "pandas<2.2", "pyproj<3.7", "setuptools<80"]
    subprocess.run(["uv", "venv", "-q", "--python", "3.11", target], check=True)
    python = target / "bin" / "python"
    source = f"simc @ git+https://github.com/lpl-tapir/simc@{UPSTREAM}"
    subprocess.run(["uv", "pip", "install", "-q", "--python", python, source, *pins], check=True)
    package = next(target.glob("lib/python*/site-packages/simc"))
    if name == "mars":
        reader = (package / "parseNav.py").read_text()
        start = reader.index("    # Find datum time with areoid", reader.index("def GetNav_FPBgeom("))
        stop = reader.index('    df["datum"]', start)
        (package / "parseNav.py").write_text(reader[:start] + reader[stop:])
        for file, old, new in MARS_PATCHES:
            text = (package / file).read_text()
            assert old in text, f"{file} no longer has {old!r}"
            (package / file).write_text(text.replace(old, new))
    return target / "bin" / "simc"


def record(simc, case, track):
    """Run the original on a case and keep every output in one file."""
    with tempfile.TemporaryDirectory() as folder:
        config_text = (case / "config.ini").read_text()
        Path(folder, "config.ini").write_text(config_text.replace("[paths]\n", "[paths]\nnavPath =\n"))
        subprocess.run(
            [simc, Path(folder, "config.ini"), "-n", track, "-d", case / "dem.tif", "-o", folder],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        prefix = track.stem.split(".")[0] + "_"
        outputs = {}
        for path in sorted(Path(folder).glob(f"{prefix}*")):
            name = path.name.removeprefix(prefix)
            if path.suffix == ".png":
                image = np.asarray(Image.open(path))
                gray = (image == image[..., :1]).all()
                outputs[name] = image[..., 0] if gray else image
            elif path.suffix == ".csv":
                outputs[name] = np.loadtxt(path, delimiter=",", skiprows=1)
            elif path.suffix == ".tif":
                with rio.open(path) as raster:
                    outputs[name] = raster.read(1)
            elif path.suffix == ".img":
                outputs[name] = np.fromfile(path, "<f4")
        np.savez_compressed(case / "upstream.npz", **outputs)


def main():
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        tracks = {
            mars: "s_00168901_geom.tab",
            moon: "track.csv",
            earth: "track.h5",
            drone: "track.csv",
        }
        patched, original = install_upstream(work, "mars"), install_upstream(work, "upstream")
        for build, track in tracks.items():
            case = DATA / build.__name__
            case.mkdir(parents=True, exist_ok=True)
            build(work, case)
            record(patched if build is mars else original, case, case / track)
            size = sum(path.stat().st_size for path in case.iterdir())
            print(f"{case.name}: {size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()

"""Write the results of a simulation to files.

File names start with the name of the track file and end like those of simc 1, so scripts that read them
still work.
"""

from pathlib import Path
from types import TracebackType
from typing import Self

import h5py
import numpy as np
import pyproj
import rasterio
import scipy.ndimage
from numpy.typing import NDArray
from PIL import Image

from . import overlay
from .config import BODIES, Config
from .contrast import CONTRAST_CURVE
from .products import EchoMapGrid, Products
from .simulator import Echoes, Track

type Floats = NDArray[np.float64]

FIRST_RETURN = (255, 0, 255)
NADIR = (50, 200, 200)
NADIR_ON_COLOR = (0, 255, 0)


def to_lonlat(config: Config, points: Floats) -> Floats:
    """Convert Cartesian points to longitude, latitude and height.

    Uses the ellipsoid of the body in degrees and meters. Missing points stay NaN.
    """
    body = BODIES[config.radar.body]
    ellipsoid = f"+a={body.a} +b={body.b} +no_defs"
    transformer = pyproj.Transformer.from_crs(
        f"+proj=geocent {ellipsoid}", f"+proj=longlat {ellipsoid}", always_xy=True
    )
    return np.where(np.isnan(points[0]), np.nan, np.stack(transformer.transform(*points)))


def _scaled(image: Floats) -> Floats:
    """Stretch an image to the range from 0 to 255.

    An image without echoes stays black.
    """
    top = image.max()
    return image * (255 / top) if top > 0 else image


def _save_image(path: Path, *channels: Floats) -> None:
    """Write a gray or color image.

    Give one channel for gray, or three for red, green and blue, with values from 0 to 255.
    """
    red, green, blue = channels if len(channels) == 3 else channels * 3
    Image.fromarray(np.dstack((red, green, blue)).astype(np.uint8)).save(path)


def _resized(image: Floats, shape: tuple[int, int]) -> Floats:
    """Resize an image with linear interpolation.

    Blurs it first in the directions where it shrinks, so that narrow echoes are not skipped.
    """
    factors = np.divide(image.shape, shape)
    blurred = scipy.ndimage.gaussian_filter(image, np.maximum(0, (factors - 1) / 2), mode="mirror")
    resized: Floats = scipy.ndimage.zoom(blurred, 1 / factors, order=1, mode="mirror", grid_mode=True)
    return resized.clip(image.min(), image.max())


class ProductWriter:
    """Writes the images, maps and tables that the settings ask for.

    Repeated positions in the track become repeated columns again here.
    """

    def __init__(self, config: Config, track: Track, prefix: str) -> None:
        self.config, self.track, self.prefix = config, track, prefix
        self.position = track.position[track.column]
        self.datum = track.datum[track.column]

    def path(self, name: str) -> Path:
        """Return the path of an output file.

        The prefix holds the output folder and the name of the track.
        """
        return Path(self.prefix + name)

    def save(self, products: Products, ground: EchoMapGrid | None, measured: Floats | None = None) -> None:
        """Write all products.

        The georeferenced map needs a grid, and the overlay a measured radar image.
        """
        outputs, column = self.config.outputs, self.track.column
        combined = products.combined[:, column]
        if outputs.combined or outputs.binary:
            _save_image(self.path("combined.png"), _scaled(combined))
        if outputs.binary:
            combined.astype("<f4").tofile(self.path("combined.img"))
        if outputs.left:
            _save_image(self.path("left.png"), _scaled(products.left[:, column]))
        if outputs.right:
            _save_image(self.path("right.png"), _scaled(products.right[:, column]))

        first, nadir = products.first[:, column], products.nadir[:, column]
        if outputs.first_return_table:
            self._save_locations("firstReturn.csv", first)
        if outputs.nadir_table:
            self._save_locations("nadir.csv", nadir)
        self._save_contrast(products, combined)

        if outputs.echo_map:
            _save_image(self.path("echomap.png"), _scaled(products.echo_map[:, column]))
        if outputs.echo_map_adjusted:
            self._save_square_echo_map(products)
        if ground:
            self._save_ground(products, ground)
        if measured is not None:
            self._save_overlay(measured, combined, nadir)

    def _save_contrast(self, products: Products, combined: Floats) -> None:
        """Write the images with more contrast, if the settings ask for them.

        The colored one shows echoes from the middle of the swath in green and those from its sides in gray.
        """
        outputs, column = self.config.outputs, self.track.column
        adjusted = CONTRAST_CURVE[_scaled(combined).astype(np.uint8)] * 255
        if outputs.combined_adjusted:
            self._save_adjusted(adjusted, products.first[:, column], products.nadir[:, column])
        if outputs.combined_colored:
            only_sides = (combined != 0) & (products.center[:, column] == 0)
            dimmed = np.where(only_sides, adjusted, adjusted * 0.4)
            _save_image(self.path("combinedColored.png"), dimmed, adjusted, dimmed)

    def _save_overlay(self, measured: Floats, combined: Floats, nadir: Floats) -> None:
        """Write the measured radar image, colored by what the surface explains.

        Both images need the same columns. The rows have to start at the same time, but can end differently.
        """
        if measured.shape[1] != combined.shape[1]:
            raise ValueError(f"The radar image has {measured.shape[1]} columns, not {combined.shape[1]}")
        height = np.linalg.norm(self.position.T - nadir, axis=0)
        radius = np.linalg.norm(nadir, axis=0)
        path = self.path("overlay.png")
        overlay.save(path, measured, combined, self._samples(nadir), height, radius, self.config.radar)

    def _samples(self, points: Floats) -> Floats:
        """Find the image row of an echo from each Cartesian point.

        Points are (3, columns), with one for each column. Missing points give NaN.
        """
        distance = np.linalg.norm(points.T - self.position, axis=1)
        radar = self.config.radar
        return np.trunc((2 * distance / radar.speed_of_light - self.datum) / radar.sample_time)

    def _save_locations(self, name: str, points: Floats) -> None:
        """Write a table with one point for each column.

        Holds latitude, longitude, height and image row. The header says IAU 2000 for every body, as in simc
        1.
        """
        lon, lat, height = to_lonlat(self.config, points)
        with self.path(name).open("w") as file:
            file.write("lat,lon,elev_IAU2000,sample\n")
            for row in zip(lat, lon, height, self._samples(points), strict=True):
                file.write("{:.6f},{:.6f},{:.3f},{:.0f}\n".format(*row))

    def _save_adjusted(self, image: Floats, first: Floats, nadir: Floats) -> None:
        """Write the radar image with more contrast.

        Draws the first return in magenta and the ground straight below in cyan, if the settings ask for it.
        """
        colored = np.dstack((image, image, image)).astype(np.uint8)
        outputs, rows = self.config.outputs, len(image)
        for shown, points, color in (
            (outputs.draw_first_return, first, FIRST_RETURN),
            (outputs.draw_nadir, nadir, NADIR),
        ):
            if shown:
                samples = self._samples(points)
                drawn = np.abs(samples) < rows  # False for NaN
                colored[samples[drawn].astype(np.int64), np.flatnonzero(drawn)] = color
        Image.fromarray(colored).save(self.path("combinedAdj.png"))

    def _save_square_echo_map(self, products: Products) -> None:
        """Write the echo map with the same scale along and across the track.

        Shows which ground the echoes come from. The line of flight is in the middle, and the ground of the
        first return is drawn on top. The colored version also marks bands of equal look angle.
        """
        column, grid = self.track.column, self.config.grid
        echo_map = products.echo_map[:, column]
        spacing = np.linalg.norm(np.diff(self.position, axis=0), axis=1).mean()
        squeeze = grid.across_step / spacing
        shape = int(np.floor(len(echo_map) * squeeze)) + 1, echo_map.shape[1]
        image = _resized(echo_map, shape)

        lit = image != 0
        if lit.any():
            mean, spread = image[lit].mean(), 1.5 * image[lit].std()
            image[lit] -= mean - spread
            image *= 255 / (image[lit].mean() + spread)
        image = np.clip(np.nan_to_num(image), 0, 255)

        first = np.zeros(shape, bool)
        across, position = np.nonzero(products.first_map[:, column])
        first[np.floor(across * squeeze).astype(np.int64), position] = True
        middle = shape[0] // 2

        colored = np.dstack((image, image, image)).astype(np.uint8)
        colored[first] = FIRST_RETURN
        colored[middle] = NADIR
        Image.fromarray(colored).save(self.path("echomapAdj.png"))

        if self.config.outputs.echo_map_colored:
            angles = _resized(products.angle_map[:, column], shape)
            angles /= 4 * grid.along_distance / grid.along_step  # facets at each cross-track distance
            swath = self.config.radar.swath_angle
            inside = angles < swath / 2
            stripe = (angles / swath + 0.5) % 2 >= 1 if swath else np.zeros(shape, bool)
            colored = np.dstack(
                (
                    np.where(inside, image * 0.5, image * 0.7),
                    np.where(stripe, image * 0.7, image),
                    np.where(inside, image * 0.5, image),
                )
            ).astype(np.uint8)
            colored[first] = FIRST_RETURN
            colored[max(0, middle - 1) : middle + 2] = NADIR_ON_COLOR
            Image.fromarray(colored).save(self.path("echomapColored.png"))

    def _save_ground(self, products: Products, ground: EchoMapGrid) -> None:
        """Write the echo map as a georeferenced TIFF.

        Each pixel holds the logarithm of the mean power, or 0 if no facet falls into it.
        """
        lit = products.ground_power > 0
        image = np.zeros(ground.shape, np.float32)
        image[lit] = np.log10(products.ground_power[lit] / products.ground_count[lit])
        profile = {"driver": "GTiff", "count": 1, "dtype": "float32", "compress": "deflate"}
        profile |= {"crs": ground.raster.crs.to_wkt(), "transform": ground.transform}
        height, width = ground.shape
        with rasterio.open(self.path("echomap.tif"), "w", height=height, width=width, **profile) as file:
            file.write(image, 1)


class FacetWriter:
    """Writes every facet of every position, for studies of single echoes.

    Writes one HDF5 file, or a CSV file for each position, or both. Data goes to disk after each position,
    because a whole track does not fit in memory.
    """

    COLUMNS = ("pwr", "twtt", "theta", "phi", "center_lat", "center_lon", "center_elev")

    def __init__(self, config: Config, track: Track, prefix: str) -> None:
        self.config, self.prefix, self.count = config, prefix, 0
        self.file: h5py.File | None = None
        if config.outputs.facets_hdf5:
            self.file = h5py.File(prefix + "out.h5", "w")
            lon, lat, height = to_lonlat(config, track.position.T)
            for name, values in (("lat", lat), ("lon", lon), ("elev", height)):
                self.file.create_dataset(f"spacecraft_{name}", data=values, compression="gzip")
            facets = 2 * (2 * config.grid.along_count) * (2 * config.grid.across_count)
            for name in self.COLUMNS:
                self.file.create_dataset(
                    f"facets_{name}",
                    shape=(len(track), facets),
                    chunks=(1, facets),
                    dtype="f8" if name in ("pwr", "twtt") else "f4",
                    fillvalue=np.nan,
                    compression="gzip",
                )

    def write(self, echoes: Echoes) -> None:
        """Write the facets of the next position.

        Has to be called in the order of the track. Facets without terrain data are NaN in the HDF5 file.
        """
        lon, lat, height = to_lonlat(self.config, echoes.center)
        travel_time = 2 * echoes.range / self.config.radar.speed_of_light
        angles = echoes.look_angle, echoes.azimuth
        if self.file:
            for name, values in zip(
                self.COLUMNS, (echoes.power, travel_time, *angles, lat, lon, height), strict=True
            ):
                dataset = self.file[f"facets_{name}"]
                row = np.full(dataset.shape[1], np.nan)
                row[echoes.facet] = values
                dataset[self.count] = row
        if self.config.outputs.facets_csv:
            with np.errstate(divide="ignore"):
                decibels = 10 * np.log10(echoes.power / echoes.power.max(initial=np.finfo(float).tiny))
            np.savetxt(
                f"{self.prefix}fcalc_{self.count}.csv",
                np.column_stack((decibels, travel_time, *angles, lon, lat, height)),
                delimiter=",",
                header="power,twtt,theta,phi,mx,my,mz",
                fmt="%.6e,%.6e,%.6f,%6f,%.6f,%.6f,%.6f",
                comments="",
            )
        self.count += 1

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self, kind: type[BaseException] | None, error: BaseException | None, trace: TracebackType | None
    ) -> None:
        if self.file:
            self.file.close()

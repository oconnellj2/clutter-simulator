"""Checks against answers that follow from geometry alone, on each body."""

import dataclasses

import numpy as np
import pyproj
import pytest
import rasterio
from rasterio.transform import from_bounds

from simc import overlay, pipeline
from simc.config import BODIES, Config, GridConfig, OutputConfig, RadarConfig, TrackConfig
from simc.positions import Positions
from simc.simulator import Simulator, Track
from simc.terrain import TerrainFile, TerrainWindow

C = 299792458
ALTITUDE = 20000
GRID = GridConfig(along_distance=300, across_distance=9000, along_step=100, across_step=50)
RADAR = RadarConfig(body="mars", sample_time=37.5e-9, samples=6000)


def settings(body, radar=RADAR, grid=GRID):
    radar = dataclasses.replace(radar, body=body)
    return Config(TrackConfig("+proj=longlat", "GetNav_akHypo"), radar, grid, OutputConfig())


def make_raster(path, body, heights, crs=None):
    ellipsoid = BODIES[body]
    crs = crs or f"+proj=longlat +a={ellipsoid.a} +b={ellipsoid.b} +no_defs"
    rows, columns = heights.shape
    profile = {"driver": "GTiff", "count": 1, "dtype": "float64", "crs": crs}
    profile |= {"width": columns, "height": rows, "transform": from_bounds(8, 28, 12, 32, columns, rows)}
    with rasterio.open(path, "w", **profile) as file:
        file.write(heights, 1)
    return TerrainFile.open(path)


def make_track(body, latitude=None, longitude=None):
    latitude = np.linspace(30.0, 30.01, 5) if latitude is None else latitude
    longitude = np.full(len(latitude), 10.0) if longitude is None else longitude
    ellipsoid = f"+a={BODIES[body].a} +b={BODIES[body].b} +no_defs"
    transformer = pyproj.Transformer.from_crs(f"+proj=longlat {ellipsoid}", f"+proj=geocent {ellipsoid}")
    xyz = np.column_stack(transformer.transform(longitude, latitude, np.full(len(latitude), ALTITUDE)))
    return Track.build(Positions(xyz, np.zeros(len(xyz))))


def echoes_over(raster, track, body, radar=RADAR, grid=GRID, position=2):
    window = raster.window(track.footprint(grid))
    ground = TerrainWindow.read(raster, window, clamp=False)
    return Simulator(track, ground, dataclasses.replace(radar, body=body), grid).echoes(position)


@pytest.mark.parametrize("body", BODIES)
def test_flat_ground_returns_first_from_straight_below(body, tmp_path):
    raster = make_raster(tmp_path / "flat.tif", body, np.zeros((200, 200)))
    echoes = echoes_over(raster, make_track(body), body)
    assert echoes.range.min() == pytest.approx(ALTITUDE, abs=1)
    middle = GRID.across_count
    assert abs(int(echoes.across[echoes.range.argmin()]) - middle) <= 3
    assert echoes.facet.size == 2 * 6 * 2 * GRID.across_count


@pytest.mark.parametrize("body", BODIES)
def test_flat_ground_is_the_same_on_both_sides(body, tmp_path):
    raster = make_raster(tmp_path / "flat.tif", body, np.zeros((200, 200)))
    echoes = echoes_over(raster, make_track(body), body)
    left, right = echoes.power[~echoes.is_right].sum(), echoes.power[echoes.is_right].sum()
    assert left == pytest.approx(right, rel=1e-3)


def test_power_follows_the_facet_equation(tmp_path):
    """One facet straight below returns (area * cos 0)^2 / range^4."""
    raster = make_raster(tmp_path / "flat.tif", "moon", np.zeros((200, 200)))
    echoes = echoes_over(raster, make_track("moon"), "moon")
    nearest = echoes.range.argmin()
    # The grid is as high as the platform, so facets on the ground are smaller by the ratio of the radii.
    area = GRID.along_step * GRID.across_step / 2 * (1737400 / (1737400 + ALTITUDE)) ** 2
    assert echoes.power[nearest] == pytest.approx(area**2 / ALTITUDE**4, rel=1e-3)


@pytest.mark.parametrize("body", BODIES)
def test_hill_to_the_right_makes_clutter_on_the_right(body, tmp_path):
    """Going north, east is right. The echo comes back at the time of the slanted distance."""
    heights = np.zeros((4000, 4000))
    offset = 6000  # meters east of the track
    per_degree = np.radians(BODIES[body].a * np.cos(np.radians(30)))
    column = int((2 + offset / per_degree) * 1000)
    heights[:, column : column + max(2, int(400 / per_degree * 1000))] = 500
    raster = make_raster(tmp_path / "hill.tif", body, heights)
    track = make_track(body)
    hill, flat = (
        echoes_over(r, track, body)
        for r in (raster, make_raster(tmp_path / "flat.tif", body, np.zeros((4000, 4000))))
    )
    change = np.abs(hill.power - flat.power)
    assert change[~hill.is_right].max() == 0
    brightest = change.argmax()
    assert hill.is_right[brightest]
    expected = np.hypot(offset, ALTITUDE)
    assert hill.range[brightest] == pytest.approx(expected, rel=0.03)


def test_ground_height_moves_the_echo(tmp_path):
    low, high = (
        echoes_over(
            make_raster(tmp_path / f"{height}.tif", "mars", np.full((200, 200), float(height))),
            make_track("mars"),
            "mars",
        )
        for height in (0, 1500)
    )
    assert low.range.min() - high.range.min() == pytest.approx(1500, abs=0.5)


@pytest.mark.parametrize("crs", ["+proj=longlat +R=3396000", "+proj=longlat +a=3396190 +b=3376200"])
def test_result_does_not_depend_on_the_reference_shape_of_the_terrain(crs, tmp_path):
    """The same ground, with its heights given above a sphere or above an ellipsoid."""
    latitude, longitude = np.linspace(30.0, 30.01, 5), np.full(5, 10.0)
    sphere, target = "+R=3396000 +no_defs", crs.removeprefix("+proj=longlat ") + " +no_defs"
    step = 4 / 1600
    lat, _lon = np.meshgrid(
        np.arange(32 - step / 2, 28, -step), np.arange(8 + step / 2, 12, step), indexing="ij"
    )
    # Each raster holds the heights that put its own pixels on a sphere with a 3,397,000 m radius.
    a, b = (3396000, 3396000) if "+R" in crs else (3396190, 3376200)
    sine = np.sin(np.radians(lat))
    normal = a / np.sqrt(1 - (1 - (b / a) ** 2) * sine**2)
    axis, equator = (b / a) ** 2 * normal * sine, normal * np.cos(np.radians(lat))
    up_axis, up_equator = sine, np.cos(np.radians(lat))
    projection = axis * up_axis + equator * up_equator
    heights = -projection + np.sqrt(projection**2 - (axis**2 + equator**2) + 3397000**2)
    raster = make_raster(tmp_path / "ground.tif", "mars", heights, f"+proj=longlat {target}")
    to_xyz = pyproj.Transformer.from_crs(f"+proj=longlat {sphere}", f"+proj=geocent {sphere}")
    xyz = np.column_stack(to_xyz.transform(longitude, latitude, np.full(5, 1000.0 + ALTITUDE)))
    track = Track.build(Positions(xyz, np.zeros(5)))
    assert echoes_over(raster, track, "mars").range.min() == pytest.approx(ALTITUDE, abs=1)


def test_facets_without_terrain_data_return_nothing(tmp_path):
    heights = np.zeros((200, 200))
    heights[:, 100:] = np.nan
    raster = make_raster(tmp_path / "half.tif", "moon", heights)
    echoes = echoes_over(raster, make_track("moon"), "moon")
    assert echoes.power.size
    assert not echoes.is_right.any()


def test_interpolation_works_on_terrain_in_degrees(tmp_path):
    """The original reads degrees as meters here and runs out of memory."""
    rows = np.linspace(0, 1000, 2000)[:, None]
    raster = make_raster(tmp_path / "slope.tif", "earth", np.broadcast_to(rows, (2000, 2000)).copy())
    radar = dataclasses.replace(RADAR, interpolation="cubic")
    track = make_track("earth")
    stepped, smooth = (echoes_over(raster, track, "earth", r) for r in (RADAR, radar))
    assert smooth.power.size == stepped.power.size
    assert smooth.range.min() == pytest.approx(stepped.range.min(), abs=1)


def test_dipole_has_no_gain_along_its_axis():
    ray = np.array([[1.0, 0, np.sqrt(0.5)], [0, 1, np.sqrt(0.5)], [0, 0, 0]])
    gain = Simulator._dipole(np.ones(3), ray, np.array([1.0, 0, 0]))
    expected = (np.cos(np.pi / 2 * np.sqrt(0.5)) / np.sqrt(0.5)) ** 2
    np.testing.assert_allclose(gain, [0, 1, expected], atol=1e-12)


def test_repeated_positions_repeat_the_column(tmp_path):
    latitude = np.array([30.0, 30.002, 30.002, 30.002, 30.004])
    ellipsoid = "+R=1737400 +no_defs"
    to_xyz = pyproj.Transformer.from_crs(f"+proj=longlat {ellipsoid}", f"+proj=geocent {ellipsoid}")
    xyz = np.column_stack(to_xyz.transform(np.full(5, 10.0), latitude, np.full(5, float(ALTITUDE))))
    track = Track.build(Positions(xyz, np.zeros(5)))
    assert len(track) == 3
    np.testing.assert_array_equal(track.column, [0, 1, 1, 1, 2])
    raster = make_raster(tmp_path / "flat.tif", "moon", np.zeros((200, 200)))
    products, late = pipeline.simulate_piece(settings("moon"), raster, track)
    assert late == 0
    expected_row = int(2 * ALTITUDE / C / RADAR.sample_time)
    first_rows = (products.combined > 0).argmax(axis=0)
    assert np.abs(first_rows - expected_row).max() <= 1


def test_level_ground_formula_matches_the_simulator(tmp_path):
    """The overlay compares with a formula, which has to fall off with time like the facets do."""
    raster = make_raster(tmp_path / "flat.tif", "moon", np.zeros((400, 400)))
    track = make_track("moon")
    echoes = echoes_over(raster, track, "moon")
    height, radius = np.array([float(ALTITUDE)]), np.array([BODIES["moon"].a])
    nadir = 2 * height / C / RADAR.sample_time
    formula = overlay.level_ground(RADAR.samples, nadir, height, radius, RADAR)[:, 0]
    edges = np.arange(int(nadir[0]) + 10, int(nadir[0]) + 260, 50)
    sample = 2 * echoes.range / C / RADAR.sample_time
    simulated = np.histogram(sample, edges, weights=echoes.power)[0]
    ratio = simulated / np.add.reduceat(formula[: edges[-1]], edges[:-1])
    np.testing.assert_allclose(ratio / ratio.mean(), 1, atol=0.1)

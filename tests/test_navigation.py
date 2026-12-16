"""Track formats, read from small files that are made here."""

import h5py
import numpy as np
import pytest

from simc import navigation
from simc.archives import kaguya

C = 299792458
WGS84 = "+proj=longlat +datum=WGS84 +no_defs"
FIX = [("lat", "f8"), ("lon", "f8"), ("hgt", "f8")]


def fixes(latitudes):
    table = np.zeros(len(latitudes), FIX)
    table["lat"], table["hgt"] = latitudes, 1000
    return table


def test_marsis_record(tmp_path):
    """The layout is from the PDS label: 215 bytes, with the position at byte 63."""
    position = np.array([[3700.0, 0, 0], [0, 0, 3700.0]])
    content = b"".join(bytes(63) + p.astype(">f8").tobytes() + bytes(128) for p in position)
    (tmp_path / "track.dat").write_bytes(content)
    result = navigation.read("GetNav_MARSIS", tmp_path / "track.dat", "")
    np.testing.assert_allclose(result.xyz, position * 1000)
    heights = 3.7e6 - np.array([3396190, 3376200])
    np.testing.assert_allclose(result.datum, 2 * heights / C - 256 / 1.4e6)


def kaguya_file(folder, altitude, delay, extra_rows=0):
    """Write an image and a label like those of JAXA, with altitudes in km and delays in microseconds."""
    records = np.zeros(len(altitude), kaguya.RECORD)
    records["altitude"], records["delay"] = altitude, delay
    good = records["altitude"] > 0
    heights = records["altitude"][good] - records["delay"][good] * C / 2e9
    start = records["altitude"][good].max() - records["delay"][good].min() * C / 2e9
    rows = 1024 + round((start - heights.min()) * 1000 / (kaguya.SAMPLE_TIME * C / 2)) + extra_rows
    (folder / "track.img").write_bytes(records.tobytes() + bytes(rows * len(altitude)))
    (folder / "track.lbl").write_text(f"OBJECT = IMAGE\n  LINE_SAMPLES = {len(altitude)}\n")
    return folder / "track.img"


def test_kaguya_keeps_heights_on_the_same_row(tmp_path, monkeypatch):
    """The delay changes on the way, and one record is broken."""
    path = kaguya_file(tmp_path, [100, 101, 0, 103, 104], [600, 600, 0, 640, 640])
    orbit = np.arange(15.0).reshape(5, 3)
    monkeypatch.setattr(kaguya, "fetch", lambda *_: tmp_path)
    monkeypatch.setattr(kaguya.spice, "positions", lambda *_: orbit)
    result = navigation.read("kaguya", path, "")
    np.testing.assert_array_equal(result.xyz, orbit)
    altitude = np.array([100000, 101000, 102000, 103000, 104000])
    start = altitude - result.datum * C / 2
    np.testing.assert_allclose(start, 104000 - 600e-6 * C / 2, atol=0.1)


def test_kaguya_file_with_unknown_heights_is_refused(tmp_path):
    path = kaguya_file(tmp_path, [100, 101, 102], [600, 600, 600], extra_rows=40)
    with pytest.raises(ValueError, match="heights are unknown"):
        navigation.read("kaguya", path, "")


def test_sharad_with_a_fixed_areoid(mars):
    table = np.loadtxt(mars.track, delimiter=",", usecols=(2, 3, 4, 5))
    own = navigation.read("GetNav_FPBgeom", mars.track, "")
    fixed = navigation.read("GetNav_FPBgeom_PDS", mars.track, "")
    np.testing.assert_allclose(np.linalg.norm(own.xyz, axis=1), 1000 * table[:, 3])
    np.testing.assert_allclose(fixed.datum - own.datum, 2 * (1000 * table[:, 2] - 3396000) / C, atol=1e-15)


def test_sharad_qda(tmp_path):
    rows = [f"1 0 300 0 {latitude} 10 0 0 0 0 0 0 a b" for latitude in (0, 90)]
    (tmp_path / "track.txt").write_text("\n".join(rows))
    result = navigation.read("GetNav_QDAetm", tmp_path / "track.txt", "+proj=longlat +a=3396000 +b=3376000")
    np.testing.assert_allclose(np.linalg.norm(result.xyz, axis=1), [3696000, 3676000])


@pytest.mark.parametrize(
    ("reader", "height", "samples"),
    [
        ("GetNav_LRS", 30000, 2400),
        ("GetNav_ARISE", 500000, 1800),
        ("GetNav_MatisseCeres", 50000, 2400),
        ("GetNav_MatisseEuropa", 50000, 2400),
        ("GetNav_akHypo", 0, 0),
    ],
)
def test_cartesian_track(tmp_path, reader, height, samples):
    (tmp_path / "track.csv").write_text("x,y,z\n1,2,3\n4,5,6\n")
    result = navigation.read(reader, tmp_path / "track.csv", "")
    np.testing.assert_array_equal(result.xyz, [[1, 2, 3], [4, 5, 6]])
    np.testing.assert_allclose(result.datum, 2 * height / C - samples * 37.5e-9)


def test_cartesian_track_without_header(tmp_path):
    (tmp_path / "track.csv").write_text("1,2,3\n4,5,6\n")
    result = navigation.read("GetNav_simpleTest", tmp_path / "track.csv", "")
    np.testing.assert_array_equal(result.xyz, [[1, 2, 3], [4, 5, 6]])


def test_raw_airborne_fixes_are_interpolated(tmp_path):
    """The receiver repeats each fix, which would look like a platform that stops and jumps."""
    with h5py.File(tmp_path / "track.h5", "w") as file:
        file["raw/loc0"] = fixes([60.0, 60.0, 60.2, 60.2, 60.4])
    result = navigation.read("GetNav_akHDF", tmp_path / "track.h5", WGS84)
    steps = np.linalg.norm(np.diff(result.xyz, axis=0), axis=1)
    np.testing.assert_allclose(steps, steps.mean(), rtol=1e-3)


@pytest.mark.parametrize("groups", [("raw",), ("raw", "restack"), ("raw", "restack", "proc")])
def test_most_processed_group_is_used(tmp_path, groups):
    with h5py.File(tmp_path / "track.h5", "w") as file:
        for i, group in enumerate(groups):
            file[f"{group}/gps0"] = fixes([10.0 * i, 10.0 * i + 1])
    result = navigation.read("GetNav_ghogHDF", tmp_path / "track.h5", WGS84)
    latitude = np.degrees(np.arcsin(result.xyz[0, 2] / np.linalg.norm(result.xyz[0])))
    assert latitude == pytest.approx(10 * (len(groups) - 1), abs=0.2)


@pytest.mark.parametrize(
    ("rows", "message"), [("1,2,3\n1,2,3\n", "two different positions"), ("1,2,3\n4,5,nan\n", "not numbers")]
)
def test_unusable_track_is_refused(tmp_path, rows, message):
    (tmp_path / "track.csv").write_text("x,y,z\n" + rows)
    with pytest.raises(ValueError, match=message):
        navigation.read("GetNav_akHypo", tmp_path / "track.csv", "")


def test_airborne_file_without_positions_is_refused(tmp_path):
    h5py.File(tmp_path / "track.h5", "w").close()
    with pytest.raises(ValueError, match="no ext/nav0"):
        navigation.read("GetNav_akHDF", tmp_path / "track.h5", WGS84)

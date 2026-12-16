"""Config files, exports and running simulations from files."""

import dataclasses

import h5py
import numpy as np
import pytest
import rasterio

from simc import cli, config, pipeline


@pytest.mark.parametrize("name", config.bundled())
def test_bundled_instrument_loads(name):
    assert config.load(name).radar.samples > 0


def test_toml_and_ini_files_mean_the_same(mars, tmp_path):
    path = tmp_path / "settings.toml"
    path.write_text("""
outputs = [
    "showNadir", "showFret", "combined", "combinedAdj", "combinedColored", "left", "right", "binary",
    "echomap", "echomapAdj", "echomapColored", "echomapGeoref", "nadir", "fret",
]

[navigation]
navsys = "+proj=longlat +a=3396190 +no_defs"
navfunc = "GetNav_FPBgeom"

[simParams]
body = "mars"
dt = 37.5e-9
traceSamples = 3600
demBump = true
swathAngle = 6

[facetParams]
atDist = 400
ctDist = 45000
atStep = 200
ctStep = 30
""")
    assert config.load(path) == mars.settings


@pytest.mark.parametrize("text", ["navigation = 3", "[simParams", ""])
def test_bad_toml_is_refused(tmp_path, text):
    path = tmp_path / "settings.toml"
    path.write_text(text)
    with pytest.raises(config.ConfigError):
        config.load(path)


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("body = mars", "body = pluto", "body must be one of"),
        ("ctStep = 30", "ctStep = 70", "ctDist must be a positive whole multiple"),
        ("dt = 3.75e-08", "dt = fast", "dt in simParams has an invalid value"),
        ("traceSamples = 3600\n", "", "Not set: traceSamples"),
        ("combined = True", "combined = maybe", "combined in outputs"),
        ("GetNav_FPBgeom", "__import__('os').abort", "navfunc must be one of"),
        ("[facetParams]", "[other]", "no facetParams section"),
    ],
)
def test_bad_config_is_refused(mars, tmp_path, old, new, message):
    text = (mars.folder / "config.ini").read_text()
    assert old in text
    path = tmp_path / "config.ini"
    path.write_text(text.replace(old, new, 1))
    with pytest.raises(config.ConfigError, match=message):
        config.load(path)


def test_colored_echo_map_does_not_need_the_others(mars, tmp_path):
    settings = dataclasses.replace(mars.settings, outputs=config.OutputConfig(echo_map_colored=True))
    output = mars.run(tmp_path, settings=settings)
    assert output("echomapColored.png").exists()
    assert not output("echomapAdj.png").exists()


def test_processes_do_not_change_the_result(mars, tmp_path):
    one, two = (mars.run(tmp_path / str(jobs), jobs=jobs) for jobs in (1, 2))
    for name in ("combined.img", "echomapAdj.png", "firstReturn.csv", "nadir.csv"):
        assert one(name).read_bytes() == two(name).read_bytes()
    with rasterio.open(one("echomap.tif")) as a, rasterio.open(two("echomap.tif")) as b:
        np.testing.assert_allclose(a.read(1), b.read(1), rtol=1e-6)


def test_facet_export_holds_the_simulated_facets(moon, tmp_path):
    """The lunar studies use this file. In the original it only holds zeros."""
    outputs = config.OutputConfig(binary=True, facets_hdf5=True, facets_csv=True)
    output = moon.run(tmp_path, settings=dataclasses.replace(moon.settings, outputs=outputs))
    image = np.fromfile(output("combined.img"), "<f4").reshape(5500, -1)
    with h5py.File(output("out.h5")) as file:
        power, time = file["facets_pwr"][:], file["facets_twtt"][:]
        assert power.shape == (60, 12000)
        np.testing.assert_allclose(np.nansum(power, axis=1), image.sum(axis=0), rtol=1e-5)
        datum = 2 * 30000 / 299792458 - 2400 * 37.5e-9
        row = ((np.nanmin(time, axis=1) - datum) / 37.5e-9).astype(int)
        np.testing.assert_array_equal(row, (image > 0).argmax(axis=0))
        assert np.nanmin(file["facets_center_lat"][:]) > -45
        assert 0 <= np.nanmin(file["facets_theta"][:]) < np.nanmax(file["facets_theta"][:]) < 90
        assert np.nanmax(file["facets_phi"][:]) <= 360
        table = np.loadtxt(output("fcalc_0.csv"), delimiter=",", skiprows=1)
        np.testing.assert_allclose(table[:, 1], time[0][np.isfinite(time[0])], rtol=1e-5)


def test_echo_map_lies_on_the_terrain(mars, tmp_path):
    output = mars.run(tmp_path)
    with rasterio.open(output("echomap.tif")) as image, rasterio.open(mars.terrain) as ground:
        assert image.crs.to_dict() == ground.crs.to_dict()
        for side in ("left", "bottom", "right", "top"):
            assert abs(getattr(image.bounds, side) - getattr(ground.bounds, side)) < 250 * ground.res[0]
        values = image.read(1)
        assert (values < 0).any()
        assert np.isfinite(values).all()


def test_mistyped_terrain_keeps_earlier_results(moon, tmp_path):
    outputs = config.OutputConfig(facets_hdf5=True)
    settings = dataclasses.replace(moon.settings, outputs=outputs)
    facets = tmp_path / f"{moon.track.stem}_out.h5"
    facets.write_text("earlier")
    with pytest.raises(OSError, match="No such file"):
        pipeline.run(settings, moon.track, tmp_path / "typo.tif", tmp_path, jobs=1)
    assert facets.read_text() == "earlier"


def test_command_line(mars, tmp_path, capsys):
    arguments = [str(mars.folder / "config.ini"), "-n", str(mars.track), "-d", str(mars.terrain)]
    assert cli.main([*arguments, "-o", str(tmp_path), "-j", "1"]) == 0
    assert (tmp_path / "s_00168901_geom_combined.png").exists()
    assert "simc" in (tmp_path / "s_00168901_geom_simLog.txt").read_text()
    assert cli.main([*arguments[:3], "-o", str(tmp_path)]) == 2
    assert "Not given: -d or demPath" in capsys.readouterr().err


def test_track_outside_of_the_terrain_is_an_error(mars, moon, tmp_path, capsys):
    arguments = [str(mars.folder / "config.ini"), "-n", str(mars.track), "-d", str(moon.terrain)]
    assert cli.main([*arguments, "-o", str(tmp_path)]) == 2
    assert "outside" in capsys.readouterr().err

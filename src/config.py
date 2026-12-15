"""Read and check the settings of a simulation.

Config files keep the setting names of simc 1, such as atDist. The classes here use longer names, and
_named() links the two.
"""

import configparser
import logging
import tomllib
from dataclasses import MISSING, dataclass, field, fields
from importlib.resources import files
from pathlib import Path
from typing import Any

from .navigation import READERS

log = logging.getLogger(__name__)

BOOLEANS = {"true": True, "t": True, "false": False, "f": False}

# What demInterp accepts. The original only had False and True.
INTERPOLATIONS = {
    "false": "none",  # flat steps the size of a terrain pixel
    "f": "none",
    "true": "cubic",  # cubic surface through a coarse grid
    "t": "cubic",
    "cells": "cells",  # straight lines between terrain pixels, like the PDS archive
}


class ConfigError(ValueError):
    """The settings cannot be used.

    The message names the setting as it is written in the config file.
    """


@dataclass(frozen=True)
class Body:
    """The reference ellipsoid of a planet or moon, in meters.

    Latitudes, longitudes and heights in the output tables refer to it. The terrain file has its own.
    """

    a: float
    b: float


BODIES = {
    "mars": Body(3396190, 3376200),
    "moon": Body(1737400, 1737400),
    "earth": Body(6378137, 6356752.314245),
    "ceres": Body(470000, 470000),
    "europa": Body(1560800, 1560800),
}


def _named(name: str, default: Any = MISSING) -> Any:
    """Declare a field that config files know by another name.

    A field without a default has to be in the config file.
    """
    return field(default=default, metadata={"name": name})


@dataclass(frozen=True)
class TrackConfig:
    """How to read the track file: the [navigation] section.

    The reader is a name in navigation.READERS. The coordinate system is a PROJ string, and readers of
    formats with fixed coordinates ignore it.
    """

    coordinate_system: str = _named("navsys")
    reader: str = _named("navfunc")

    def __post_init__(self) -> None:
        if self.reader not in READERS:
            raise ConfigError(f"navfunc must be one of {', '.join(sorted(READERS))}, not {self.reader!r}")


@dataclass(frozen=True)
class RadarConfig:
    """The radar and how it meets the ground: the [simParams] section.

    The sample time and the number of samples set the height of the radar image.
    """

    body: str = _named("body")
    sample_time: float = _named("dt")  # seconds
    samples: int = _named("traceSamples")
    speed_of_light: float = _named("speedLight", 299792458)
    extend_edges: bool = _named("demBump", False)  # use the nearest edge pixel beyond the terrain
    interpolation: str = _named("demInterp", "none")  # a value of INTERPOLATIONS
    antenna_pattern: str = _named("antenna_pattern", "none")
    swath_angle: float = _named("swathAngle", 0)  # degrees across track that count as the center

    def __post_init__(self) -> None:
        if self.body not in BODIES:
            raise ConfigError(f"body must be one of {', '.join(BODIES)}, not {self.body!r}")
        if self.antenna_pattern not in ("none", "half_wave_dipole"):
            raise ConfigError(
                f"antenna_pattern must be none or half_wave_dipole, not {self.antenna_pattern!r}"
            )
        if min(self.sample_time, self.samples, self.speed_of_light) <= 0:
            raise ConfigError("dt, traceSamples and speedLight must be positive")


@dataclass(frozen=True)
class GridConfig:
    """The grid of facets around the platform: the [facetParams] section.

    All values are in meters. Distances reach to each side, so the grid is twice as long and wide.
    """

    along_distance: float = _named("atDist")
    across_distance: float = _named("ctDist")
    along_step: float = _named("atStep")
    across_step: float = _named("ctStep")

    def __post_init__(self) -> None:
        for name, distance, step in (
            ("at", self.along_distance, self.along_step),
            ("ct", self.across_distance, self.across_step),
        ):
            if step <= 0 or distance < step or distance % step:
                raise ConfigError(f"{name}Dist must be a positive whole multiple of {name}Step")

    @property
    def along_count(self) -> int:
        """Number of facet rows ahead of the platform.

        There are as many behind it.
        """
        return int(self.along_distance // self.along_step)

    @property
    def across_count(self) -> int:
        """Number of facet columns to the left of the platform.

        There are as many to the right of it.
        """
        return int(self.across_distance // self.across_step)


@dataclass(frozen=True)
class OutputConfig:
    """Which files to write: the outputs list, or the [outputs] section of an .ini file.

    The draw settings add lines to the adjusted image. The others each stand for one file.
    """

    draw_nadir: bool = _named("showNadir", False)
    draw_first_return: bool = _named("showFret", False)
    combined: bool = _named("combined", False)
    combined_adjusted: bool = _named("combinedAdj", False)
    combined_colored: bool = _named("combinedColored", False)
    left: bool = _named("left", False)
    right: bool = _named("right", False)
    binary: bool = _named("binary", False)
    echo_map: bool = _named("echomap", False)
    echo_map_adjusted: bool = _named("echomapAdj", False)
    echo_map_colored: bool = _named("echomapColored", False)
    echo_map_georeferenced: bool = _named("echomapGeoref", False)
    nadir_table: bool = _named("nadir", False)
    first_return_table: bool = _named("fret", False)
    facets_csv: bool = _named("exportFacetsArray", False)
    facets_hdf5: bool = _named("exportFacetsArrayH5", False)

    @property
    def facets(self) -> bool:
        """Whether to export every single facet.

        This makes very large files, and the simulation then runs in one process.
        """
        return self.facets_csv or self.facets_hdf5


@dataclass(frozen=True)
class Config:
    """All settings of a simulation.

    The paths are optional, because the command line can give them instead.
    """

    track: TrackConfig
    radar: RadarConfig
    grid: GridConfig
    outputs: OutputConfig = field(default_factory=OutputConfig)
    track_path: str | None = None
    terrain_path: str | None = None
    output_folder: str | None = None


# What to write if a .toml file does not say.
STANDARD_OUTPUTS = (
    *("showNadir", "showFret", "combined", "combinedAdj", "left", "right", "binary"),
    *("echomap", "echomapAdj", "nadir", "fret"),
)

# Settings of simc 1 that have no effect.
RETIRED = {"centerplane", "red"}


type Sections = dict[str, dict[str, str]]  # every setting as text, with lower-case names


def _from_toml(table: dict[str, Any]) -> Sections:
    """Turn a parsed .toml file into sections of text.

    Text is what .ini files hold, so both formats share the checks in _section().
    """
    outputs = dict.fromkeys(table.get("outputs", STANDARD_OUTPUTS), True)
    return {
        name: {key.lower(): str(value) for key, value in section.items()}
        for name, section in (table | {"outputs": outputs}).items()
    }


def _from_ini(text: str) -> Sections:
    """Parse a config file of simc 1.

    Interpolation is off, because a % sign in a path has no special meaning there.
    """
    parser = configparser.ConfigParser(interpolation=None)
    parser.read_string(text)
    return {name: dict(parser.items(name)) for name in parser.sections()}


def _section[T](sections: Sections, name: str, cls: type[T]) -> T:
    """Build one of the settings classes from its section.

    Unknown settings only cause a warning, so that older and newer files still load.
    """
    if name not in sections:
        raise ConfigError(f"The config file has no {name} section")
    known = {f.metadata["name"].lower(): f for f in fields(cls)}  # type: ignore[arg-type]
    values: dict[str, Any] = {}
    for key, text in sections[name].items():
        if key in RETIRED:
            continue
        if key not in known:
            log.warning("Ignoring unknown setting %r in %s", key, name)
            continue
        try:
            values[known[key].name] = _value(key, text, known[key].type)
        except (KeyError, ValueError):
            setting = known[key].metadata["name"]
            raise ConfigError(f"{setting} in {name} has an invalid value: {text!r}") from None
    missing = [f.metadata["name"] for f in known.values() if f.default is MISSING and f.name not in values]
    if missing:
        raise ConfigError(f"{name} is missing a setting. Not set: {', '.join(missing)}")
    return cls(**values)


def _value(key: str, text: str, kind: Any) -> Any:
    """Convert the text of a setting to the type of its field.

    Raises KeyError or ValueError if the text has no meaning for that setting.
    """
    if key == "deminterp":
        return INTERPOLATIONS[text.lower()]
    if key == "antenna_pattern":
        return "none" if text.lower() in ("", "false", "none") else text
    return BOOLEANS[text.lower()] if kind is bool else kind(text)


def bundled() -> dict[str, dict[str, Any]]:
    """Read the instruments that come with simc.

    Returns the contents of instruments.toml, with the settings of each instrument under its name.
    """
    return tomllib.loads(files("simc").joinpath("instruments.toml").read_text(encoding="utf-8"))


def load(source: str | Path) -> Config:
    """Read settings from a .toml file, an .ini file of simc 1, or a bundled instrument.

    A file wins over an instrument with the same name. Raises ConfigError if the settings cannot be used.
    """
    path, instruments = Path(source), bundled()
    try:
        if path.is_file():
            text = path.read_text(encoding="utf-8")
            sections = _from_toml(tomllib.loads(text)) if path.suffix == ".toml" else _from_ini(text)
        elif str(source) in instruments:
            sections = _from_toml(instruments[str(source)])
        else:
            names = ", ".join(instruments)
            raise ConfigError(f"{source} is neither a file nor a bundled instrument ({names})")
    except (tomllib.TOMLDecodeError, configparser.Error, AttributeError) as error:
        raise ConfigError(f"Cannot parse {source}: {error}") from None
    paths = {key: text or None for key, text in sections.get("paths", {}).items()}
    if paths.get("sigpath"):
        log.warning("Ignoring sigPath. Coherent simulation was never finished.")
    return Config(
        track=_section(sections, "navigation", TrackConfig),
        radar=_section(sections, "simParams", RadarConfig),
        grid=_section(sections, "facetParams", GridConfig),
        outputs=_section(sections, "outputs", OutputConfig),
        track_path=paths.get("navpath"),
        terrain_path=paths.get("dempath"),
        output_folder=paths.get("outpath"),
    )

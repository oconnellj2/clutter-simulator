"""Read and check simulation settings."""

import configparser
import logging
import tomllib
from dataclasses import dataclass, field, fields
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
    """The settings cannot be used."""


@dataclass(frozen=True)
class Body:
    """Reference ellipsoid that output latitudes, longitudes and heights refer to, in meters."""

    a: float
    b: float


BODIES = {
    "mars": Body(3396190, 3376200),
    "moon": Body(1737400, 1737400),
    "earth": Body(6378137, 6356752.314245),
    "ceres": Body(470000, 470000),
    "europa": Body(1560800, 1560800),
}


@dataclass(frozen=True)
class Navigation:
    navsys: str
    navfunc: str

    def __post_init__(self) -> None:
        if self.navfunc not in READERS:
            raise ConfigError(f"navfunc must be one of {', '.join(sorted(READERS))}, not {self.navfunc!r}")


@dataclass(frozen=True)
class Radar:
    """The simParams section."""

    body: str
    dt: float  # seconds per sample
    tracesamples: int
    speedlight: float = 299792458
    dembump: bool = False  # use the nearest edge pixel beyond the edge of the terrain
    deminterp: str = "none"  # one of INTERPOLATIONS
    antenna_pattern: str = "none"
    swathangle: float = 0  # degrees across track that count as the center

    def __post_init__(self) -> None:
        if self.body not in BODIES:
            raise ConfigError(f"body must be one of {', '.join(BODIES)}, not {self.body!r}")
        if self.antenna_pattern not in ("none", "half_wave_dipole"):
            raise ConfigError(
                f"antenna_pattern must be none or half_wave_dipole, not {self.antenna_pattern!r}"
            )
        if min(self.dt, self.tracesamples, self.speedlight) <= 0:
            raise ConfigError("dt, traceSamples and speedLight must be positive")


@dataclass(frozen=True)
class FacetGrid:
    """The facetParams section, in meters. Distances go to each side of the platform."""

    atdist: float
    ctdist: float
    atstep: float
    ctstep: float

    def __post_init__(self) -> None:
        for name, distance, step in (("at", self.atdist, self.atstep), ("ct", self.ctdist, self.ctstep)):
            if step <= 0 or distance < step or distance % step:
                raise ConfigError(f"{name}Dist must be a positive whole multiple of {name}Step")

    @property
    def along(self) -> int:
        """Facet rows on each side of the platform."""
        return int(self.atdist // self.atstep)

    @property
    def across(self) -> int:
        """Facet columns on each side of the platform."""
        return int(self.ctdist // self.ctstep)


@dataclass(frozen=True)
class Outputs:
    """Which files to write."""

    shownadir: bool = False
    showfret: bool = False
    combined: bool = False
    combinedadj: bool = False
    combinedcolored: bool = False
    left: bool = False
    right: bool = False
    binary: bool = False
    echomap: bool = False
    echomapadj: bool = False
    echomapcolored: bool = False
    echomapgeoref: bool = False
    nadir: bool = False
    fret: bool = False
    exportfacetsarray: bool = False
    exportfacetsarrayh5: bool = False

    @property
    def facets(self) -> bool:
        return self.exportfacetsarray or self.exportfacetsarrayh5


@dataclass(frozen=True)
class Config:
    navigation: Navigation
    radar: Radar
    grid: FacetGrid
    outputs: Outputs = field(default_factory=Outputs)
    navpath: str | None = None
    dempath: str | None = None
    outpath: str | None = None


# What to write if a .toml file does not say.
STANDARD_OUTPUTS = (
    *("showNadir", "showFret", "combined", "combinedAdj", "left", "right", "binary"),
    *("echomap", "echomapAdj", "nadir", "fret"),
)

# Settings of simc 1 that have no effect.
RETIRED = {"centerplane", "red"}


type Sections = dict[str, dict[str, str]]  # every setting as text, with lower-case names


def _from_toml(table: dict[str, Any]) -> Sections:
    outputs = dict.fromkeys(table.get("outputs", STANDARD_OUTPUTS), True)
    return {
        name: {key.lower(): str(value) for key, value in section.items()}
        for name, section in (table | {"outputs": outputs}).items()
    }


def _from_ini(text: str) -> Sections:
    """The config files of simc 1."""
    parser = configparser.ConfigParser(interpolation=None)
    parser.read_string(text)
    return {name: dict(parser.items(name)) for name in parser.sections()}


def _section[T](sections: Sections, name: str, cls: type[T]) -> T:
    if name not in sections:
        raise ConfigError(f"The config file has no {name} section")
    known = {f.name: f.type for f in fields(cls)}  # type: ignore[arg-type]
    values: dict[str, object] = {}
    for key, text in sections[name].items():
        if key in RETIRED:
            continue
        if key not in known:
            log.warning("Ignoring unknown setting %r in %s", key, name)
            continue
        try:
            if known[key] is bool:
                values[key] = BOOLEANS[text.lower()]
            elif key == "deminterp":
                values[key] = INTERPOLATIONS[text.lower()]
            elif key == "antenna_pattern":
                values[key] = "none" if text.lower() in ("", "false", "none") else text
            else:
                values[key] = known[key](text)  # type: ignore[operator]
        except (KeyError, ValueError):
            raise ConfigError(f"{key} in {name} has an invalid value: {text!r}") from None
    try:
        return cls(**values)
    except TypeError:
        missing = [f.name for f in fields(cls) if f.name not in values]  # type: ignore[arg-type]
        raise ConfigError(f"{name} is missing a setting. Not set: {', '.join(missing)}") from None


def bundled() -> dict[str, dict[str, Any]]:
    """The settings in instruments.toml, by name."""
    return tomllib.loads(files("simc").joinpath("instruments.toml").read_text())


def load(source: str | Path) -> Config:
    """Read a .toml file, an .ini file of simc 1, or the bundled settings with that name."""
    path, instruments = Path(source), bundled()
    try:
        if path.is_file():
            text = path.read_text()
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
        navigation=_section(sections, "navigation", Navigation),
        radar=_section(sections, "simParams", Radar),
        grid=_section(sections, "facetParams", FacetGrid),
        outputs=_section(sections, "outputs", Outputs),
        navpath=paths.get("navpath"),
        dempath=paths.get("dempath"),
        outpath=paths.get("outpath"),
    )

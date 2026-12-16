"""Run simc from the command line.

There are two forms. "simc CONFIG -n TRACK ..." simulates files of your own, as in simc 1. "simc run ID" and
the other commands work with observations in the archives of NASA and JAXA.
"""

import argparse
import dataclasses
import logging
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import NoReturn

import numpy as np

from . import __version__, archives, cache, config, output, pipeline, places, search, validation
from .archives import SHARAD
from .archives.maps import lola
from .progress import Progress
from .result import Result
from .terrain import TerrainFile

BODY_NAMES = {"mars": "Mars", "moon": "the Moon", "earth": "Earth"}

COMMANDS = ("find", "run", "fetch", "validate", "cache")
NEARBY = 25  # km, how far find looks around a place

log = logging.getLogger(__name__)


def _date(text: str) -> datetime:
    """Read a date that can leave out the month or the day.

    Missing parts become the first month or day.
    """
    try:
        return datetime.fromisoformat(text + "-01" * (2 - text.count("-")))
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a date like 2008, 2008-05 or 2008-05-17") from None


class _Parser(argparse.ArgumentParser):
    """Reports mistakes in one line, without the list of all options."""

    def error(self, message: str) -> NoReturn:
        """Print the message and stop."""
        self.exit(2, f"Error: {message}\n")


def _add_run_options(parser: argparse.ArgumentParser) -> None:
    """Add the options that every simulating command has.

    They change how the simulation runs, and never its result.
    """
    parser.add_argument("-j", "--jobs", type=int, help="number of processes (default: one per CPU core)")
    parser.add_argument(
        "-p",
        "--progress",
        action=argparse.BooleanOptionalAction,
        help="show the progress (default: if this is a terminal)",
    )


def _simulate_parser() -> argparse.ArgumentParser:
    """Describe the form that simulates files of your own.

    The file options override the paths in the config file, so one config can serve many tracks.
    """
    parser = _Parser(
        prog="simc",
        description="Simulate radar surface clutter from your own files.",
        epilog=f"Other commands: {', '.join(COMMANDS)}. See simc COMMAND --help.",
    )
    parser.add_argument("config", help="settings file (.toml or .ini), or an instrument such as sharad_fpb")
    parser.add_argument("-n", dest="navigation", help="track file, instead of navPath in the config")
    parser.add_argument("-d", dest="terrain", help="terrain file, instead of demPath in the config")
    parser.add_argument("-o", dest="output", help="output folder, instead of outPath in the config")
    parser.add_argument("--version", action="version", version=f"simc {__version__}")
    _add_run_options(parser)
    return parser


def _command_parser() -> argparse.ArgumentParser:
    """Describe the named commands: find, run, fetch, validate and cache.

    main() only uses this parser if the first argument is one of COMMANDS.
    """
    parser = _Parser(prog="simc")
    commands = parser.add_subparsers(dest="command", required=True)

    find = commands.add_parser("find", help="find observations by place and date")
    find.add_argument("place", nargs="*", help="name of a place, such as Olympus Mons")
    find.add_argument("--body", choices=places.BODIES, help="default: where the place is, or mars")
    find.add_argument(
        "--near", nargs="+", type=float, metavar=("LAT", "LON"), help="coordinates, instead of a name"
    )
    find.add_argument(
        "--within", type=float, metavar="KM", help=f"default: {NEARBY} km, or the size of the place"
    )
    find.add_argument("--since", type=_date, metavar="DATE", help="first day, as 2007, 2007-05 or 2007-05-01")
    find.add_argument("--until", type=_date, metavar="DATE", help="the day after the last")
    find.add_argument("-n", "--limit", type=int, default=20, help="most to show (default: %(default)s)")

    run = commands.add_parser("run", help="simulate an observation, and download what it needs")
    run.add_argument("observation", help="ID from SHARAD, MARSIS or Kaguya, such as s_00168901")
    run.add_argument("-c", "--config", help="settings file, or the name of an instrument")
    run.add_argument(
        "-o", "--output", default="output", help="where to make a folder for it (default: %(default)s)"
    )
    run.add_argument(
        "--open",
        action=argparse.BooleanOptionalAction,
        help="show the picture at the end (default: if this is a terminal)",
    )
    run.add_argument("--no-overlay", action="store_true", help="skip the comparison with the radar image")
    _add_run_options(run)

    fetch = commands.add_parser("fetch", help="download the input data of observations, or the lunar terrain")
    fetch.add_argument("what", nargs="+", help="observation IDs, or moon")

    validate = commands.add_parser("validate", help="compare with NASA's simulation or the radar image")
    validate.add_argument("observations", nargs="+", metavar="observation")
    _add_run_options(validate)

    stored = commands.add_parser("cache", help="look after the downloaded files")
    stored.add_argument("action", choices=("path", "list", "verify", "clear"))
    return parser


def _inputs(observation: str, settings: config.Config) -> tuple[Path, Path]:
    """Download the track and the terrain of an observation.

    Files in the cache are not downloaded again.
    """
    archive = archives.archive_of(observation)
    try:
        track = archive.track(observation)
    except cache.MissingError as error:
        raise cache.DataError(
            f"The {archive.radar} archive has no observation {observation}. "
            'To find some that exist, try: make find "Olympus Mons"'
        ) from error
    return track, archive.terrain(observation, _reach(settings))


def _reach(settings: config.Config) -> float:
    """Return how far from the track the simulation needs terrain, in meters.

    That is the distance to the corners of the facet grid.
    """
    return float(np.hypot(settings.grid.along_distance, settings.grid.across_distance))


def _validate(args: argparse.Namespace) -> bool:
    """Simulate observations, and compare them with NASA's simulations or else with the radar images.

    Prints a report for each one. Returns False if any of them does not clearly match.
    """
    passed = True
    for name in args.observations:
        archive = archives.archive_of(name)
        settings = config.load(archive.instrument)
        settings = dataclasses.replace(settings, outputs=config.OutputConfig(binary=True))
        comparison: validation.Comparison | validation.ImageComparison
        if archive is SHARAD:
            archived, returns = validation.read_archive(*SHARAD.simulation(name))
            terrain = SHARAD.terrain(name, _reach(settings), like_archive=True)
            result = _in_memory(name, settings, SHARAD.track(name), terrain, args)
            nadir, first = result.locations(result.nadir), result.locations(result.first)
            comparison = validation.compare(result.combined, nadir, first, archived, returns)
        else:
            measured = archive.radar_image(name)
            if measured is None:
                raise cache.DataError(f"simc cannot read the radar images of {archive.radar} to compare with")
            result = _in_memory(name, settings, *_inputs(name, settings), args)
            nadir = result.locations(result.nadir)
            comparison = validation.compare_image(result.combined, nadir, measured, settings.radar)
        print(f"{name}\n{comparison}\n")
        passed &= comparison.passed
    return passed


def _in_memory(
    name: str, settings: config.Config, track: Path, terrain: Path, args: argparse.Namespace
) -> Result:
    """Simulate an observation without writing files."""
    positions = pipeline.read_track(settings, track)
    with Progress(name, len(positions), "columns", enabled=args.progress) as bar:
        return pipeline.simulate(settings, positions, TerrainFile.open(terrain), jobs=args.jobs, bar=bar)


def _place(args: argparse.Namespace) -> tuple[list[tuple[float, float]], float, str]:
    """Work out where to search: the places, the distance around them in km, and the body.

    A named feature is searched as far as its edge. A name that Mars shares with the Moon means the one on
    Mars, unless the body is given. Glaciers that share a name are all searched.
    """
    name = " ".join(args.place)
    if name and args.near:
        raise ValueError("Give the name of a place or its coordinates, not both")
    if not name:
        within, body = args.within or NEARBY, args.body or "mars"
        if not args.near:
            return [], within, body
        if len(args.near) != 2 or abs(args.near[0]) > 90 or abs(args.near[1]) > 360:
            raise ValueError('Coordinates are a latitude and an east longitude, such as NEAR="18.6 226"')
        return [(args.near[0], args.near[1])], within, body
    found = places.look_up(name, args.body)
    here = [place for place in found if place.body == found[0].body]
    for place in here:
        size = f", {place.diameter:,.0f} km across" if place.diameter else ""
        where = f"{place.latitude:.1f} N, {place.longitude:.1f} E{size}"
        print(f"{place.name} on {BODY_NAMES[place.body]}: {where}", file=sys.stderr)
    for body in dict.fromkeys(place.body for place in found if place not in here):
        print(f"There is another on {BODY_NAMES[body]}. For that, add BODY={body}", file=sys.stderr)
    within = args.within or max(NEARBY, *(place.diameter / 2 for place in here))
    return [(place.latitude, place.longitude) for place in here], within, here[0].body


def _find(args: argparse.Namespace) -> bool:
    """Print the observations near a place or in a period.

    Returns False if there are none.
    """
    near, within, body = _place(args)
    archive = next(a for a in archives.ARCHIVES if a.body == body and a.observations() is not None)
    found = search.find(archive, near, within, args.since, args.until)
    for row in found.head(args.limit).itertuples():
        distance = f"{row.distance:6.1f} km away" if near else ""
        print(
            f"{row.id}  {row.start:%Y-%m-%d %H:%M}  "
            f"{row.start_latitude:6.1f} to {row.stop_latitude:5.1f} N  "
            f"{row.start_longitude:5.1f} to {row.stop_longitude:5.1f} E  {distance}".rstrip()
        )
    if found.empty:
        where = f" within {within:,.0f} km" if near else ""
        wider = f" a larger distance, such as WITHIN={4 * within:.0f}" if near else ""
        other = " other dates" if args.since or args.until else ""
        hint = " or".join(filter(None, (wider, other)))
        print(f"No {archive.radar} observations{where}. Try{hint}", file=sys.stderr)
        return False
    shown = min(len(found), args.limit)
    example = found["id"][0]
    print(
        f"{shown} of {len(found):,} {archive.radar} observations. Next: make run {example}", file=sys.stderr
    )
    return True


def _open(picture: Path) -> None:
    """Show a picture in the usual program of the desktop, if there is one.

    Does nothing on servers, and never fails.
    """
    remote = "SSH_CONNECTION" in os.environ
    desktop = sys.platform == "darwin" or "DISPLAY" in os.environ or "WAYLAND_DISPLAY" in os.environ
    program = shutil.which("open" if sys.platform == "darwin" else "xdg-open")
    if program and desktop and not remote:
        # Not waited for, because some programs run until the user closes the picture.
        quiet = subprocess.DEVNULL
        subprocess.Popen([program, picture], stdin=quiet, stdout=quiet, stderr=quiet, start_new_session=True)  # noqa: S603


def _run(args: argparse.Namespace) -> bool:
    """Simulate an observation from an archive, into a folder of its own.

    Without its radar image there is no overlay, but the simulation still runs.
    """
    archive = archives.archive_of(args.observation)
    settings = config.load(args.config or archive.instrument)
    track, terrain = _inputs(args.observation, settings)
    measured = None
    if not args.no_overlay:
        try:
            measured = archive.radar_image(args.observation)
        except cache.DataError as error:
            log.warning("No overlay: %s", error)
    folder = Path(args.output) / args.observation
    folder.parent.mkdir(parents=True, exist_ok=True)
    # Earlier results stay until this run has finished.
    with tempfile.TemporaryDirectory(dir=folder.parent, prefix=f".{args.observation}_") as new:
        pipeline.run(
            settings,
            track,
            terrain,
            new,
            prefix="",
            jobs=args.jobs,
            progress=args.progress,
            measured=measured,
        )
        output.replace_results(Path(new), folder)
    picture = next((folder / name for name in output.PICTURES if (folder / name).exists()), None)
    print(f"Done. Look at {picture} first" if picture else f"Done. The results are in {folder}/")
    if picture and (sys.stdout.isatty() if args.open is None else args.open):
        _open(picture)
    return True


def _cache(action: str) -> bool:
    """Show, check or empty the cache.

    Returns False if the check finds damaged files.
    """
    if action == "path":
        print(cache.cache_folder())
    elif action == "list":
        total = 0
        for path in cache.cached_files():
            size = path.stat().st_size
            total += size
            print(f"{size / 1e6:9.1f} MB  {path.relative_to(cache.cache_folder())}")
        print(f"{total / 1e6:9.1f} MB  total")
    elif action == "verify":
        damaged = cache.damaged_files()
        print("\n".join(f"damaged: {path}" for path in damaged) or "All files match their checksums.")
        return not damaged
    else:
        cache.clear()
    return True


def _command(args: argparse.Namespace) -> bool:
    """Carry out a named command.

    Returns False if it ran but found a problem, such as a simulation that does not match.
    """
    if args.command == "find":
        return _find(args)
    if args.command == "run":
        return _run(args)
    if args.command == "validate":
        return _validate(args)
    if args.command == "cache":
        return _cache(args.action)
    for what in args.what:
        if what == "moon":
            print(lola())
        else:
            print(*_inputs(what, config.load(archives.archive_of(what).instrument)), sep="\n")
    return True


def _simulate(args: argparse.Namespace) -> bool:
    """Simulate files of the user's own.

    Paths come from the command line first, and then from the config file.
    """
    settings = config.load(args.config)
    navigation = args.navigation or settings.track_path
    terrain = args.terrain or settings.terrain_path
    folder = args.output or settings.output_folder
    if not (navigation and terrain and folder):
        named = (("-n or navPath", navigation), ("-d or demPath", terrain), ("-o or outPath", folder))
        raise config.ConfigError(f"Not given: {', '.join(name for name, path in named if not path)}")
    pipeline.run(settings, navigation, terrain, folder, jobs=args.jobs, progress=args.progress)
    print(f"Done. The results are in {folder}/")
    return True


def main(argv: list[str] | None = None) -> int:
    """Run simc and return its exit status.

    The status is 0 for success, 1 if a check failed or nothing was found, 2 if the input cannot be used, and
    130 after Ctrl-C.
    """
    logging.basicConfig(format="%(levelname)s: %(message)s")
    logging.addLevelName(logging.WARNING, "Warning")
    argv = sys.argv[1:] if argv is None else argv
    is_command = bool(argv) and argv[0] in COMMANDS
    args = (_command_parser() if is_command else _simulate_parser()).parse_args(argv)
    try:
        return 0 if (_command if is_command else _simulate)(args) else 1
    except (config.ConfigError, cache.DataError, OSError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        signal.signal(signal.SIGINT, signal.SIG_IGN)  # it can arrive twice, from the terminal and from uv
        print("\nStopped. Run the same command to start again. Finished downloads are kept.", file=sys.stderr)
        return 130

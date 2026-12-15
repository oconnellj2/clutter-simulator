"""Command line interface."""

import argparse
import dataclasses
import logging
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from simc import __version__, config, data, pipeline, validation

COMMANDS = ("run", "fetch", "validate", "cache")


def _add_run_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-j", "--jobs", type=int, help="number of processes (default: one per CPU core)")
    parser.add_argument("-p", "--progress", action="store_true", help="show a progress bar")


def _simulate_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="simc",
        description="Simulate radar surface clutter from your own files.",
        epilog=f"Other commands: {', '.join(COMMANDS)}. See simc COMMAND --help.",
    )
    parser.add_argument("config", help="config file (.ini), or the name of a bundled one such as sharad_fpb")
    parser.add_argument("-n", dest="navigation", help="track file, instead of navPath in the config")
    parser.add_argument("-d", dest="terrain", help="terrain file, instead of demPath in the config")
    parser.add_argument("-o", dest="output", help="output folder, instead of outPath in the config")
    parser.add_argument("--version", action="version", version=f"simc {__version__}")
    _add_run_options(parser)
    return parser


def _command_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="simc")
    commands = parser.add_subparsers(dest="command", required=True)

    run = commands.add_parser("run", help="simulate a SHARAD or MARSIS observation with data from the PDS")
    run.add_argument("observation", help="ID such as s_00168901 (SHARAD) or e_08700 (MARSIS)")
    run.add_argument("-c", "--config", help="config file, or the name of a bundled one")
    run.add_argument("-o", "--output", default="output", help="output folder (default: %(default)s)")
    _add_run_options(run)

    fetch = commands.add_parser("fetch", help="download the input data of observations, or the lunar terrain")
    fetch.add_argument("what", nargs="+", help="observation IDs, or moon")

    validate = commands.add_parser("validate", help="compare a SHARAD simulation with the one in the PDS")
    validate.add_argument("observations", nargs="+", metavar="observation")
    _add_run_options(validate)

    cache = commands.add_parser("cache", help="look after the downloaded files")
    cache.add_argument("action", choices=("path", "list", "verify", "clear"))
    return parser


def _inputs(
    observation: data.Observation, settings: config.Config, *, like_archive: bool = False
) -> tuple[Path, Path]:
    reach = float(np.hypot(settings.grid.atdist, settings.grid.ctdist))
    navigation = settings.navigation
    terrain = observation.terrain(navigation.navfunc, navigation.navsys, reach, like_archive=like_archive)
    return observation.track(), terrain


def _validate(args: argparse.Namespace) -> bool:
    passed = True
    for name in args.observations:
        observation = data.Observation(name)
        settings = config.load(observation.config)
        outputs = config.Outputs(binary=True, nadir=True, fret=True)
        settings = dataclasses.replace(settings, outputs=outputs)
        archive = validation.read_archive(*observation.archived_simulation())
        track, terrain = _inputs(observation, settings, like_archive=True)
        with tempfile.TemporaryDirectory() as folder:
            products = pipeline.run(settings, track, terrain, folder, jobs=args.jobs, progress=args.progress)
            prefix = Path(folder) / track.stem
            nadir, first = (pd.read_csv(f"{prefix}_{table}.csv") for table in ("nadir", "firstReturn"))
            image = np.fromfile(f"{prefix}_combined.img", "<f4").reshape(products.left.shape[0], -1)
        result = validation.compare(image.astype(np.float64), nadir, first, *archive)
        print(f"{name}\n{result}\n")
        passed &= result.passed
    return passed


def _cache(action: str) -> bool:
    if action == "path":
        print(data.cache_folder())
    elif action == "list":
        total = 0
        for path in data.cached_files():
            size = path.stat().st_size
            total += size
            print(f"{size / 1e6:9.1f} MB  {path.relative_to(data.cache_folder())}")
        print(f"{total / 1e6:9.1f} MB  total")
    elif action == "verify":
        damaged = data.damaged_files()
        print("\n".join(f"damaged: {path}" for path in damaged) or "All files match their checksums.")
        return not damaged
    else:
        data.clear()
    return True


def _command(args: argparse.Namespace) -> bool:
    if args.command == "validate":
        return _validate(args)
    if args.command == "cache":
        return _cache(args.action)
    if args.command == "fetch":
        for what in args.what:
            if what == "moon":
                print(data.lola())
            else:
                observation = data.Observation(what)
                print(*_inputs(observation, config.load(observation.config)), sep="\n")
        return True
    observation = data.Observation(args.observation)
    settings = config.load(args.config or observation.config)
    pipeline.run(
        settings, *_inputs(observation, settings), args.output, jobs=args.jobs, progress=args.progress
    )
    return True


def _simulate(args: argparse.Namespace) -> bool:
    settings = config.load(args.config)
    navigation = args.navigation or settings.navpath
    terrain = args.terrain or settings.dempath
    output = args.output or settings.outpath
    if not (navigation and terrain and output):
        named = (("-n or navPath", navigation), ("-d or demPath", terrain), ("-o or outPath", output))
        raise config.ConfigError(f"Not given: {', '.join(name for name, path in named if not path)}")
    pipeline.run(settings, navigation, terrain, output, jobs=args.jobs, progress=args.progress)
    return True


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(format="%(levelname)s: %(message)s")
    argv = sys.argv[1:] if argv is None else argv
    is_command = bool(argv) and argv[0] in COMMANDS
    args = (_command_parser() if is_command else _simulate_parser()).parse_args(argv)
    try:
        return 0 if (_command if is_command else _simulate)(args) else 1
    except (config.ConfigError, data.DataError, OSError, ValueError) as error:
        print(f"simc: error: {error}", file=sys.stderr)
        return 2

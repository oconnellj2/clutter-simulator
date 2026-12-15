"""Simulate the surface clutter that sounding radars see on planets and moons.

A run goes through these modules in order:

cli          reads the command line
config       reads the settings of an instrument, from instruments.toml or a file
pds, cache   download tracks and terrain from NASA, and keep them
navigation   reads the track file
terrain      reads the heights around the track
simulator    works out the echoes of each radar column
products     adds the echoes up into images and maps
output       writes the images, maps and tables
pipeline     runs the steps above, on all CPU cores
validation   compares a result with NASA's archive
"""

from importlib.metadata import version

__version__ = version("simc")

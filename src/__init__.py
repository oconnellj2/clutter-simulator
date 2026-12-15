"""Simulate the surface clutter that sounding radars see on planets and moons.

A run goes through these modules in order:

cli          reads the command line
config       reads the settings of an instrument, from instruments.toml or a file
archives     has one file for each radar, which knows its public data
cache        downloads files and keeps them
places       knows where places are by name
search       finds observations by place and date
navigation   reads the track file, into the classes of positions
terrain      reads the heights around the track
simulator    works out the echoes of each radar column
products     adds the echoes up into images and maps
result       holds everything that a simulation found, without writing files
output       writes the images, maps and tables
overlay      lays the simulation over the radar image
progress     shows how far a download or simulation is
pipeline     runs the steps above, on all CPU cores
validation   compares a result with NASA's archive
"""

from importlib.metadata import version

__version__ = version("simc")

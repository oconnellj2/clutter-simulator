"""Public archives of radar observations, with one file for each radar."""

from ..cache import DataError
from .alaska import Alaska
from .archive import Archive
from .kaguya import Kaguya
from .marsis import Marsis
from .sharad import Sharad

SHARAD = Sharad()
ARCHIVES: tuple[Archive, ...] = (SHARAD, Marsis(), Kaguya(), Alaska())


def archive_of(observation: str) -> Archive:
    """Return the archive that an observation ID belongs to.

    Raises DataError if it looks like none of them.
    """
    for archive in ARCHIVES:
        if archive.pattern.fullmatch(observation):
            return archive
    examples = ", ".join(f"{archive.example} ({archive.radar})" for archive in ARCHIVES)
    raise DataError(f"{observation!r} is not an observation ID. They look like this: {examples}")

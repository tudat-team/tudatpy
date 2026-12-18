"""Low-level corrections, ported from orbitdet.

Pure functions over arrays: no dataset identity, no descriptor, no I/O beyond
the observatory list.  The reader decides *when* to call them; these modules
only know *how*.

* :mod:`.time_formatting` - calendar fields to seconds since J2000.
* :mod:`.time_scales` - the recorded clock to TDB.
* :mod:`.precession` - the orientation of the axes.
* :mod:`.aberration` - the kind of direction (apparent or astrometric).
* :mod:`.frames` - frame names to a common orientation.
* :mod:`.gnomonic` - tangent-plane offsets to a direction.
* :mod:`.columns` - column matching helpers.
* :mod:`.observatories` - station coordinates.
"""

from __future__ import annotations

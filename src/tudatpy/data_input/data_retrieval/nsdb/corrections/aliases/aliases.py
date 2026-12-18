"""Alias tables: descriptor strings mapped to concepts.

An alias is a dictionary entry.  It is keyed on text, never on a dataset
identifier, and adding one benefits every dataset that uses that string.  Each
lookup raises on an unknown value rather than guessing, because a wrong unit or
frame centre is a silent astrometric error.

The test for whether something belongs here: *can you write the entry without
naming a dataset?*  If yes, it is an alias.  If no, it is an override.
"""

from __future__ import annotations

import re

import numpy as np

from ...frame import CoordinateKind, FrameCenter, ReceptorType, ReferenceFrame

ARCSECOND_TO_RADIANS = np.pi / 648000.0
SECONDS_OF_TIME_TO_RADIANS = np.pi / 43200.0

#: Descriptor section heading to canonical name.  Both singular and plural occur.
SECTIONS: dict[str, str] = {
    "contents": "contents",
    "informations": "informations",
    "information": "informations",
    "reference": "reference",
    "references": "reference",
    "comments": "comments",
    "comment": "comments",
    "format": "format",
}

#: Informations key to canonical key.  Both spellings of "centre" map to one key,
#: so downstream code never needs an ``or`` chain.
INFORMATION_KEYS: dict[str, str] = {
    "centre of frame": "center_of_frame",
    "center of frame": "center_of_frame",
    "reference frame": "reference_frame",
    "epoch of equinox": "epoch_of_equinox",
    "time scale": "time_scale",
    "reduction": "reduction",
    "coordinates": "coordinates",
    "relative to": "relative_to",
    "diff. refraction": "diff_refraction",
    "receptor": "receptor",
    "observers": "observers",
    "data included in standard data file": "data_included_in_standard_data_file",
}

#: Coordinate label pattern to kind.  Order matters: the first match wins.
COORDINATE_LABELS: tuple[tuple[re.Pattern[str], CoordinateKind], ...] = (
    (re.compile(r"^absolute"), CoordinateKind.RA_DEC),
    # "0 - absolute (alpha, delta)," is the Strugnell-Taylor catalogue's label
    # for a type-coded pair whose first code is an absolute position.
    (re.compile(r"^\d+\s*-\s*absolute\b"), CoordinateKind.RA_DEC),
    # "relatives" is sm0020's label for a differential pair.  The word is a
    # plural noun, not the adjective "differential", so the test below on
    # "differential"/"difference"/"delta" does not see it and the pair would be
    # read as an absolute position: 446,000 arcsec out, which is the whole sky.
    (re.compile(r"^relatives?$"), CoordinateKind.RA_DEC),
    (re.compile(r"right ascension.*declination"), CoordinateKind.RA_DEC),
    # "1 - X, Y" is the ESOC catalogue's label for a pair whose meaning the
    # row's own type column decides, so the label alone says only that it is a
    # pair of offsets.
    (re.compile(r"^\d+\s*-\s*x\s*,\s*y\b"), CoordinateKind.CARTESIAN_XY),
    # "X, Y (pos angle, separation)" declares both axes in one label, so the
    # pair is a position angle and a separation rather than two offsets.  The
    # parenthesised form is required: "X, Y relative to the given Pluto's
    # reference position" also contains "pos", and is a pair of offsets.
    (re.compile(r"^x\s*,\s*y\s*\(\s*pos"), CoordinateKind.POSITION_ANGLE_SEPARATION),
    # "X, Y relative to Pluto", "X, Y relative to the given Pluto's reference
    # position" and "X,Y" are all pairs of offsets.
    (re.compile(r"^x\s*,\s*y\b"), CoordinateKind.CARTESIAN_XY),
    # "differential X, Y relative to Pluto" is a pair of offsets, not a
    # differential right ascension and declination.
    (re.compile(r"^differential\s+x\s*,\s*y\b"), CoordinateKind.CARTESIAN_XY),
    (re.compile(r"^differential\b"), CoordinateKind.RA_DEC),
    (re.compile(r"delta\s*\(\s*alpha"), CoordinateKind.RA_DEC),
    # "differences in rigth ascension and declination" (sic), and
    # "Delta(R.A.), Delta(Declination)".
    (re.compile(r"difference.*ascension"), CoordinateKind.RA_DEC),
    (re.compile(r"delta\s*\(\s*r\.?\s*a\.?"), CoordinateKind.RA_DEC),
    # "Pos. angle, distance".
    (
        re.compile(r"^pos\.?\s*angle.*(distance|separation)"),
        CoordinateKind.POSITION_ANGLE_SEPARATION,
    ),
    # "D(R.A.), D(Decl.)".
    (re.compile(r"^d\s*\(\s*r\.?\s*a\.?"), CoordinateKind.RA_DEC),
    (
        re.compile(r"(separation|distance).*position angle"),
        CoordinateKind.POSITION_ANGLE_SEPARATION,
    ),
    (
        re.compile(r"position angle.*(separation|distance)"),
        CoordinateKind.POSITION_ANGLE_SEPARATION,
    ),
    (re.compile(r"^position angle"), CoordinateKind.POSITION_ANGLE_SEPARATION),
)

#: Frame-centre pattern to centre.  ``geoocent`` is a typo in nm0077; ``gaia`` is
#: a spacecraft, not a spelling variant.
FRAME_CENTERS: tuple[tuple[re.Pattern[str], FrameCenter], ...] = (
    (re.compile(r"topocent"), FrameCenter.TOPOCENTRIC),
    (re.compile(r"geocent|geoocent"), FrameCenter.GEOCENTRIC),
    (re.compile(r"barycent"), FrameCenter.BARYCENTRIC),
    (re.compile(r"heliocent"), FrameCenter.HELIOCENTRIC),
    # "Orbiter" is how mm0017 names Viking and Mariner, and "MARS EXPRESS
    # probe" and "MARS EXPRESS spacecraft" are the same spacecraft.
    (re.compile(r"spacecraft|space craft|satellite|gaia|orbiter|probe"), FrameCenter.SPACECRAFT),
)

#: Reference-frame pattern to kind.
REFERENCE_FRAMES: tuple[tuple[re.Pattern[str], ReferenceFrame], ...] = (
    (re.compile(r"astrometric"), ReferenceFrame.ASTROMETRIC),
    (re.compile(r"apparent"), ReferenceFrame.APPARENT),
    (re.compile(r"bcrs|barycentric"), ReferenceFrame.BCRS),
    # "FK4" names the precession system, not the kind of direction: an FK4
    # position is still an astrometric one, and the equinox carries the system.
    (re.compile(r"fk4|fk5|icrs|icrf"), ReferenceFrame.ASTROMETRIC),
)

#: Receptor pattern to type.
RECEPTORS: tuple[tuple[re.Pattern[str], ReceptorType], ...] = (
    (re.compile(r"ccd"), ReceptorType.CCD),
    (re.compile(r"photograph|photographic|plate"), ReceptorType.PHOTOGRAPHIC),
    (re.compile(r"meridian|transit"), ReceptorType.MERIDIAN),
    (re.compile(r"photometr|photoelectric"), ReceptorType.PHOTOMETRIC),
    (re.compile(r"visual"), ReceptorType.VISUAL),
)

#: Angular unit phrase to radians per unit.  Full phrases only: a loose ``min``
#: test collides "minutes of arc", "minute of RA" and "Minimum".
ANGULAR_UNITS: tuple[tuple[str, float], ...] = (
    ("milliarcsecond", ARCSECOND_TO_RADIANS * 1e-3),
    ("mas", ARCSECOND_TO_RADIANS * 1e-3),
    ("arcminute", ARCSECOND_TO_RADIANS * 60.0),
    ("minutes of arc", ARCSECOND_TO_RADIANS * 60.0),
    ("arcsecond", ARCSECOND_TO_RADIANS),
    ("arcsec", ARCSECOND_TO_RADIANS),
    ("second of time", SECONDS_OF_TIME_TO_RADIANS),
    ("seconds of time", SECONDS_OF_TIME_TO_RADIANS),
    ("sec of time", SECONDS_OF_TIME_TO_RADIANS),
    ("degree", np.pi / 180.0),
    ("deg", np.pi / 180.0),
    ("part arcmin", ARCSECOND_TO_RADIANS * 60.0),
)

#: The units a CDS table writes in its own column, which the parser appends to
#: the description in brackets.  These are exact tokens, not substrings: the
#: column says "s" or "arcsec", never "seconds of time".
_DECLARED_UNITS: tuple[tuple[str, float], ...] = (
    ("mas", ARCSECOND_TO_RADIANS * 1e-3),
    ("milliarcsecond", ARCSECOND_TO_RADIANS * 1e-3),
    ("arcsec", ARCSECOND_TO_RADIANS),
    ("arcsecond", ARCSECOND_TO_RADIANS),
    ("arcmin", ARCSECOND_TO_RADIANS * 60.0),
    ("arcminute", ARCSECOND_TO_RADIANS * 60.0),
    ("s", SECONDS_OF_TIME_TO_RADIANS),
    ("sec", SECONDS_OF_TIME_TO_RADIANS),
    ("deg", np.pi / 180.0),
    ("degree", np.pi / 180.0),
)

#: Time-scale phrase to canonical name.  ``grinwich`` is a typo in nine uranian
#: datasets.
TIME_SCALES: dict[str, str] = {
    "utc": "utc",
    "ut": "ut1",
    "ut1": "ut1",
    "tai": "tai",
    "tt": "tt",
    # TDT is the older name for TT; the difference is below a millisecond.
    "tdt": "tt",
    "tdb": "tdb",
    "tcb": "tcb",
    "tcg": "tcg",
    "et": "tdb",
    "gmt": "ut1",
    "grinwich mean time": "ut1",
    "greenwich mean time": "ut1",
    "washington mean time": "ut1",
    "paris mean time": "ut1",
    "wmt": "ut1",
    "gmt": "ut1",
    "pmt": "ut1",
    # "GMT=UTC" is written as one token; the "=" is split before lookup.
    "gmt utc": "utc",
    # "90th Meridian Time = UTC - 6 h" and "90 degree time" are the same scale.
    "90th meridian time utc - 6 h": "utc",
    "90 degree time": "utc",
    # "P.S.T. (Pacific S. T.)" is a US Pacific standard time.
    "pst (pacific st)": "ut1",
}


def _match(patterns, value, kind: str):
    text = "" if value is None else str(value).strip().lower()
    for pattern, result in patterns:
        if pattern.search(text):
            return result
    raise ValueError(f"Unrecognised NSDB {kind} {value!r}.")


def section(heading: str) -> str | None:
    """Canonical name of a descriptor section heading, or ``None``."""
    return SECTIONS.get(heading.strip().lower().rstrip("."))


def information_key(key: str) -> str | None:
    """Canonical key for an Informations field, or ``None`` if unrecognised."""
    return INFORMATION_KEYS.get(re.sub(r"\s+", " ", key.strip().lower()))


def coordinate_kind(label: object) -> CoordinateKind:
    """Coordinate kind named by a descriptor label."""
    return _match(COORDINATE_LABELS, label, "coordinates label")


def frame_center(value: object) -> FrameCenter:
    """Frame centre named by a descriptor value."""
    return _match(FRAME_CENTERS, value, "frame centre")


def reference_frame(value: object) -> ReferenceFrame:
    """Reference frame named by a descriptor value."""
    return _match(REFERENCE_FRAMES, value, "reference frame")


def receptor(value: object) -> ReceptorType:
    """Receptor named by a descriptor value."""
    return _match(RECEPTORS, value, "receptor")


def angular_unit(phrase: str) -> float:
    """Radians per unit for an angular unit phrase.

    A right-ascension column is in hours of time unless it says otherwise, and a
    declination column in degrees: the descriptors write "Hour of right
    ascension", "Right ascension (alpha), hours" and "Degrees of declination"
    without ever naming a unit in a form the table below carries.

    A CDS table states the unit in its own column, which the parser appends to
    the description in brackets.  That is the source's own answer, so it wins
    over anything the label suggests: sm0020's "DRA Position {Delta}RA [s]" is a
    right-ascension difference in seconds of time, and reading it as degrees
    because the label says "RA" puts every residual 15 times too large.
    """
    text = re.sub(r"\s+", " ", phrase.strip().lower())
    declared = re.search(r"\[([^\]]+)\]", text)
    if declared is not None:
        unit = declared.group(1).strip()
        for name, scale in _DECLARED_UNITS:
            if unit == name:
                return scale
    for name, scale in ANGULAR_UNITS:
        if name in text:
            return scale
    # "delta of right ascension (s)" is a difference in seconds of time, not an
    # absolute right ascension in hours.
    if re.search(r"\(\s*s\s*\)", text):
        return SECONDS_OF_TIME_TO_RADIANS
    if "right ascension" in text or "alpha" in text:
        return SECONDS_OF_TIME_TO_RADIANS * 3600.0
    if "declination" in text or "delta" in text:
        return np.pi / 180.0
    raise ValueError(f"Unrecognised angular unit {phrase!r}.")


def time_scale(phrase: object) -> str:
    """Canonical time-scale name for a descriptor value.

    Abbreviations are expanded first: the corpus writes ``G.M.T.``, ``Greenwich
    M. T.``, ``GMT=UTC`` and ``Washington M. T.`` for the same handful of scales.
    """
    text = re.sub(r"\s+", " ", ("" if phrase is None else str(phrase)).strip().lower())
    text = text.replace("=", " ")
    text = re.sub(r"\b([a-z])\.\s*([a-z])\.", r"\1\2", text)  # "m. t." -> "mt"
    text = text.replace(".", "")
    text = re.sub(r"\b([a-z]) ([a-z])\b", r"\1\2", text)  # "m t" -> "mt"
    text = re.sub(r"\s+", " ", text).strip()

    # "UTC (UT1)" names the scale and the one it is realised against; the
    # recorded times are UTC.
    if text.startswith("utc"):
        return "utc"
    if text in TIME_SCALES:
        return TIME_SCALES[text]
    # "greenwich mt", "paris mt", "washington mt", "mt hamilton mt" and the bare
    # abbreviations all denote a local mean time referred to a named meridian.
    if text.endswith(" mt") or text in {"wmt", "gmt", "pmt", "pst", "cst", "mt"}:
        return "ut1"
    if "standard" in text or "mean time" in text or "stand" in text:
        return "ut1"
    # "Paris M. T. aberration time corrected" is a local mean time with a
    # correction applied; the scale itself is still mean solar time.
    if "aberration" in text:
        return "ut1"
    # Local mean times named after a place, e.g. "T.m.de Nice", "M.Z.Strasb".
    if text.startswith(("t m", "m z", "tm", "mz")):
        return "ut1"
    # Sidereal time, including the corpus's "sideral" and "sideric" spellings.
    # The ported resolver treats it as local mean solar time, which is far below
    # the historical measurement noise.
    if "sider" in text:
        return "ut1"
    raise ValueError(f"Unrecognised time scale {phrase!r}.")


#: Provisional designation to the permanent name the satellite now carries.
#: The catalogue still uses the designation a dataset was published under, while
#: the SPICE kernels name the body by its permanent name.  Only the designations
#: that have since been named belong here: ``S/2002 N 5`` and ``S/2021 N 1`` are
#: still provisional, and are carried by the kernels under those designations.
SATELLITE_NAMES: dict[str, str] = {
    "s/2002 n 1": "Halimede",
    "s/2002 n 2": "Sao",
    "s/2002 n 3": "Laomedeia",
    "s/2002 n 4": "Neso",
    "s/2003 n 1": "Psamathe",
    "s/2004 n 1": "Hippocamp",
    # Uranian designations that have since been named.  Each was confirmed
    # against the ephemeris: the dataset's own positions match the named body
    # to tens of arcseconds and no other body to better than several hundred.
    "s/1999 u 1": "Setebos",
    "s/1999 u 2": "Stephano",
    "s/1999 u 3": "Prospero",
    "s/2001 u 1": "Trinculo",
    "s/2001 u 2": "Ferdinand",
    "s/2001 u 3": "Francisco",
    "s/2003 u 3": "Margaret",
    # Saturnian misspellings: sm0023 and sm0024 write "Hiperion" for Hyperion,
    # and the outer descriptors write "Erriapo" for Erriapus and "Hyrokkin" for
    # Hyrrokkin.  Both are the IAU spelling with a letter dropped, and the
    # ephemeris knows only the IAU one.
    "hiperion": "Hyperion",
    "erriapo": "Erriapus",
    "hyrokkin": "Hyrrokkin",
    # Saturnian designations that have since been named.  The 2000 and 2003
    # discoveries were all named in 2007, and the outer descriptors still write
    # the designation: so1001's rows are Ymir, Paaliaq, Tarvos and Ijiraq.
    "s/2000 s 1": "Ymir",
    "s/2000 s 2": "Paaliaq",
    "s/2000 s 3": "Tarvos",
    "s/2000 s 4": "Ijiraq",
    "s/2000 s 5": "Suttungr",
    "s/2000 s 6": "Kiviuq",
    "s/2000 s 7": "Mundilfari",
    "s/2000 s 8": "Albiorix",
    "s/2000 s 9": "Skathi",
    "s/2000 s 10": "Erriapus",
    "s/2000 s 11": "Siarnaq",
    "s/2000 s 12": "Thrymr",
    "s/2003 s 1": "Narvi",
    # Plutonian designations that have since been named.  The descriptors write
    # the short form "2005 P1" as well as the full "S/2011 (134340) 1".
    "2005 p1": "Hydra",
    "2005 p2": "Nix",
    "s/2011 (134340) 1": "Kerberos",
}

#: Saturn's numbered satellites, by IAU number.  The outer descriptors write the
#: number as a designation: so1037's "Number of the satellite (N sat): 19 - S19"
#: means Saturn XIX, which is Ymir.  Reading "S19" as a provisional designation
#: leaves the body unnamed, and the ephemeris knows only the permanent name.
#: Numbers 1-18 are the classical moons and the inner shepherds, which the
#: descriptors name outright; 32, 33, 34, 35, 49 and 53 are likewise named in
#: every dataset that observes them, so only the outer ones are listed here.
SATURN_NUMBERS: dict[str, str] = {
    "19": "Ymir",
    "20": "Paaliaq",
    "21": "Tarvos",
    "22": "Ijiraq",
    "23": "Suttungr",
    "24": "Kiviuq",
    "25": "Mundilfari",
    "26": "Albiorix",
    "27": "Skathi",
    "28": "Erriapus",
    "29": "Siarnaq",
    "30": "Thrymr",
    "31": "Narvi",
    "36": "Aegir",
    "37": "Bebhionn",
    "38": "Bergelmir",
    "39": "Bestla",
    "40": "Farbauti",
    "41": "Fenrir",
    "42": "Fornjot",
    "43": "Hati",
    "44": "Hyrrokkin",
    "45": "Kari",
    "46": "Loge",
    "47": "Skoll",
    "48": "Surtur",
    "50": "Jarnsaxa",
    "51": "Greip",
    "52": "Tarqeq",
    "54": "Gridr",
    "55": "Angrboda",
    "56": "Skrymir",
    "57": "Gerd",
    "58": "Eggther",
    "59": "Beli",
    "60": "Gunnlod",
    "61": "Thiazzi",
    "62": "Alvaldi",
    "63": "Geirrod",
    "64": "S/2004 S 12",
    "65": "S/2004 S 13",
    "66": "S/2004 S 7",
}


def satellite_name(name: object) -> str:
    """The permanent name of a satellite, from whatever the catalogue calls it.

    A provisional designation is folded to the permanent name, and the spaces
    are folded to underscores so the result matches the SPICE kernel's spelling.
    An unrecognised name is returned unchanged, with its spaces folded.
    """
    text = re.sub(r"\s+", " ", ("" if name is None else str(name)).strip())
    # "S/2002 N05" and "S/2002 N 5" are the same designation, and the planet
    # letter is not always N: the Uranian descriptors write U.
    text = re.sub(r"^(S/\d{4})\s*([A-Z])\s*0*(\d+)$", r"\1 \2 \3", text, flags=re.IGNORECASE)
    permanent = SATELLITE_NAMES.get(text.lower(), text)
    # "S19" is Saturn XIX, not a provisional designation: the outer descriptors
    # write the IAU number that way.  A provisional designation always carries a
    # slash, so a bare "S<digits>" is unambiguous.
    if permanent is text:
        numbered = re.fullmatch(r"S(\d+)", text, flags=re.IGNORECASE)
        if numbered is not None:
            permanent = SATURN_NUMBERS.get(numbered.group(1), text)
    return permanent.replace(" ", "_")

"""Neptune dataset overrides."""

from __future__ import annotations

from ...overrides.overrides import DatasetOverride, SentinelFix

OVERRIDES: tuple[DatasetOverride, ...] = (
    DatasetOverride(
        "nm0021",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99),
    ),
    DatasetOverride(
        "nm0027",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99),
    ),
    DatasetOverride(
        "nm0051",
        note="One row, observatory 'Cambridge' with no code and no meridian; "
        "UK and Massachusetts differ by ~4.7 hours.",
        unsupported="ambiguous meridian with no longitude",
    ),
    DatasetOverride(
        "nm0071",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99),
    ),
    DatasetOverride(
        "nm0073",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99),
    ),
    DatasetOverride(
        "nm0075",
        note="P sentinel declared 999, file writes 999.99.",
        sentinel=SentinelFix(declared=999.0, observed=999.99),
    ),
    DatasetOverride(
        "nm0076",
        note="P sentinel declared 999, file writes 999.99; 147 values affected.",
        sentinel=SentinelFix(declared=999.0, observed=999.99),
    ),
    DatasetOverride(
        "nm0081",
        note="Declares 'epoch of equinox: J2015.0', which is Gaia DR1's catalogue "
        "epoch rather than an equinox; the coordinates are ICRS-aligned.",
        epoch_of_equinox="J2000",
    ),
)

"""
MPC ADES tracking-data loading.
"""

import warnings

import numpy as np

from .parsers import (
    OBSERVATION_UNCERTAINTY_FIELDS,
    RESIDUAL_BIAS_FIELDS,
    RESIDUAL_UNCERTAINTY_FIELDS,
    parse_ades_file,
)
from tudatpy.data_input.tracking_data import (
    AdesUncertaintySettings,
    AdesWeightingMethod,
    AngularObservationCorrectionSettings,
    MissingAdesUncertaintyHandling,
    MissingPreferredAdesFieldsHandling,
)
from tudatpy.data_input.tracking_data.optical_utilities import read_astropy_optical_data
from tudatpy.data_input.tracking_data.radar_utilities import (
    radar_data_from_table,
    radar_data_to_tracking_data,
)


def _select_ades_observation_or_residual_fields(
    table,
    use_residual_fields: bool,
    missing_preferred_fields: MissingPreferredAdesFieldsHandling,
):
    """Select, for each observation, either the ADES observation fields or the residual fields.

    Each observation uses either all observation fields (rmsRA, rmsDec, rmsCorr and rmsTime) or
    all residual fields (sigRA, sigDec, sigCorr and sigTime, the uncertainties adopted by an orbit
    computing center, and biasRA, biasDec and biasTime, the biases adopted by an orbit computing
    center), never a combination: those of the preferred kind if any of them is available. The
    observations that have only fields of the other kind are handled according to
    ``missing_preferred_fields``. The selected uncertainties are stored in the rmsRA, rmsDec,
    rmsCorr and rmsTime columns (the sigRA, sigDec, sigCorr and sigTime columns are removed), and
    the biasRA, biasDec and biasTime columns are kept only for the observations that use the
    residual fields (NaN otherwise).

    Parameters
    ----------
    table : astropy.table.Table
        Table with the parsed ADES observations (see :func:`parse_ades_file`), modified in place.
    use_residual_fields : bool
        Whether the residual fields (instead of the observation fields) are preferred.
    missing_preferred_fields : MissingPreferredAdesFieldsHandling
        Handling of the observations that have only fields of the other kind.

    Returns
    -------
    numpy.ndarray
        Whether each (remaining) observation uses the residual fields.
    """
    values = {
        column: (
            np.ma.filled(np.ma.asarray(table[column], dtype=float), np.nan)
            if column in table.colnames
            else np.full(len(table), np.nan)
        )
        for column in OBSERVATION_UNCERTAINTY_FIELDS
        + RESIDUAL_UNCERTAINTY_FIELDS
        + RESIDUAL_BIAS_FIELDS
    }
    has_observation_fields = np.any(
        [~np.isnan(values[column]) for column in OBSERVATION_UNCERTAINTY_FIELDS], axis=0
    )
    has_residual_fields = np.any(
        [
            ~np.isnan(values[column])
            for column in RESIDUAL_UNCERTAINTY_FIELDS + RESIDUAL_BIAS_FIELDS
        ],
        axis=0,
    )
    has_preferred_fields, has_other_fields = (
        (has_residual_fields, has_observation_fields)
        if use_residual_fields
        else (has_observation_fields, has_residual_fields)
    )
    missing_preferred = has_other_fields & ~has_preferred_fields
    uses_other_fields = np.zeros(len(table), dtype=bool)
    skipped = np.zeros(len(table), dtype=bool)
    if missing_preferred.any():
        preferred_kind, other_kind = (
            ("residual", "observation") if use_residual_fields else ("observation", "residual")
        )
        message = (
            f"{int(missing_preferred.sum())} observation(s) have no ADES {preferred_kind} fields, "
            f"only {other_kind} fields"
        )
        if (
            missing_preferred_fields
            == MissingPreferredAdesFieldsHandling.use_other_fields_with_warning
        ):
            warnings.warn(f"{message}; the {other_kind} fields are used for these")
            uses_other_fields = missing_preferred
        elif missing_preferred_fields == MissingPreferredAdesFieldsHandling.skip_observation:
            warnings.warn(f"{message}; these are skipped")
            skipped = missing_preferred
        elif (
            missing_preferred_fields
            == MissingPreferredAdesFieldsHandling.throw_exception_for_missing_fields
        ):
            raise ValueError(message)
    uses_residual_fields = has_residual_fields if use_residual_fields else uses_other_fields
    uses_observation_fields = uses_other_fields if use_residual_fields else has_observation_fields

    for observation_field, residual_field in zip(
        OBSERVATION_UNCERTAINTY_FIELDS, RESIDUAL_UNCERTAINTY_FIELDS
    ):
        table[observation_field] = np.where(
            uses_residual_fields,
            values[residual_field],
            np.where(uses_observation_fields, values[observation_field], np.nan),
        )
    # The observations that use the residual fields get the adopted biases instead of the
    # star-catalog corrections (which are not applied to observations with adopted biases), with
    # zero for a biasRA or biasDec that is not given
    for column in RESIDUAL_BIAS_FIELDS:
        bias = values[column] if column == "biasTime" else np.nan_to_num(values[column])
        table[column] = np.where(uses_residual_fields, bias, np.nan)
    table.remove_columns(
        [column for column in RESIDUAL_UNCERTAINTY_FIELDS if column in table.colnames]
    )
    if skipped.any():
        table.remove_rows(np.flatnonzero(skipped))
    return uses_residual_fields[~skipped]


def read_ades_data(
    file_path: str,
    frame: str = "J2000",
    custom_name: str | None = None,
    add_weights: bool | None = False,
    add_star_catalog_corrections: bool | None = False,
    add_ancillary_data: bool | None = False,
    *,
    use_residual_fields: bool = False,
    uncertainty_settings: AdesUncertaintySettings | None = None,
    angular_corrections: AngularObservationCorrectionSettings | None = None,
):
    """Function to read an MPC ADES file into TrackingData objects.

    Function to read the observations in an MPC ADES file (in XML or PSV format), and convert
    them to tracking data objects that can be used to create an observation collection. The file
    is first parsed into an astropy table using :func:`parse_ades_file`. Stellar occultation
    observations are converted to the right ascension and declination of the target, and are
    then processed in the same manner as optical observations, using
    :func:`~tudatpy.data_input.tracking_data.optical_utilities.read_astropy_optical_data`.
    Radar observations are converted using
    :func:`~tudatpy.data_input.tracking_data.radar_utilities.radar_data_to_tracking_data`.

    Each optical observation uses either the uncertainties reported by the observer (the ADES
    observation fields rmsRA, rmsDec, rmsCorr and rmsTime), or the uncertainties and biases adopted
    by an orbit computing center (the ADES residual fields sigRA, sigDec, sigCorr, sigTime, biasRA,
    biasDec and biasTime), never a combination (see ``use_residual_fields``).

    Parameters
    ----------
    file_path : str
        Path to the MPC ADES file (in XML or PSV format).
    frame : str, default "J2000"
        Reference frame of the input observations, e.g. the frame in which the
        right ascension and declination are defined.
    custom_name : str | None, default None
        Optional target name assigned to all observations, to be used if the
        file-provided object name is different from the Tudat body name.
    add_weights : bool, default False
        Deprecated, use the ``vfcc17_weights`` weighting method of ``uncertainty_settings`` instead.
    add_star_catalog_corrections : bool, default False
        Whether to attach star-catalog bias corrections following :cite:p:`eggl2020`, for the
        observations that do not use the residual fields.
    add_ancillary_data : bool, default False
        Whether to attach available optical ancillary metadata.
    use_residual_fields : bool, default False
        Whether the residual fields are used instead of the observation fields, for the
        observations that have both (the observations that have only the non-preferred kind are
        handled according to the ``missing_preferred_fields`` setting of ``uncertainty_settings``). The
        residual fields are used as they are given in the file: sigRA (of RA cos(Dec)), sigDec and
        sigCorr give the weights, and sigTime the timing uncertainty, unless the weighting method is
        ``no_weights`` (without a minimum uncertainty or a reduction of the weights per local
        night); the biases are applied when the observations are converted with
        ``apply_corrections=True``, assuming that the reported values are the true values plus the
        bias (biasTime, in seconds, is set as the negative time bias, see
        :meth:`~tudatpy.data_input.tracking_data.TrackingDataCorrectionSettings.set_time_biases`,
        and biasRA, of RA cos(Dec), and biasDec, in arcseconds, are subtracted as observation
        corrections); and the star-catalog corrections are not applied (with a warning, once, if
        these are requested).
    uncertainty_settings : AdesUncertaintySettings | None, default None
        Settings with which the uncertainties in the file are used (see
        :class:`~tudatpy.data_input.tracking_data.AdesUncertaintySettings`; default settings if
        None: weights from the uncertainties reported by the observer, from the residual fields
        (with a warning) for the observations without these, and VFCC17 weights for the
        observations without either). These are stored in the
        :attr:`~tudatpy.data_input.tracking_data.TrackingData.ades_uncertainty_settings` of the
        optical tracking data.
    angular_corrections : AngularObservationCorrectionSettings | None, default None
        Light deflection and photocenter corrections requested for the optical observations (see
        :class:`~tudatpy.data_input.tracking_data.AngularObservationCorrectionSettings`, with
        empty observation indices; no corrections if None). For the photocenter correction, the
        size of the observed body is taken from its shape model.

    Returns
    -------
    tuple[list[TrackingData], list[TrackingSupplementaryData]]
        Tracking data objects and supplementary data objects.

    Notes
    -----
    Offset observations, radar observations that are not w.r.t. the center of mass of the
    target, and observations from Earth-based roving observers (with positions given in WGS84,
    ITRF or IAU) are not yet supported, and are skipped (with a warning).
    """
    if add_weights:
        warnings.warn(
            "'add_weights' is deprecated, use the vfcc17_weights weighting method instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        if uncertainty_settings is not None:
            raise ValueError("'add_weights' cannot be combined with 'uncertainty_settings'")
        uncertainty_settings = AdesUncertaintySettings(
            weighting_method=AdesWeightingMethod.vfcc17_weights
        )
    if uncertainty_settings is None:
        uncertainty_settings = AdesUncertaintySettings()
    if angular_corrections is None:
        angular_corrections = AngularObservationCorrectionSettings()
    weighting_method = uncertainty_settings.weighting_method
    uses_uncertainty_weights = weighting_method == AdesWeightingMethod.uncertainty_weights
    if not uses_uncertainty_weights and (
        uncertainty_settings.minimum_uncertainty > 0.0
        or uncertainty_settings.apply_nightly_deweighting
    ):
        raise ValueError(
            "'minimum_uncertainty' and 'apply_nightly_deweighting' require the "
            "uncertainty_weights weighting method"
        )
    if (
        uncertainty_settings.add_time_uncertainties
        and weighting_method == AdesWeightingMethod.no_weights
    ):
        raise ValueError("'add_time_uncertainties' requires weights")
    if angular_corrections.observation_indices:
        raise ValueError("The observation indices of 'angular_corrections' must be empty")

    parsed_table = parse_ades_file(file_path)
    if len(parsed_table) > 0:
        uses_residual_fields = _select_ades_observation_or_residual_fields(
            parsed_table, use_residual_fields, uncertainty_settings.missing_preferred_fields
        )
        # The settings below apply to the observations that use the observation fields; those that
        # use the residual fields keep the uncertainties given in the file
        uses_observation_fields = ~uses_residual_fields
        if not uses_uncertainty_weights:
            for column in ("rmsRA", "rmsDec", "rmsCorr"):
                parsed_table[column][uses_observation_fields] = np.nan
        elif uncertainty_settings.minimum_uncertainty > 0.0:
            rejected = (
                uses_observation_fields
                & (np.asarray(parsed_table["mode"]) != "OCC")
                & (
                    (parsed_table["rmsRA"] < uncertainty_settings.minimum_uncertainty)
                    | (parsed_table["rmsDec"] < uncertainty_settings.minimum_uncertainty)
                )
            )
            for column in ("rmsRA", "rmsDec"):
                parsed_table[column][rejected] = np.nan
        if not uncertainty_settings.add_time_uncertainties:
            parsed_table["rmsTime"][uses_observation_fields] = np.nan

    optical_tracking_data, supplementary_data = [], []
    # all observations may have been skipped
    if len(parsed_table) > 0:
        optical_tracking_data, supplementary_data = read_astropy_optical_data(
            parsed_table,
            in_degrees=False,
            frame=frame,
            custom_name=custom_name,
            add_star_catalog_corrections=add_star_catalog_corrections,
            add_ancillary_data=add_ancillary_data,
            ades_weights=weighting_method != AdesWeightingMethod.no_weights,
            vfcc17_weights=weighting_method == AdesWeightingMethod.vfcc17_weights
            or (
                uses_uncertainty_weights
                and uncertainty_settings.missing_uncertainties
                == MissingAdesUncertaintyHandling.use_vfcc17_weights_for_missing_uncertainty
            ),
            nightly_deweighting=uncertainty_settings.apply_nightly_deweighting,
            time_uncertainties=weighting_method != AdesWeightingMethod.no_weights,
            light_deflection_bodies=list(angular_corrections.light_deflection_bodies),
            photocenter_correction=angular_corrections.photocenter_correction,
        )
        for tracking_data in optical_tracking_data:
            tracking_data.ades_uncertainty_settings = uncertainty_settings
    radar_data = radar_data_from_table(parsed_table)
    if custom_name is not None:
        radar_data = radar_data.assign(target_body=str(custom_name))
    radar_tracking_data, radar_supplementary_data = radar_data_to_tracking_data(radar_data)
    return (
        optical_tracking_data + radar_tracking_data,
        supplementary_data + radar_supplementary_data,
    )

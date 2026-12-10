"""
Stereo direction of the ctapipe disp reconstructor from the disp norms of the telescopes and a choice
of their disp signs (`StereoDispSignCombiner`):

- `StereoDispSignClosestCombiner`: the combination of the signs whose positions are the closest;
- `StereoDispSignCrossingCombiner`: the signs whose positions are the closest to the crossing of the
  major axes.

Selected in the configuration of the disp reconstructor (``DispReconstructor.stereo_combiner_cls``) and
saved with the model.

ctapipe finds the combiners among the imported subclasses of ``StereoCombiner``: ``sst1mpipe.stereo`` must
be imported, as by the sst1mpipe tools.
"""
from abc import abstractmethod

import astropy.units as u
import numpy as np
from astropy.coordinates import angular_separation
from astropy.table import Table
from ctapipe.containers import ArrayEventContainer
from ctapipe.core.traits import CaselessStrEnum
from ctapipe.reco.preprocessing import telescope_to_horizontal
from ctapipe.reco.reconstructor import ReconstructionProperty
from ctapipe.reco.stereo_combination import StereoMeanCombiner
from ctapipe.reco.telescope_event_handling import get_subarray_index

__all__ = [
    "StereoDispSignCombiner",
    "StereoDispSignClosestCombiner",
    "StereoDispSignCrossingCombiner",
    "compute_source_position",
    "choose_closest_disp_signs",
    "choose_axes_crossing_disp_signs",
]


def compute_source_position(fov_lon, fov_lat, psi, disp, tel_alt, tel_az):
    """alt, az of the source at ``disp`` (signed) from the image centroid along the major axis"""
    return telescope_to_horizontal(
        lon=fov_lon + disp * np.cos(psi), lat=fov_lat + disp * np.sin(psi),
        pointing_alt=tel_alt, pointing_az=tel_az,
    )


def choose_closest_disp_signs(fov_lon, fov_lat, psi, disp, tel_alt, tel_az):
    """
    Disp signs of the two telescopes of events: each telescope gives two possible source positions, at
    its disp norm on either side of the image centroid along the major axis. Of the 4 combinations of
    the signs, the one with the smallest angular distance between the two positions is chosen.

    Parameters
    ----------
    fov_lon, fov_lat, psi: Quantity, shape (n_events, 2)
        Hillas parameters in the telescope frame
    disp: Quantity, shape (n_events, 2)
        predicted disp (only its norm is used)
    tel_alt, tel_az: Quantity, shape (n_events, 2)
        telescope pointing

    Returns
    -------
    numpy.ndarray, shape (n_events, 2)
        sign (+1 or -1) of the disp of each telescope
    """
    norm = np.abs(disp)
    plus_alt, plus_az = compute_source_position(fov_lon, fov_lat, psi, norm, tel_alt, tel_az)
    minus_alt, minus_az = compute_source_position(fov_lon, fov_lat, psi, -norm, tel_alt, tel_az)
    signs = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]])
    distances = [
        angular_separation(plus_az[:, 0], plus_alt[:, 0], plus_az[:, 1], plus_alt[:, 1]),
        angular_separation(plus_az[:, 0], plus_alt[:, 0], minus_az[:, 1], minus_alt[:, 1]),
        angular_separation(minus_az[:, 0], minus_alt[:, 0], plus_az[:, 1], plus_alt[:, 1]),
        angular_separation(minus_az[:, 0], minus_alt[:, 0], minus_az[:, 1], minus_alt[:, 1]),
    ]
    best = np.argmin(np.nan_to_num(u.Quantity(distances).value, nan=np.inf), axis=0)
    return signs[best]


def choose_axes_crossing_disp_signs(fov_lon, fov_lat, psi, disp):
    """
    Disp signs of the two telescopes of events by the crossing of the major axes: each telescope takes
    the sign pointing from its image centroid towards the crossing of the two major axes.

    The images are in the telescope frame: both telescopes are assumed to point to the same direction.

    Parameters
    ----------
    fov_lon, fov_lat, psi: Quantity, shape (n_events, 2)
        Hillas parameters in the telescope frame
    disp: Quantity, shape (n_events, 2)
        predicted (signed) disp

    Returns
    -------
    numpy.ndarray, shape (n_events, 2)
        sign (+1 or -1) of the disp of each telescope; the predicted sign if the axes are parallel
    """
    # crossing = centroid_0 + t_0 * axis_0 = centroid_1 + t_1 * axis_1 (2D cross products);
    # t_i: signed distance along the axis of telescope i from its centroid to the crossing
    d_lon, d_lat = fov_lon[:, 1] - fov_lon[:, 0], fov_lat[:, 1] - fov_lat[:, 0]
    axes_cross = np.sin(psi[:, 1] - psi[:, 0])
    parallel = np.abs(axes_cross) < 1e-9
    with np.errstate(divide="ignore", invalid="ignore"):
        t_0 = (d_lon * np.sin(psi[:, 1]) - d_lat * np.cos(psi[:, 1])) / axes_cross
        t_1 = (d_lon * np.sin(psi[:, 0]) - d_lat * np.cos(psi[:, 0])) / axes_cross
    signs = np.stack([np.where(t_0 > 0, 1, -1), np.where(t_1 > 0, 1, -1)], axis=1)
    signs[parallel] = np.where(disp[parallel] < 0, -1, 1)
    return signs


def _find_two_telescope_rows(table, prefix):
    """row indices, shape (n_events, 2), of the events with two valid telescopes"""
    valid = np.asarray(table[f"{prefix}_tel_is_valid"], dtype=bool)
    event = np.asarray(get_subarray_index(table)[3], dtype=np.int64)
    n_valid = np.bincount(event[valid], minlength=len(event))
    if np.any(n_valid > 2):
        raise NotImplementedError(f"disp sign combination: only two telescopes, got {n_valid.max()}")
    rows = np.flatnonzero(valid & (n_valid[event] == 2))
    return rows[np.argsort(event[rows], kind="stable")].reshape(-1, 2)


class StereoDispSignCombiner(StereoMeanCombiner):
    """
    Base class of the stereo combiners of the direction which choose the disp signs of two telescopes
    from their disp norms (not their sign classifier), `_choose_disp_signs`. The stereo direction is the
    weighted mean (``weights``) of the source positions with the chosen signs.

    Two telescopes only: events with more valid telescopes raise ``NotImplementedError``. Events with one
    valid telescope get the direction of this telescope (sign of its classifier).

    The chosen signs are used for the stereo direction only: the directions of the telescopes
    (``<prefix>_tel_alt``, ``<prefix>_tel_az``, the mono DL2) keep the signs of the classifier.

    Needs the telescope frame Hillas parameters and the telescope pointing
    (``telescope_pointing_altitude``, ``telescope_pointing_azimuth``). Energy and particle type: as the
    ``StereoMeanCombiner``.
    """

    weights = CaselessStrEnum(
        ["none", "intensity", "aspect-weighted-intensity", "containment-weighted-intensity"],
        default_value="intensity",
        help=(
            "Weights of the telescopes in the mean of their directions (as StereoMeanCombiner): none (1),"
            " intensity (hillas_intensity), aspect-weighted-intensity (intensity * length / width),"
            " containment-weighted-intensity ((intensity * (1 - width / length))**2 * (1 - leakage2)**4)"
        ),
    ).tag(config=True)

    @abstractmethod
    def _choose_disp_signs(self, fov_lon, fov_lat, psi, disp, tel_alt, tel_az):
        """disp sign (+1 or -1) of each telescope, shape (n_events, 2); arguments of shape (n_events, 2)"""

    def predict_table(self, mono_predictions: Table) -> Table:
        # the combiner is also used for the energy and the particle type: the mean of StereoMeanCombiner
        if self.property is not ReconstructionProperty.GEOMETRY:
            return super().predict_table(mono_predictions)
        for name in ("telescope_pointing_altitude", "telescope_pointing_azimuth"):
            if name not in mono_predictions.colnames:
                raise ValueError(f"{type(self).__name__}: the telescope pointing is needed, no column {name}")

        table = mono_predictions.copy()  # the mono directions keep the signs of the classifier
        rows = _find_two_telescope_rows(table, self.prefix)
        if len(rows) > 0:
            fov_lon, fov_lat, psi = (table[f"hillas_{name}"].quantity[rows] for name in ("fov_lon", "fov_lat", "psi"))
            disp = table[f"{self.prefix}_tel_parameter"].quantity[rows]
            tel_alt = table["telescope_pointing_altitude"].quantity[rows]
            tel_az = table["telescope_pointing_azimuth"].quantity[rows]
            signs = self._choose_disp_signs(fov_lon, fov_lat, psi, disp, tel_alt, tel_az)
            alt, az = compute_source_position(fov_lon, fov_lat, psi, signs * np.abs(disp), tel_alt, tel_az)
            for name, value in ((f"{self.prefix}_tel_alt", alt), (f"{self.prefix}_tel_az", az)):
                table[name][rows.ravel()] = value.ravel().to_value(table[name].unit or u.deg)
        return super().predict_table(table)

    def _combine_altaz(self, event: ArrayEventContainer):
        """Stereo direction of one array event (event loop), as the table version"""
        tel_ids = [
            tel_id for tel_id, dl2 in event.dl2.tel.items()
            if self.prefix in dl2.geometry and self.prefix in dl2.disp and dl2.geometry[self.prefix].is_valid
        ]
        if len(tel_ids) > 2:
            raise NotImplementedError(f"disp sign combination: only two telescopes, got {len(tel_ids)}")
        if len(tel_ids) < 2:
            super()._combine_altaz(event)
            return

        def pair(values):
            """values of the two telescopes, shape (1, 2)"""
            return u.Quantity(values).reshape(1, 2)

        hillas = [event.dl1.tel[tel_id].parameters.hillas for tel_id in tel_ids]
        pointing = [event.monitoring.tel[tel_id].pointing for tel_id in tel_ids]
        fov_lon, fov_lat, psi = (pair([getattr(h, name) for h in hillas]) for name in ("fov_lon", "fov_lat", "psi"))
        disp = pair([event.dl2.tel[tel_id].disp[self.prefix].parameter for tel_id in tel_ids])
        tel_alt, tel_az = pair([p.altitude for p in pointing]), pair([p.azimuth for p in pointing])
        signs = self._choose_disp_signs(fov_lon, fov_lat, psi, disp, tel_alt, tel_az)
        alt, az = compute_source_position(fov_lon, fov_lat, psi, signs * np.abs(disp), tel_alt, tel_az)

        geometries = [event.dl2.tel[tel_id].geometry[self.prefix] for tel_id in tel_ids]
        predicted = [(geometry.alt, geometry.az) for geometry in geometries]
        for i, geometry in enumerate(geometries):
            geometry.alt, geometry.az = alt[0, i], az[0, i]
        try:
            super()._combine_altaz(event)
        finally:
            # the mono directions keep the signs of the classifier, as in the table version
            for geometry, (alt_i, az_i) in zip(geometries, predicted, strict=True):
                geometry.alt, geometry.az = alt_i, az_i


class StereoDispSignClosestCombiner(StereoDispSignCombiner):
    """The combination of the disp signs whose positions are the closest (`choose_closest_disp_signs`)"""

    def _choose_disp_signs(self, fov_lon, fov_lat, psi, disp, tel_alt, tel_az):
        return choose_closest_disp_signs(fov_lon, fov_lat, psi, disp, tel_alt, tel_az)


class StereoDispSignCrossingCombiner(StereoDispSignCombiner):
    """The disp signs towards the crossing of the major axes (`choose_axes_crossing_disp_signs`)"""

    def _choose_disp_signs(self, fov_lon, fov_lat, psi, disp, tel_alt, tel_az):
        return choose_axes_crossing_disp_signs(fov_lon, fov_lat, psi, disp)

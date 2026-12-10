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
from itertools import product

import astropy.units as u
import numpy as np
from astropy.coordinates import angular_separation
from astropy.table import Table
from ctapipe.containers import ArrayEventContainer
from ctapipe.core.traits import CaselessStrEnum, Int
from ctapipe.reco.preprocessing import telescope_to_horizontal
from ctapipe.reco.reconstructor import ReconstructionProperty
from ctapipe.reco.stereo_combination import StereoMeanCombiner
from ctapipe.reco.telescope_event_handling import get_subarray_index

__all__ = [
    "StereoDispSignCombiner",
    "StereoDispSignClosestCombiner",
    "StereoDispSignCrossingCombiner",
    "choose_closest_disp_signs",
    "choose_axes_crossing_disp_signs",
]


def choose_closest_disp_signs(alt_plus, az_plus, alt_minus, az_minus):
    """
    Disp signs of the telescopes of events: each telescope gives two
    possible source positions, at its disp norm on either side of the image centroid along the major
    axis (signs +1 and -1). Of all the combinations of the signs of the telescopes (4 for two
    telescopes), the one whose positions are the closest is chosen: for two telescopes the smallest
    angular distance between the two positions, for more telescopes the smallest sum of the angular
    distances of all the pairs.

    Parameters
    ----------
    alt_plus, az_plus, alt_minus, az_minus: Quantity, shape (n_events, n_telescopes)
        positions of the telescopes of the events with the signs +1 and -1

    Returns
    -------
    numpy.ndarray, shape (n_events, n_telescopes)
        sign (+1 or -1) of the disp of each telescope

    Raises
    ------
    ValueError
        less than two telescopes
    """
    alt_plus, az_plus, alt_minus, az_minus = (
        u.Quantity(x, u.rad).value for x in (alt_plus, az_plus, alt_minus, az_minus)
    )
    if alt_plus.ndim == 1:  # one event
        one_event = (np.atleast_2d(x) * u.rad for x in (alt_plus, az_plus, alt_minus, az_minus))
        return choose_closest_disp_signs(*one_event)[0]
    n_events, n_tel = alt_plus.shape
    if n_tel < 2:
        raise ValueError(f"disp sign combination: two telescopes needed, got {n_tel}")
    combinations = np.array(list(product((1, -1), repeat=n_tel)))  # (n_combinations, n_tel)
    distance = np.zeros((len(combinations), n_events))
    for c, signs in enumerate(combinations):
        alt, az = np.where(signs > 0, alt_plus, alt_minus), np.where(signs > 0, az_plus, az_minus)
        for i in range(n_tel):
            for j in range(i + 1, n_tel):
                distance[c] += angular_separation(az[:, i], alt[:, i], az[:, j], alt[:, j])
    best = np.argmin(np.nan_to_num(distance, nan=np.inf), axis=0)
    return combinations[best]


def choose_axes_crossing_disp_signs(fov_lon, fov_lat, psi, disp):
    """
    Disp signs of the two telescopes of an event by the crossing of the major axes: the crossing of the
    major axes of the two images is computed, and each telescope takes the sign of its disp whose
    position (centroid +/- disp along the major axis) is the closest to this crossing.

    The images are in the telescope frame: both telescopes are assumed to point to the same
    direction (same frame for both).

    Parameters
    ----------
    fov_lon, fov_lat, psi: Quantity (or deg), shape (n_telescopes,)
        Hillas parameters of the telescopes in the telescope frame
    disp: Quantity (or deg), shape (n_telescopes,)
        predicted (signed) disp of the telescopes

    Returns
    -------
    numpy.ndarray, shape (n_telescopes,)
        chosen sign (+1 or -1) of the disp of each telescope; the predicted signs if the major axes
        are parallel (no crossing)

    Raises
    ------
    ValueError
        less than two telescopes
    NotImplementedError
        more than two telescopes
    """
    fov_lon, fov_lat, psi, disp = (u.Quantity(x, u.deg).to_value(u.deg) for x in (fov_lon, fov_lat, psi, disp))
    if len(disp) < 2:
        raise ValueError(f"axes crossing disp signs: two telescopes needed, got {len(disp)}")
    if len(disp) > 2:
        raise NotImplementedError("axes crossing disp signs: more than two telescopes is not implemented")

    centroids = np.stack([fov_lon, fov_lat], axis=1)
    axes = np.stack([np.cos(np.deg2rad(psi)), np.sin(np.deg2rad(psi))], axis=1)
    predicted = np.where(disp < 0, -1, 1)

    # crossing: centroid_0 + t_0 axis_0 = centroid_1 + t_1 axis_1
    matrix = np.array([axes[0], -axes[1]]).T
    if abs(np.linalg.det(matrix)) < 1e-9:
        return predicted
    t = np.linalg.solve(matrix, centroids[1] - centroids[0])
    crossing = centroids[0] + t[0] * axes[0]

    signs = []
    for centroid, axis, norm in zip(centroids, axes, np.abs(disp), strict=True):
        distance = {sign: np.linalg.norm(centroid + sign * norm * axis - crossing) for sign in (1, -1)}
        signs.append(min(distance, key=distance.get))
    return np.array(signs)


def _compute_sign_positions(fov_lon, fov_lat, psi, disp_norm, tel_alt, tel_az):
    """alt, az of the two positions at disp_norm from the centroid along the major axis (signs +1, -1)"""
    return [
        telescope_to_horizontal(
            lon=fov_lon + sign * disp_norm * np.cos(psi), lat=fov_lat + sign * disp_norm * np.sin(psi),
            pointing_alt=tel_alt, pointing_az=tel_az,
        )
        for sign in (1, -1)
    ]


class StereoDispSignCombiner(StereoMeanCombiner):
    """
    Base class of the stereo combiners of the direction which choose the disp signs of the telescopes
    from their disp norms (not their sign classifier): each telescope gives two possible source
    positions, at its disp norm on either side of the image centroid along the major axis, and the
    subclass chooses one of them per telescope (`_choose_signs`). The stereo direction is the weighted
    mean (``weights``) of the chosen positions.

    Stereo events are the events with at least ``min_telescopes`` valid telescopes; the other ones get
    an invalid direction. The signs are chosen for the events with at least two valid telescopes; the
    events with one valid telescope (``min_telescopes`` 1) keep the sign of the classifier.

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

    min_telescopes = Int(
        default_value=2, min=1,
        help="Minimum number of valid telescopes of a stereo event; the events with fewer get an invalid direction",
    ).tag(config=True)

    @abstractmethod
    def _choose_signs(self, fov_lon, fov_lat, psi, disp, plus, minus):
        """
        Chosen disp sign (+1 or -1) of each telescope of events with the same number n of valid telescopes.

        Parameters
        ----------
        fov_lon, fov_lat, psi: Quantity, shape (n_events, n)
            Hillas parameters in the telescope frame
        disp: Quantity, shape (n_events, n)
            predicted (signed) disp
        plus, minus: tuple of Quantity
            (alt, az) of the positions with the signs +1 and -1, shape (n_events, n)

        Returns
        -------
        numpy.ndarray, shape (n_events, n)
            sign (+1 or -1) of the disp of each telescope
        """

    def predict_table(self, mono_predictions: Table) -> Table:
        # the combiner is also used for the energy and the particle type: the mean of StereoMeanCombiner
        if self.property is not ReconstructionProperty.GEOMETRY:
            return super().predict_table(mono_predictions)
        table = self._correct_disp_signs(mono_predictions)
        stereo = super().predict_table(table)
        valid = np.asarray(table[f"{self.prefix}_tel_is_valid"], dtype=bool)
        index = np.asarray(get_subarray_index(table)[3], dtype=np.int64)
        n_valid = np.bincount(index[valid], minlength=len(stereo))
        too_few = n_valid < self.min_telescopes
        for name in (f"{self.prefix}_alt", f"{self.prefix}_az", f"{self.prefix}_ang_distance_uncert"):
            stereo[name][too_few] = np.nan
        stereo[f"{self.prefix}_is_valid"] = np.asarray(stereo[f"{self.prefix}_is_valid"], dtype=bool) & ~too_few
        return stereo

    def _correct_disp_signs(self, mono_predictions):
        """Copy of the table with the directions of the telescopes of the stereo events at the chosen signs"""
        for name in ("telescope_pointing_altitude", "telescope_pointing_azimuth"):
            if name not in mono_predictions.colnames:
                raise ValueError(f"{type(self).__name__}: the telescope pointing is needed, no column {name}")
        table = mono_predictions.copy()
        prefix = f"{self.prefix}_tel"
        valid = np.asarray(table[f"{prefix}_is_valid"], dtype=bool)
        index = np.asarray(get_subarray_index(table)[3], dtype=np.int64)
        n_valid = np.bincount(index[valid], minlength=index.max() + 1 if len(index) else 0)
        # signs need two telescopes; events below min_telescopes are invalidated anyway
        rows = np.flatnonzero(valid & (n_valid[index] >= max(2, self.min_telescopes)))
        if len(rows) == 0:
            return table

        tel_alt = table["telescope_pointing_altitude"].quantity[rows]
        tel_az = table["telescope_pointing_azimuth"].quantity[rows]
        fov_lon, fov_lat, psi = (table[f"hillas_{name}"].quantity[rows] for name in ("fov_lon", "fov_lat", "psi"))
        disp = table[f"{prefix}_parameter"].quantity[rows]
        plus, minus = _compute_sign_positions(fov_lon, fov_lat, psi, np.abs(disp), tel_alt, tel_az)
        signs = np.ones(len(rows), dtype=int)
        # _choose_signs needs (n_events, n_telescopes) arrays: one call per number of telescopes
        multiplicity = n_valid[index[rows]]
        for n_tel in np.unique(multiplicity):
            selected = np.flatnonzero(multiplicity == n_tel)
            order = selected[np.argsort(index[rows][selected], kind="stable")]

            def grouped(values, order=order, n_tel=n_tel):
                return values[order].reshape(-1, n_tel)

            signs[order] = self._choose_signs(
                grouped(fov_lon), grouped(fov_lat), grouped(psi), grouped(disp),
                (grouped(plus[0]), grouped(plus[1])), (grouped(minus[0]), grouped(minus[1])),
            ).ravel()
        alt = np.where(signs > 0, plus[0].to_value(u.deg), minus[0].to_value(u.deg)) * u.deg
        az = np.where(signs > 0, plus[1].to_value(u.deg), minus[1].to_value(u.deg)) * u.deg
        table[f"{prefix}_alt"][rows] = alt.to_value(table[f"{prefix}_alt"].unit or u.deg)
        table[f"{prefix}_az"][rows] = az.to_value(table[f"{prefix}_az"].unit or u.deg)
        return table

    def _combine_altaz(self, event: ArrayEventContainer):
        """Stereo direction of one array event (event loop), as the table version"""
        tel_ids = [
            tel_id for tel_id, dl2 in event.dl2.tel.items()
            if self.prefix in dl2.geometry and self.prefix in dl2.disp and dl2.geometry[self.prefix].is_valid
        ]
        if len(tel_ids) < max(2, self.min_telescopes):
            super()._combine_altaz(event)
            self._invalidate_too_few(event, len(tel_ids))
            return

        def row(values):
            """quantities of the telescopes, shape (1, n_telescopes)"""
            return u.Quantity(values).reshape(1, -1)

        hillas = [event.dl1.tel[tel_id].parameters.hillas for tel_id in tel_ids]
        fov_lon, fov_lat, psi = (row([getattr(h, name) for h in hillas]) for name in ("fov_lon", "fov_lat", "psi"))
        disp = row([event.dl2.tel[tel_id].disp[self.prefix].parameter for tel_id in tel_ids])
        pointing = [event.monitoring.tel[tel_id].pointing for tel_id in tel_ids]
        tel_alt, tel_az = row([p.altitude for p in pointing]), row([p.azimuth for p in pointing])
        plus, minus = _compute_sign_positions(fov_lon, fov_lat, psi, np.abs(disp), tel_alt, tel_az)
        signs = self._choose_signs(fov_lon, fov_lat, psi, disp, plus, minus)[0]
        geometries = [event.dl2.tel[tel_id].geometry[self.prefix] for tel_id in tel_ids]
        predicted = [(geometry.alt, geometry.az) for geometry in geometries]
        for i, (geometry, sign) in enumerate(zip(geometries, signs, strict=True)):
            position = plus if sign > 0 else minus
            geometry.alt, geometry.az = position[0][0, i], position[1][0, i]
        try:
            super()._combine_altaz(event)
        finally:
            # the directions of the telescopes keep the signs of the classifier, as in the table version
            for geometry, (alt, az) in zip(geometries, predicted, strict=True):
                geometry.alt, geometry.az = alt, az

    def _invalidate_too_few(self, event, n_telescopes):
        """invalid stereo direction for less than ``min_telescopes`` valid telescopes"""
        if n_telescopes < self.min_telescopes:
            geometry = event.dl2.stereo.geometry[self.prefix]
            geometry.alt, geometry.az = np.nan * u.deg, np.nan * u.deg
            geometry.ang_distance_uncert = np.nan * u.deg
            geometry.is_valid = False


class StereoDispSignClosestCombiner(StereoDispSignCombiner):
    """
    Of the combinations of the disp signs of the telescopes, the one whose positions are the closest
    (`choose_closest_disp_signs`). See `StereoDispSignCombiner`.
    """

    def _choose_signs(self, fov_lon, fov_lat, psi, disp, plus, minus):
        return choose_closest_disp_signs(plus[0], plus[1], minus[0], minus[1])


class StereoDispSignCrossingCombiner(StereoDispSignCombiner):
    """
    Each telescope takes the disp sign whose position is the closest to the crossing of the major axes
    of the two telescopes (`choose_axes_crossing_disp_signs`; two telescopes only, ``NotImplementedError``
    for more). By default the events with one valid telescope are kept with the sign of its classifier
    (``min_telescopes`` 1). See `StereoDispSignCombiner`.
    """

    min_telescopes = Int(
        default_value=1, min=1,
        help="Minimum number of valid telescopes of a stereo event, see StereoDispSignCombiner",
    ).tag(config=True)

    def _choose_signs(self, fov_lon, fov_lat, psi, disp, plus, minus):
        return np.array([
            choose_axes_crossing_disp_signs(fov_lon[event], fov_lat[event], psi[event], disp[event])
            for event in range(disp.shape[0])
        ])

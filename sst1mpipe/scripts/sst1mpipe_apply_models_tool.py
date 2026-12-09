"""
``sst1mpipe-apply-models``: ``ctapipe-apply-models`` (same options) for the SST-1M files. The output
is the DL2 of ctapipe.

The stereo combiner of the direction is the one of the disp model (chosen at the training), or
``--ApplyModels.disp_stereo_combiner``: the same models applied with another combiner, e.g.
``StereoDispSignClosestCombiner`` (SST-1M Crab paper), ``StereoDispSignCrossingCombiner`` (crossing of the
major axes) or ``StereoMeanCombiner``.

    sst1mpipe-apply-models -i run.dl1.h5 -o run.dl2.h5 \\
        -r models/nsb100/energy_regressor.pkl -r models/nsb100/particle_classifier.pkl \\
        -r models/nsb100/disp_reconstructor.pkl
"""
from unittest import mock

import astropy.units as u
import numpy as np
from ctapipe.core.traits import ComponentName, Int, IntTelescopeParameter, List
from ctapipe.reco import DispReconstructor, Reconstructor
from ctapipe.reco.reconstructor import ReconstructionProperty
from ctapipe.reco.stereo_combination import StereoCombiner
from ctapipe.tools.apply_models import ApplyModels as CtapipeApplyModels

import sst1mpipe.stereo  # noqa: F401 (stereo combiners of sst1mpipe)


#: Reconstructor.read of ctapipe (replaced during ApplyModels.setup)
_read_reconstructor = Reconstructor.read

__all__ = ["ApplyModels"]


class ApplyModels(CtapipeApplyModels):
    """
    ``ctapipe-apply-models``, optionally only for some telescopes (``telescopes``: e.g. the mono analysis of one telescope).

    The models are trained per telescope type of the simulations: each telescope of the input file
    uses the models of the simulated telescope ``model_telescopes`` (data telescopes 21, 22: the
    simulated telescopes 1, 2).
    """

    name = "sst1mpipe-apply-models"

    telescopes = List(
        Int(),
        default_value=[],
        help=(
            "Telescopes to which the models are applied (all if empty): e.g. [1] for the analysis of"
            " telescope 1 alone, the DL2 of the subarray is then its mono reconstruction. The other telescopes"
            " get invalid predictions (no Hillas parameters: the models must use one of them)"
        ),
    ).tag(config=True)

    model_telescopes = IntTelescopeParameter(
        default_value=[("type", "*", 0), ("id", 21, 1), ("id", 22, 2)],
        help="Telescope of the models applied to each telescope of the input file (0: the same telescope id)",
    ).tag(config=True)

    disp_stereo_combiner = ComponentName(
        StereoCombiner,
        default_value=None,
        allow_none=True,
        help=(
            "Stereo combiner of the direction of the disp models instead of the one chosen at their training"
            " (e.g. StereoDispSignClosestCombiner, StereoDispSignCrossingCombiner, StereoMeanCombiner), configured"
            " by its own section (e.g. --StereoDispSignClosestCombiner.min_telescopes=2)"
        ),
    ).tag(config=True)

    def setup(self):
        with mock.patch.object(Reconstructor, "read", self._read_reconstructor):
            super().setup()

    def _read_reconstructor(self, path, parent=None, subarray=None, **kwargs):
        """The models of the telescopes of the simulations, for the telescopes of the input file"""
        reconstructor = _read_reconstructor(path, parent=parent, **kwargs)
        models, model_subarray = reconstructor._models, reconstructor.subarray
        self.model_telescopes.attach_subarray(subarray)
        reconstructor._models = {}
        for tel_id, tel in subarray.tel.items():
            model_tel_id = self.model_telescopes.tel[tel_id] or tel_id
            model_tel = model_subarray.tel.get(model_tel_id)
            if model_tel is not None and model_tel in models:
                if reconstructor._models.get(tel, models[model_tel]) is not models[model_tel]:
                    raise ValueError(f"Telescope {tel_id}: same telescope type as another telescope, other models")
                reconstructor._models[tel] = models[model_tel]
                self.log.info("%s: models of telescope %d for telescope %d", type(reconstructor).__name__,
                              model_tel_id, tel_id)
        reconstructor.subarray = subarray
        if self.disp_stereo_combiner is not None and isinstance(reconstructor, DispReconstructor):
            reconstructor.stereo_combiner = StereoCombiner.from_name(
                self.disp_stereo_combiner, prefix=reconstructor.prefix,
                property=ReconstructionProperty.GEOMETRY, parent=self,
            )
            self.log.info("%s: stereo combiner %s", type(reconstructor).__name__, self.disp_stereo_combiner)
        return reconstructor

    def _apply(self, reconstructor, tel_tables, start, stop):
        if self.telescopes:
            # the other telescopes: no Hillas parameters, invalid predictions (each subarray event keeps
            # its row in the DL2 tables, invalid without the selected telescopes)
            for tel_id, table in tel_tables.items():
                if tel_id not in self.telescopes:
                    for name in table.colnames:
                        if name.startswith("hillas_"):
                            nan = np.full(len(table), np.nan)
                            unit = getattr(table[name], "unit", None)
                            table[name] = nan if unit is None else u.Quantity(nan, unit)
        super()._apply(reconstructor, tel_tables, start, stop)


def main():
    ApplyModels().run()

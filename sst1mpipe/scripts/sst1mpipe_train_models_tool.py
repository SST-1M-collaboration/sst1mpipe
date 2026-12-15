"""
Training of the ctapipe reconstructors with the ctapipe tools (same options and configuration). At
the end, the plots of the trained models are made in ``plot_dir`` (`sst1mpipe.visualization.models`): feature
importances, and performance per telescope from the cross validation of ctapipe.

- ``sst1mpipe-train-energy-regressor``: ``ctapipe-train-energy-regressor``
- ``sst1mpipe-train-particle-classifier``: ``ctapipe-train-particle-classifier``
- ``sst1mpipe-train-disp-reconstructor``: ``ctapipe-train-disp-reconstructor``
"""
from pathlib import Path as PathlibPath

import numpy as np
from ctapipe.core import Tool
from ctapipe.core.traits import Path
from ctapipe.io import read_table
from ctapipe.tools.train_disp_reconstructor import TrainDispReconstructor as CtapipeTrainDispReconstructor
from ctapipe.tools.train_energy_regressor import TrainEnergyRegressor as CtapipeTrainEnergyRegressor
from ctapipe.tools.train_particle_classifier import TrainParticleClassifier as CtapipeTrainParticleClassifier

import sst1mpipe.stereo  # noqa: F401 (stereo combiners of sst1mpipe, saved with the disp models)
from sst1mpipe.visualization import models as model_plots

__all__ = ["TrainEnergyRegressor", "TrainParticleClassifier", "TrainDispReconstructor"]

PLOT_DIR_HELP = "Directory of the plots of the models, by default <output name>_plots next to the output file"


def cross_validation_per_telescope(cross_validator, subarray):
    """
    Predictions of the cross validation of ctapipe, ``{"tel<id>": table}``.

    ctapipe writes them per telescope type name (``/cv_predictions/<name>``): the SST-1M telescopes
    are two types of the same name (``SST_1M_DigiCam``), the folds of the second type follow the ones
    of the first one in the same table (``cv_fold`` back to 0).
    """
    h5file = getattr(cross_validator, "h5file", None)
    if h5file is None or "/cv_predictions" not in h5file:
        return {}
    h5file.flush()
    tables = {}
    for node in h5file.root.cv_predictions:
        table = read_table(h5file, node._v_pathname)
        types = [t for t in subarray.telescope_types if str(t) == node._v_name]
        folds = np.asarray(table["cv_fold"], dtype=np.int64)  # uint8 in the file
        starts = np.concatenate([[0], np.flatnonzero(np.diff(folds) < 0) + 1, [len(table)]])
        for tel_type, start, stop in zip(types, starts[:-1], starts[1:], strict=True):
            tel_ids = "_".join(map(str, subarray.get_tel_ids_for_type(tel_type)))
            tables[f"tel{tel_ids}"] = table[start:stop]
    return tables


class TrainingWithModelPlots(Tool):
    """
    Base class of the sst1mpipe training tools: adds to a ctapipe training tool the ``plot_dir``
    option and the plots of the trained model (feature importances, cross validation performance),
    made after the training without ever losing the model
    """

    plot_dir = Path(default_value=None, allow_none=True, file_ok=False, help=PLOT_DIR_HELP).tag(config=True)

    def setup(self):
        """
        Directory of the plots (``plot_dir``, by default <output name>_plots next to the output
        file), and file of the cross validation in it if none is given (``--cv-output``)
        """
        output = PathlibPath(self.output_path)
        self.plot_dir = PathlibPath(self.plot_dir or output.parent / f"{output.stem}_plots")
        self.plot_dir.mkdir(parents=True, exist_ok=True)
        if self.config.get("CrossValidator", {}).get("output_path") is None:
            self.config.CrossValidator.output_path = str(self.plot_dir / f"{output.stem}_cv.h5")
        super().setup()

    def finish(self):
        # the model is written by super().finish(): a failure of the plots must not lose hours of training
        try:
            self.plots = self.make_plots(self.trained_model)
        except Exception:
            self.log.exception("Plots of the model failed, the model is still written")
            self.plots = []
        super().finish()

    def make_plots(self, model):
        subarray = self.subarray_for_plots
        stem = PathlibPath(self.output_path).stem
        # feature importances of the model of each telescope (type)
        models = {
            f"tel{'_'.join(map(str, subarray.get_tel_ids_for_type(tel_type)))}": tel_model
            for tel_type, tel_model in model._models.items()
        }
        paths = model_plots.plot_feature_importances(models, model.features, self.plot_dir, stem,
                                                     title=f"{self.plot_title}: feature importances")
        cv = cross_validation_per_telescope(self.cross_validate, subarray)
        if cv:
            paths += self.plot_performance(cv, model.prefix, self.plot_dir, stem)
        return paths


class TrainEnergyRegressor(TrainingWithModelPlots, CtapipeTrainEnergyRegressor):
    """``ctapipe-train-energy-regressor`` with plots: feature importances, energy resolution, bias, migration"""

    name = "sst1mpipe-train-energy-regressor"
    aliases = {**CtapipeTrainEnergyRegressor.aliases, "plot-dir": "TrainEnergyRegressor.plot_dir"}
    plot_title = "Energy regressor"
    plot_performance = staticmethod(model_plots.plot_energy_performance)
    trained_model = property(lambda self: self.regressor)
    subarray_for_plots = property(lambda self: self.loader.subarray)


class TrainParticleClassifier(TrainingWithModelPlots, CtapipeTrainParticleClassifier):
    """``ctapipe-train-particle-classifier`` with plots: feature importances, gammaness, ROC curves"""

    name = "sst1mpipe-train-particle-classifier"
    aliases = {**CtapipeTrainParticleClassifier.aliases, "plot-dir": "TrainParticleClassifier.plot_dir"}
    plot_title = "Particle classifier"
    plot_performance = staticmethod(model_plots.plot_classifier_performance)
    trained_model = property(lambda self: self.classifier)
    subarray_for_plots = property(lambda self: self.signal_loader.subarray)


class TrainDispReconstructor(TrainingWithModelPlots, CtapipeTrainDispReconstructor):
    """``ctapipe-train-disp-reconstructor`` with plots: feature importances, disp norm, sign accuracy"""

    name = "sst1mpipe-train-disp-reconstructor"
    aliases = {**CtapipeTrainDispReconstructor.aliases, "plot-dir": "TrainDispReconstructor.plot_dir"}
    plot_title = "Disp reconstructor"
    plot_performance = staticmethod(model_plots.plot_disp_performance)
    trained_model = property(lambda self: self.models)
    subarray_for_plots = property(lambda self: self.loader.subarray)


def main_energy_regressor():
    TrainEnergyRegressor().run()


def main_particle_classifier():
    TrainParticleClassifier().run()


def main_disp_reconstructor():
    TrainDispReconstructor().run()

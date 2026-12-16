"""Machine learning reconstruction with the ctapipe reconstructors: training and application tools"""

import astropy.units as u
import numpy as np
import pytest
import tables
from astropy.coordinates import angular_separation
from astropy.table import join
from ctapipe.core import run_tool
from ctapipe.io import read_table
from ctapipe.reco import Reconstructor

from conftest import OBSERVATION_RUNS, monitoring_source_args, run_process
from sst1mpipe.resources import DATA_CONFIG_FILE, MC_CONFIG_FILES, STEREO_TRAIN_CONFIG_FILE, TEST_DATA_DIR, TRAIN_CONFIG_FILES
from sst1mpipe.scripts.sst1mpipe_apply_models_tool import ApplyModels
from sst1mpipe.scripts.sst1mpipe_train_models_tool import (
    TrainDispReconstructor,
    TrainEnergyRegressor,
    TrainParticleClassifier,
)

SIMTEL_DIR = TEST_DATA_DIR / "simtel"
GAMMA_DIFFUSE = SIMTEL_DIR / "gamma_200_800E3GeV_20_20deg_ATM52_102168.corsika.gz.NSBmed4.simtel.gz"
GAMMA_POINT = SIMTEL_DIR / "gamma_point_200_800E3GeV_20_20deg_ATM52_300669.corsika.gz.NSBmed4.simtel.gz"
PROTON = SIMTEL_DIR / "proton_400_1300E3GeV_20_20deg_ATM52_204508.corsika.gz.NSBmed4.simtel.gz"


@pytest.fixture(scope="module")
def dl1_files(tmp_path_factory):
    """DL1 files of the test simulations, with the telescope frame parameters"""
    directory = tmp_path_factory.mktemp("ml_dl1")
    files = {}
    for name, path in (("gamma", GAMMA_DIFFUSE), ("gamma_point", GAMMA_POINT), ("proton", PROTON)):
        files[name] = directory / f"{name}.dl1.h5"
        run_process(path, files[name], config=MC_CONFIG_FILES["low"])
    return files


@pytest.fixture(scope="module")
def models(dl1_files, tmp_path_factory):
    """the three models of an NSB level, trained with the sst1mpipe tools"""
    directory = tmp_path_factory.mktemp("ml_models")
    node = directory / "nsb100"
    node.mkdir()
    tools = {}
    for name, tool, inputs in (
        ("energy_regressor", TrainEnergyRegressor(), ["-i", dl1_files["gamma"]]),
        ("particle_classifier", TrainParticleClassifier(),
         ["--signal", dl1_files["gamma"], "--background", dl1_files["proton"]]),
        ("disp_reconstructor", TrainDispReconstructor(), ["-i", dl1_files["gamma"]]),
    ):
        argv = [*map(str, inputs), "-o", str(node / f"{name}.pkl"), f"--config={TRAIN_CONFIG_FILES[name]}",
                "--CrossValidator.n_cross_validations=2"]
        assert run_tool(tool, argv=argv, raises=True) == 0
        tools[name] = tool
    return directory, tools


@pytest.mark.parametrize("name", ["energy_regressor", "particle_classifier", "disp_reconstructor"])
def test_train_tools_plots(models, name):
    """the models, their cross validation and their plots (feature importances, performance)"""
    directory, tools = models
    node = directory / "nsb100"
    assert (node / f"{name}.pkl").exists()
    plot_dir = node / f"{name}_plots"
    # one figure per quantity and per telescope
    quantities = {
        "energy_regressor": ["feature_importance", "resolution", "bias", "migration"],
        "particle_classifier": ["feature_importance", "gammaness", "roc", "roc_per_energy"],
        "disp_reconstructor": ["feature_importance_norm", "feature_importance_sign", "disp_migration",
                               "disp_resolution", "disp_bias", "disp_sign"],
    }[name]
    expected = {f"{name}_tel{tel_id}_{quantity}.png" for tel_id in (1, 2) for quantity in quantities}
    assert {p.name for p in tools[name].plots} == expected
    for path in tools[name].plots:
        assert path.parent == plot_dir and path.stat().st_size > 0
    model = {"energy_regressor": "regressor", "particle_classifier": "classifier", "disp_reconstructor": "models"}[name]
    assert len(getattr(tools[name], model)._models) == 2  # one model per telescope (two telescope types)


def test_apply_models(models, dl1_files, tmp_path):
    """the models (cos_zenith feature) are applied: ctapipe DL2, stereo direction"""
    directory, _ = models
    output = tmp_path / "gamma_point.dl2.h5"
    reconstructors = [arg for path in sorted((directory / "nsb100").glob("*.pkl")) for arg in ("-r", str(path))]
    argv = ["-i", str(dl1_files["gamma_point"]), *reconstructors, "-o", str(output), "--no-progress"]
    assert run_tool(ApplyModels(), argv=argv, raises=True) == 0

    with tables.open_file(output) as h5file:
        paths = {node._v_pathname for node in h5file.walk_nodes("/dl2/event/subarray", "Table")}
    assert {"/dl2/event/subarray/energy/RandomForestRegressor", "/dl2/event/subarray/geometry/disp",
            "/dl2/event/subarray/particle_type/RandomForestClassifier"} <= paths

    # stereo direction of the events (gammas from the pointing direction, 20 deg zenith)
    geometry = join(read_table(output, "/dl2/event/subarray/geometry/disp"),
                    read_table(output, "/simulation/event/subarray/shower"), keys=["obs_id", "event_id"])
    stereo = geometry["disp_is_valid"] & (np.sum(geometry["disp_telescopes"], axis=1) == 2)
    assert np.count_nonzero(stereo) > 50
    separation = angular_separation(
        geometry["disp_az"].quantity, geometry["disp_alt"].quantity,
        geometry["true_az"].quantity, geometry["true_alt"].quantity,
    )[stereo]
    assert np.median(separation) < 1 * u.deg


@pytest.mark.parametrize("with_monitoring", [True, False])
def test_apply_models_to_observations(models, observation_monitoring, tmp_path, with_monitoring):
    """
    the models of the simulated telescope 1 are applied to the observations of telescope 21; without
    monitoring data, with the pointing of the target filled by the event source
    """
    run = OBSERVATION_RUNS[21]
    dl1 = tmp_path / "observation.dl1.h5"
    monitoring = monitoring_source_args(observation_monitoring[21]) if with_monitoring else []
    run_process(run["path"], dl1, f"--max-events={run['n_events']}", *monitoring, config=DATA_CONFIG_FILE)
    directory, _ = models
    output = tmp_path / "observation.dl2.h5"
    reconstructors = [arg for path in sorted((directory / "nsb100").glob("*.pkl")) for arg in ("-r", str(path))]
    argv = ["-i", str(dl1), *reconstructors, "-o", str(output), "--no-progress"]
    tool = ApplyModels()
    assert run_tool(tool, argv=argv, raises=True) == 0
    energy = read_table(output, "/dl2/event/telescope/energy/RandomForestRegressor/tel_021")
    assert len(energy) > 0 and np.any(energy["RandomForestRegressor_tel_is_valid"])
    geometry = read_table(output, "/dl2/event/subarray/geometry/disp")
    assert np.any(geometry["disp_is_valid"])


def test_apply_models_one_telescope(models, dl1_files, tmp_path):
    """telescopes=[1]: the DL2 of the subarray is the mono reconstruction of telescope 1"""
    directory, _ = models
    output = tmp_path / "gamma_point_tel1.dl2.h5"
    reconstructors = [arg for path in sorted((directory / "nsb100").glob("*.pkl")) for arg in ("-r", str(path))]
    argv = ["-i", str(dl1_files["gamma_point"]), *reconstructors, "-o", str(output), "--no-progress",
            "--ApplyModels.telescopes=[1]"]
    assert run_tool(ApplyModels(), argv=argv, raises=True) == 0
    stereo = read_table(output, "/dl2/event/subarray/energy/RandomForestRegressor")
    # one row per triggered event, telescope 2 never valid
    assert len(stereo) == len(read_table(output, "/dl1/event/subarray/trigger"))
    tel2 = read_table(output, "/dl2/event/telescope/energy/RandomForestRegressor/tel_002")
    assert not np.any(tel2["RandomForestRegressor_tel_is_valid"])
    mono = read_table(output, "/dl2/event/telescope/energy/RandomForestRegressor/tel_001")
    events = join(stereo, mono, keys=["obs_id", "event_id"])
    valid = events["RandomForestRegressor_is_valid"]
    assert np.count_nonzero(valid) > 0
    np.testing.assert_allclose(events["RandomForestRegressor_energy"][valid],
                               events["RandomForestRegressor_tel_energy"][valid], rtol=1e-6)
    assert np.all(np.asarray(stereo["RandomForestRegressor_telescopes"])[:, 1] == 0)



@pytest.fixture(scope="module")
def irfs(models, dl1_files, tmp_path_factory):
    """
    IRFs (cuts of the Crab paper: few events) of the DL2 of the models with the sst1mpipe IRF tools: (IRF
    directory: cuts.fits, irf_point_like.fits.gz, benchmarks_point_like.fits.gz; DL2 directory)
    """
    from astropy.table import QTable
    from pyirf.spectral import CRAB_MAGIC_JHEAP2015

    from sst1mpipe.resources import CONFIG_DIR
    from sst1mpipe.scripts.compute_irf import SST1MIrfTool
    from sst1mpipe.scripts.optimize_event_selection import SST1MEventSelectionOptimizer


    tmp_path = tmp_path_factory.mktemp("irfs")
    directory, _ = models
    reconstructors = [arg for path in sorted((directory / "nsb100").glob("*.pkl")) for arg in ("-r", str(path))]
    dl2 = tmp_path / "dl2"
    dl2.mkdir()
    for name, particle in (("gamma_point", "gamma_point"), ("proton_test", "proton")):
        argv = ["-i", str(dl1_files[particle]), *reconstructors, "-o", str(dl2 / f"{name}.dl2.h5"), "--no-progress"]
        assert run_tool(ApplyModels(), argv=argv, raises=True) == 0

    irf = tmp_path / "irf"
    irf.mkdir()
    configs = [f"--config={CONFIG_DIR / 'sst1mpipe_optimize_cuts.yaml'}",
               f"--config={CONFIG_DIR / 'sst1mpipe_irf_paper_cuts.yaml'}"]
    argv = [*configs, "-g", str(dl2 / "gamma_point.dl2.h5"), "-p", str(dl2 / "proton_test.dl2.h5"),
            "-o", str(irf / "cuts.fits")]
    optimizer = SST1MEventSelectionOptimizer()
    assert run_tool(optimizer, argv=argv, raises=True) == 0
    # spectra of the paper: Crab of MAGIC, protons + helium
    assert optimizer.event_loaders["gammas"].target_spectrum is CRAB_MAGIC_JHEAP2015
    assert optimizer.proton_target_spectrum == "DAMPE_P_HE_SPECTRUM"
    # one theta cut for all the energies (GlobalThetaPercentileCuts), gammaness cut per energy bin
    rad_max = QTable.read(irf / "cuts.fits", hdu="RAD_MAX")["cut"]
    assert len(rad_max) > 1 and np.all(rad_max == rad_max[0])
    # FixedThetaCuts: the same gammaness cuts, a fixed theta cut (0.2 deg by default)
    import astropy.units as u

    for theta_cut, options in ((0.2, []), (0.25, ["--FixedThetaCuts.theta_cut=0.25 deg"])):
        output = irf / f"cuts_fixed_{theta_cut}.fits"
        argv = [*configs, "--EventSelectionOptimizer.optimization_algorithm=FixedThetaCuts", *options,
                "-g", str(dl2 / "gamma_point.dl2.h5"), "-p", str(dl2 / "proton_test.dl2.h5"), "-o", str(output)]
        assert run_tool(SST1MEventSelectionOptimizer(), argv=argv, raises=True) == 0
        fixed = QTable.read(output, hdu="RAD_MAX")["cut"]
        assert len(fixed) == len(rad_max) and np.allclose(fixed.to_value(u.deg), theta_cut)
        np.testing.assert_array_equal(QTable.read(output, hdu="GH_CUTS")["cut"], QTable.read(irf / "cuts.fits", hdu="GH_CUTS")["cut"])
    argv = [f"--config={CONFIG_DIR / 'sst1mpipe_compute_irf.yaml'}", "--cuts", str(irf / "cuts.fits"),
            "--gamma-file", str(dl2 / "gamma_point.dl2.h5"), "--proton-file", str(dl2 / "proton_test.dl2.h5"),
            "--do-background", "--spatial-selection-applied", "--DefaultFoVOffsetBins.fov_offset_n_bins=1",
            "--output", str(irf / "irf_point_like.fits.gz"), "--benchmark-output", str(irf / "benchmarks_point_like.fits.gz")]
    assert run_tool(SST1MIrfTool(), argv=argv, raises=True) == 0
    # background of the sensitivity within 1.2 deg (Sensitivity2dMaker), the IRFs within 5 deg (DefaultFoVOffsetBins)
    sensitivity = QTable.read(irf / "benchmarks_point_like.fits.gz", hdu="SENSITIVITY")
    assert u.Quantity(sensitivity["THETA_LO"]).ravel()[0] == 0 * u.deg
    assert u.Quantity(sensitivity["THETA_HI"]).ravel()[-1] == 1.2 * u.deg
    background = QTable.read(irf / "irf_point_like.fits.gz", hdu="BACKGROUND")
    assert u.Quantity(background["THETA_HI"]).ravel()[-1] == 5 * u.deg
    # sensitivity only with more than 10 simulated gammas and protons (MinimumStatisticsSensitivity2dMaker)
    n_signal = np.asarray(sensitivity["N_SIGNAL_SIMULATED"]).ravel()
    n_background = np.asarray(sensitivity["N_BACKGROUND_SIMULATED"]).ravel()
    relative = np.asarray(sensitivity["RELATIVE_SENSITIVITY"]).ravel()
    enough = (n_signal > 10) & (n_background > 10)
    assert np.all(np.isnan(relative[~enough])) and np.any(~enough)

    # the IRFs in the GADF format of gammapy
    from gammapy.irf import Background2D, EffectiveAreaTable2D, EnergyDispersion2D, RadMax2D

    for cls, hdu in ((EffectiveAreaTable2D, "EFFECTIVE AREA"), (EnergyDispersion2D, "ENERGY DISPERSION"),
                     (RadMax2D, "RAD_MAX"), (Background2D, "BACKGROUND")):
        assert np.nanmax(cls.read(irf / "irf_point_like.fits.gz", hdu=hdu).data) > 0
    return irf, dl2


def test_plot_irfs(irfs, tmp_path):
    """Figures of the IRFs, with references"""
    from sst1mpipe.scripts.sst1mpipe_plot_irfs_tool import PlotIRFs

    def plot_irfs(argv):
        assert run_tool(PlotIRFs(), argv=argv, raises=True) == 0

    irf, dl2 = irfs
    plot_irfs(["--irf", f"stereo={irf}", "--dl2", f"stereo={dl2}", "-o", str(tmp_path / "plots")])
    names = {path.stem for path in (tmp_path / "plots").glob("*.png")}
    assert names == {"effective_area", "effective_area_protons", "energy_bias", "energy_resolution", "angular_resolution",
                     "theta_cut", "gammaness_cut", "background", "sensitivity", "sensitivity_crab", "energy_migration",
                     "gammaness", "roc"}
    # comparison: one series per input
    plot_irfs(["--irf", f"a={irf}", "--irf", f"b={irf}", "-o", str(tmp_path / "comparison")])
    assert {"energy_migration_a", "energy_migration_b", "sensitivity"} <= {
        path.stem for path in (tmp_path / "comparison").glob("*.png")}
    # with the performance of the paper (IRF directories of the same format, some quantities only)
    plot_irfs(["--irf", f"stereo={irf}", "--reference", "paper 30=ref:crab_paper_2025/stereo/ze30",
               "--reference", "paper 20=ref:crab_paper_2025/stereo/ze20", "-o", str(tmp_path / "reference")])
    assert {path.stem for path in (tmp_path / "reference").glob("*.png")} == names - {"gammaness", "roc"}
    # the paper alone: its quantities only
    plot_irfs(["--reference", "tel1=ref:crab_paper_2025/tel1/ze30", "--reference", "tel2=ref:crab_paper_2025/tel2/ze20",
               "--reference", "ASTRI=ref:astri_50h", "-o", str(tmp_path / "paper")])
    assert {path.stem for path in (tmp_path / "paper").glob("*.png")} == {
        "effective_area", "energy_bias", "energy_resolution", "angular_resolution", "sensitivity", "sensitivity_crab"}


def test_crab_paper_reference():
    """Performance of the SST-1M Crab paper in IRF directories: sensible values"""
    import astropy.units as u

    from sst1mpipe.io import REFERENCE_DIRECTORY, read_irf_directory

    stereo = read_irf_directory(REFERENCE_DIRECTORY / "crab_paper_2025" / "stereo" / "ze30")
    assert set(stereo) == {"benchmarks_point_like"}
    assert set(stereo["benchmarks_point_like"]) == {"ENERGY BIAS RESOLUTION", "ANGULAR RESOLUTION", "SENSITIVITY"}
    # best sensitivity of the stereo: ~2e-12 TeV cm-2 s-1 at ~10 TeV (Fig. 11)
    sensitivity = stereo["benchmarks_point_like"]["SENSITIVITY"]["ENERGY_FLUX_SENSITIVITY"].to_value(u.TeV / u.cm**2 / u.s)
    assert 1.5e-12 < np.nanmin(sensitivity) < 2.5e-12
    aeff = read_irf_directory(REFERENCE_DIRECTORY / "crab_paper_2025" / "tel2" / "ze20")["irf_point_like"]["EFFECTIVE AREA"]["EFFAREA"].to_value(u.m**2)
    assert 5e5 < np.nanmax(aeff) < 1e6


#: sensitivity of other instruments in sst1mpipe/resources/reference (E² dN/dE, points read on the figures of the
#: publications): directory: (reference, energy unit, [(energy, E² dN/dE in erg cm-2 s-1)])
INSTRUMENT_SENSITIVITIES = {
    "lhaaso_1yr": (
        "LHAASO (1 yr): Fig 2 in LHAASO col 2018, https://link.springer.com/article/10.1007/s41605-018-0037-3",
        u.GeV,
        [
            (153.6634615886556, 3.754698473106022e-11),
            (240.6985340697518, 1.2035478358250054e-11),
            (489.66566456144955, 3.815576123757241e-12),
            (895.8580662767178, 1.4363464415763194e-12),
            (1548.3791387970177, 1.0744385479437988e-12),
            (2697.7334209590035, 5.76317661191093e-13),
            (4587.421608158554, 4.956365252550058e-13),
            (8746.048036076914, 4.4013376413891905e-13),
            (15878.079331542003, 4.542143822336942e-13),
            (23684.84614054241, 1.9452468317768614e-13),
            (41605.06043884821, 1.0775285670493913e-13),
            (74285.6092286208, 5.596530590109233e-14),
            (132670.00037320558, 5.1327626820170326e-14),
            (233110.56709684362, 5.1293938735424906e-14),
            (419813.2944919163, 7.07207938612841e-14),
            (750173.7128410875, 2.2273960279095398e-13),
        ],
    ),
    "hawc_1yr": (
        "HAWC (1 yr): Fig 2 in HAWC col 2016, https://www.sciencedirect.com/science/article/pii/S2405601415005295?via%3Dihub",
        u.GeV,
        [
            (312.70754082889096, 2.4821784185383784e-11),
            (406.0795379904598, 1.8875085975553973e-11),
            (506.2332582968051, 1.474394701077434e-11),
            (620.8646990993665, 1.1641424773526121e-11),
            (725.0424589638405, 9.492949409859737e-12),
            (846.6966588026186, 7.65837996385966e-12),
            (1005.0450429188891, 6.1123061818792504e-12),
            (1212.6528159820657, 4.826204726479716e-12),
            (1511.765088843364, 3.935208174578947e-12),
            (1931.3762630218828, 3.073832069878877e-12),
            (2487.7423643653283, 2.506256860689843e-12),
            (3310.844065311097, 2.0877239084498234e-12),
            (4299.773424925843, 1.894991404163835e-12),
            (5769.647682799492, 1.7762445377550779e-12),
            (7554.718249174407, 1.7379921555771015e-12),
            (10055.346794570081, 1.833156795144318e-12),
            (13274.931754220937, 1.975486747521003e-12),
            (16962.4764589694, 2.2704967264869583e-12),
            (21498.331107678358, 2.6949433051918457e-12),
            (27025.298571268788, 3.1646321190090285e-12),
            (34533.27702513294, 3.837659388955406e-12),
            (42361.65637211649, 4.806269778115397e-12),
            (51121.8468366289, 5.828814924606857e-12),
            (62709.80880656513, 7.068774421636179e-12),
            (76924.45331881678, 8.572509587332269e-12),
            (103236.73479173059, 1.1326629017510099e-11),
        ],
    ),
    "veritas_50h": (
        "VERITAS (50 h): Fig 22 in https://ui.adsabs.harvard.edu/abs/2020NCimR..43..281C/abstract",
        u.TeV,
        [
            (0.13445071561209565, 2.7989765487454044e-12),
            (0.17295336993434499, 1.8696066912593394e-12),
            (0.1935506561970808, 1.6434612156435331e-12),
            (0.2612780744931726, 1.1740721737263156e-12),
            (0.2939649289555213, 1.0613730003060555e-12),
            (0.43234932738121645, 8.29297135071508e-13),
            (0.48643782894575727, 7.66682880180691e-13),
            (0.7348543677167647, 6.16050434416116e-13),
            (0.8446982037963724, 6.057315536295814e-13),
            (1.3319593877373204, 6.368801273889653e-13),
            (1.5642242378556541, 6.512497889588396e-13),
            (2.4665414804650796, 6.9245455429238e-13),
            (2.8200822827770358, 7.080896571438344e-13),
            (4.375930237948393, 8.143281310482352e-13),
            (5.00315256501573, 8.956257737944712e-13),
            (7.358393581016099, 1.1521624697566649e-12),
            (8.323433257799676, 1.267195729052601e-12),
            (12.307467645029151, 1.5762710035213683e-12),
        ],
    ),
    "hess_50h": (
        "H.E.S.S. (50 h): Fig 22 in https://ui.adsabs.harvard.edu/abs/2020NCimR..43..281C/abstract",
        u.TeV,
        [
            (0.20568922865735784, 2.6463988455392184e-12),
            (0.2275964287543443, 1.999183315947727e-12),
            (0.2518631968873063, 1.5795681488794446e-12),
            (0.2847625062147546, 1.255047521897012e-12),
            (0.345198305137716, 9.9719931890071e-13),
            (0.4141274799274541, 9.065026168181143e-13),
            (0.5049282682962686, 8.618755879418285e-13),
            (0.6254886560364484, 7.491059385323583e-13),
            (0.800195192466779, 6.621403604501413e-13),
            (1.0573844506855754, 6.402266371250526e-13),
            (1.3749261230006593, 6.155755533998118e-13),
            (1.787781601804662, 5.852708333830761e-13),
            (2.168650543699582, 6.190381546984956e-13),
            (2.520548717686202, 6.925298375355217e-13),
            (2.9613214549236844, 7.967825779923441e-13),
            (3.5732747234716133, 8.715989270799347e-13),
            (4.747632044258728, 8.814319610804054e-13),
            (5.979922560466048, 9.750744098492465e-13),
            (7.413055700272808, 1.1537703301130702e-12),
        ],
    ),
    "astri_50h": (
        "ASTRI Mini-Array (50 h): Fig 4 in ASTRI col 2022, https://arxiv.org/pdf/2208.03177.pdf",
        u.TeV,
        [
            (0.4004203818792009, 6.844587889113004e-11),
            (0.6314244219820897, 3.83378946293183e-12),
            (0.9952911474633526, 1.8684461844733356e-12),
            (1.5798789597490586, 1.005110850202892e-12),
            (2.4937016271797585, 7.812581684540606e-13),
            (3.9381551209028465, 7.266873409566725e-13),
            (6.261739469937325, 6.943727773752925e-13),
            (9.893200990187538, 7.523540469549305e-13),
            (15.738620533172897, 8.602798812796036e-13),
            (25.042413157337197, 1.0474845267985117e-12),
            (39.85131003247597, 1.3339777003835077e-12),
            (63.002477617123105, 1.7928544826328416e-12),
            (99.58739170774423, 2.283230666974204e-12),
            (158.55344222243886, 3.417636857094684e-12),
        ],
    ),
}


@pytest.mark.parametrize("name", list(INSTRUMENT_SENSITIVITIES))
def test_instrument_sensitivities(name):
    """Sensitivity of other instruments: the points of the publications, one per reconstructed energy bin"""
    from sst1mpipe.io import REFERENCE_DIRECTORY, read_irf_directory

    data = read_irf_directory(REFERENCE_DIRECTORY / name)
    assert set(data) == {"benchmarks_point_like"} and set(data["benchmarks_point_like"]) == {"SENSITIVITY"}
    _, unit, points = INSTRUMENT_SENSITIVITIES[name]
    energy, expected = np.array(points).T
    energy = energy * unit
    row = data["benchmarks_point_like"]["SENSITIVITY"][0]
    np.testing.assert_allclose(row["ENERGY_FLUX_SENSITIVITY"].ravel().to_value("erg cm-2 s-1"), expected, rtol=1e-6)
    assert np.all((row["ENERG_LO"].ravel() < energy) & (energy < row["ENERG_HI"].ravel()))


@pytest.mark.parametrize("with_monitoring", [True, False])
def test_dl2_dl3(models, irfs, observation_monitoring, tmp_path, with_monitoring):
    """
    DL3 of an observation of telescope 21 (models and IRFs of telescope 1): read by gammapy with its
    point-like IRFs; IRFs of the closest zenith angle; pointing of the target without monitoring data
    """
    import shutil

    from astropy.coordinates import angular_separation
    from ctapipe.irf import OptimizationResult
    from gammapy.data import DataStore

    from sst1mpipe.io.dl3 import select_irf_directory
    from sst1mpipe.scripts.sst1mpipe_dl2_dl3_tool import DL2ToDL3

    run = OBSERVATION_RUNS[21]
    dl1 = tmp_path / "observation.dl1.h5"
    monitoring = monitoring_source_args(observation_monitoring[21]) if with_monitoring else []
    run_process(run["path"], dl1, f"--max-events={run['n_events']}", *monitoring, config=DATA_CONFIG_FILE)
    directory, _ = models
    dl2 = tmp_path / "observation.dl2.h5"
    reconstructors = [arg for path in sorted((directory / "nsb100").glob("*.pkl")) for arg in ("-r", str(path))]
    assert run_tool(ApplyModels(), argv=["-i", str(dl1), *reconstructors, "-o", str(dl2), "--no-progress"],
                    raises=True) == 0

    # IRFs at two zenith angles; the ze40 ones without gammaness cut (the test models are poor)
    irf, _ = irfs
    irf_directories = tmp_path / "irf"
    shutil.copytree(irf, irf_directories / "ze20")
    shutil.copytree(irf, irf_directories / "ze40")
    cuts = OptimizationResult.read(irf / "cuts.fits")
    cuts.gh_cuts["cut"] = 0.0
    cuts.write(irf_directories / "ze40" / "cuts.fits", overwrite=True)
    assert select_irf_directory(irf_directories, 30.5 * u.deg).name == "ze40"
    assert select_irf_directory(irf_directories, 25 * u.deg).name == "ze20"
    assert select_irf_directory(irf, 60 * u.deg) == irf

    output = tmp_path / "dl3"
    argv = ["-i", str(dl2), "--irf-directory", str(irf_directories / "ze40"), "-o", str(output)]
    assert run_tool(DL2ToDL3(), argv=argv, raises=True) == 0
    from astropy.io import fits
    from gadf_check import check_dl3_file, check_index

    dl3_files = sorted(output.glob("*.dl3.fits.gz"))
    assert len(dl3_files) == 1
    assert check_dl3_file(dl3_files[0]) == []
    assert check_index(output) == []
    header = fits.getheader(dl3_files[0], "EVENTS")
    assert header["INSTRUME"] == "SST-1M-1" and header["ORIGIN"] and header["CREATOR"].startswith("sst1mpipe-dl2-dl3")
    assert header["TIMESYS"] == "TT" and header["DATE-OBS"] and header["RA_OBJ"] == pytest.approx(header["RA_PNT"], abs=2)
    store = DataStore.from_dir(output)
    # the HDU types of GADF (the POINTING HDU is in the files, not in the index)
    assert set(store.hdu_table["HDU_TYPE"]) == {"events", "gti", "aeff", "edisp", "rad_max", "bkg"}
    assert {"OBS_ID", "OBS_MODE", "RA_PNT", "DEC_PNT", "TSTART", "TSTOP", "ZEN_PNT", "LIVETIME"} <= set(store.obs_table.colnames)
    observation = store.get_observations(required_irf="point-like")[0]
    events = observation.events.table
    valid = read_table(dl2, "/dl2/event/subarray/particle_type/RandomForestClassifier")["RandomForestClassifier_is_valid"]
    assert 0 < len(events) <= np.count_nonzero(valid)
    assert observation.obs_id == read_table(dl2, "/dl1/event/subarray/trigger")["obs_id"][0]
    assert all(irf is not None for irf in (observation.rad_max, observation.aeff, observation.edisp, observation.bkg, observation.gti))
    # events around the pointing (wobble of the observation)
    pointing = observation.pointing.fixed_icrs
    separation = angular_separation(events["RA"].quantity, events["DEC"].quantity, pointing.ra, pointing.dec)
    assert np.all(separation < 5 * u.deg)
    target = read_table(dl2, "/configuration/observation/observation_block")["target"][0]
    assert store.obs_table["OBJECT"][0] == target
    assert 0 < store.obs_table["ZEN_PNT"].quantity[0] < 90 * u.deg
@pytest.mark.parametrize("site, zenith, minimum", [("north", 20, 1.576e-13), ("south", 20, 9.324e-14),
                                                   ("north", 60, 2.739e-13), ("south", 60, 1.697e-13)])
def test_ctao_prod5_reference(site, zenith, minimum):
    """CTAO prod5 (DiffSens, EffectiveAreaEtrue, AngResEtrue of the ROOT files of the release): best sensitivity"""
    from sst1mpipe.io import REFERENCE_DIRECTORY, read_irf_directory

    data = read_irf_directory(REFERENCE_DIRECTORY / "ctao_prod5" / site / f"ze{zenith}")
    assert set(data["irf_point_like"]) == {"EFFECTIVE AREA"}
    assert set(data["benchmarks_point_like"]) == {"ANGULAR RESOLUTION", "SENSITIVITY"}
    sensitivity = data["benchmarks_point_like"]["SENSITIVITY"]["ENERGY_FLUX_SENSITIVITY"].to_value("erg cm-2 s-1")
    assert np.nanmin(sensitivity) == pytest.approx(minimum, rel=1e-3)


def test_cut_without_n_events():
    """the cuts of the optimization of the sensitivity have no n_events: all the bins drawn"""
    from astropy.table import QTable

    from sst1mpipe.visualization.irf import get_cut_values

    table = QTable({"low": [1, 2] * u.TeV, "high": [2, 4] * u.TeV, "cut": [0.2, 0.1] * u.deg})
    np.testing.assert_allclose(get_cut_values(table)[1], [0.2, 0.1])
    table["n_events"] = [5, 20]
    assert np.isnan(get_cut_values(table)[1][0]) and get_cut_values(table)[1][1] == 0.1


def test_stereo_models(dl1_files, tmp_path):
    """
    stereo models: the stereo parameters of the HillasReconstructor (impact distance, h_max) as features,
    trained on the events reconstructed by both telescopes; predictions only for these events
    """
    directory = tmp_path / "stereo"
    directory.mkdir()
    for name, tool, inputs in (
        ("energy_regressor", TrainEnergyRegressor(), ["-i", dl1_files["gamma"]]),
        ("particle_classifier", TrainParticleClassifier(),
         ["--signal", dl1_files["gamma"], "--background", dl1_files["proton"]]),
        ("disp_reconstructor", TrainDispReconstructor(), ["-i", dl1_files["gamma"]]),
    ):
        argv = [*map(str, inputs), "-o", str(directory / f"{name}.pkl"),
                f"--config={TRAIN_CONFIG_FILES[name]}",
                f"--config={STEREO_TRAIN_CONFIG_FILE}", "--CrossValidator.n_cross_validations=2"]
        assert run_tool(tool, argv=argv, raises=True) == 0
        model = Reconstructor.read(directory / f"{name}.pkl")
        assert {"HillasReconstructor_tel_impact_distance", "HillasReconstructor_h_max"} <= set(model.features)

    output = tmp_path / "gamma_point.dl2.h5"
    reconstructors = [arg for path in sorted(directory.glob("*.pkl")) for arg in ("-r", str(path))]
    argv = ["-i", str(dl1_files["gamma_point"]), *reconstructors, "-o", str(output), "--no-progress"]
    assert run_tool(ApplyModels(), argv=argv, raises=True) == 0
    energy = read_table(output, "/dl2/event/subarray/energy/RandomForestRegressor")
    geometry = read_table(output, "/dl2/event/subarray/geometry/HillasReconstructor")
    events = join(energy, geometry, keys=["obs_id", "event_id"])
    valid = np.asarray(events["RandomForestRegressor_is_valid"], dtype=bool)
    assert np.any(valid)
    # only the events with the stereo parameters
    assert np.all(np.isfinite(events["HillasReconstructor_h_max"][valid]))

    # stereo direction of the stereo disp model (StereoDispSignClosestCombiner): two telescopes at most
    disp = read_table(output, "/dl2/event/subarray/geometry/disp")
    n_telescopes = np.sum(np.asarray(disp["disp_telescopes"]), axis=1)
    assert np.any(disp["disp_is_valid"])
    assert np.all(n_telescopes[np.asarray(disp["disp_is_valid"], dtype=bool)] <= 2)


def test_model_written_when_plots_fail(dl1_files, tmp_path, monkeypatch):
    """a failure of the plots is logged, the trained model is still written"""
    def fail(*args, **kwargs):
        raise ValueError("plot failure")

    monkeypatch.setattr(TrainEnergyRegressor, "plot_performance", staticmethod(fail))
    tool = TrainEnergyRegressor()
    argv = ["-i", str(dl1_files["gamma"]), "-o", str(tmp_path / "energy_regressor.pkl"),
            f"--config={TRAIN_CONFIG_FILES['energy_regressor']}", "--CrossValidator.n_cross_validations=2"]
    assert run_tool(tool, argv=argv, raises=True) == 0
    assert (tmp_path / "energy_regressor.pkl").exists()
    assert tool.plots == []

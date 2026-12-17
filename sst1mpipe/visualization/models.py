"""
Plots of the trained models (random forests of the ctapipe reconstructors): feature importances,
and performance from the cross validation of the ctapipe training tools. One plot per figure, per
telescope (``<stem>_<label>_<quantity>.png``), with the same axis limits for all the figures
(``sst1mpipe.visualization.utils.LIMITS``) to compare them.
"""
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from ctaplot import plots as ctaplot

from sst1mpipe.visualization.utils import (
    COLORS,
    ENERGY_BINS,
    LIMITS,
    MUTED,
    bias_resolution,
    figure,
    plot_per_log_energy_bin,
    quantity,
    save,
)

__all__ = [
    "plot_feature_importances",
    "plot_energy_performance",
    "plot_classifier_performance",
    "plot_disp_performance",
]

# plot labels of the model features, a feature missing here is shown with its column name
FEATURE_LABELS = {
    "hillas_intensity": "intensity",
    "log_hillas_intensity": r"$\log_{10}$ intensity",
    "hillas_length": "length",
    "hillas_width": "width",
    "hillas_wl": "width / length",
    "hillas_skewness": "skewness",
    "hillas_kurtosis": "kurtosis",
    "hillas_psi": r"orientation $\psi$",
    "hillas_r": r"centroid distance $r$",
    "hillas_phi": r"centroid angle $\phi$",
    "hillas_fov_lon": "centroid FoV lon.",
    "hillas_fov_lat": "centroid FoV lat.",
    "camera_frame_hillas_x": r"centroid $x$",
    "camera_frame_hillas_y": r"centroid $y$",
    "timing_slope": "time gradient",
    "timing_intercept": "time intercept",
    "leakage_intensity_width_1": "leakage (1 ring)",
    "leakage_intensity_width_2": "leakage (2 rings)",
    "leakage_pixels_width_1": "leakage pixels (1 ring)",
    "leakage_pixels_width_2": "leakage pixels (2 rings)",
    "concentration_core": "concentration core",
    "concentration_cog": "concentration c.o.g.",
    "concentration_pixel": "concentration pixel",
    "morphology_n_pixels": "number of pixels",
    "morphology_n_islands": "number of islands",
    "HillasReconstructor_h_max": r"$h_\mathrm{max}$",
    "HillasReconstructor_tel_impact_distance": "impact distance",
    "HillasReconstructor_alt": "altitude",
    "HillasReconstructor_az": "azimuth",
}


def plot_feature_importances(models, features, directory, stem, title):
    """
    Feature importances of random forests, one figure per model: ``models`` {label: scikit-learn
    model, or (norm regressor, sign classifier) of the disp}
    """
    paths = []
    for label, model in models.items():
        parts = {"": model} if not isinstance(model, tuple) else {"_norm": model[0], "_sign": model[1]}
        for suffix, part in parts.items():
            name = {"": "", "_norm": " (disp norm)", "_sign": " (disp sign)"}[suffix]
            fig, ax = plot_feature_importance(features, part.feature_importances_,
                                              f"{title} {label.replace('tel', 'tel ')}{name}")
            paths.append(save(fig, directory / f"{stem}_{label}_feature_importance{suffix}.png"))
    return paths


def plot_feature_importance(features, importances, label):
    """Horizontal bars of the feature importances, most important on top, with the 1/N level"""
    order = np.argsort(importances)
    fig, ax = plt.subplots(figsize=(7, max(3, 0.35 * len(features))))
    ax.barh([FEATURE_LABELS.get(features[i], features[i]) for i in order], importances[order],
            color=COLORS[0], label=label)
    ax.axvline(1 / len(features), color=MUTED, lw=1, ls="--", label=r"$1/N_\mathrm{features}$")
    ax.set(xlabel="importance", xlim=(0, min(1, importances.max() + 0.1)))
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right")
    return fig, ax


def plot_energy_performance(cv_tables, prefix, directory, stem):
    """Energy resolution, bias and migration matrix, ``cv_tables``: {label: cross validation table}"""
    paths = []
    for label, table in cv_tables.items():
        true, reco = quantity(table["truth"], u.TeV), quantity(table[f"{prefix}_energy"], u.TeV)
        bias, resolution = bias_resolution(true, reco, true)

        fig, ax = figure()
        plot_per_log_energy_bin(ax, resolution, color=COLORS[0])
        ax.set(xlabel="true energy (TeV)", ylabel="energy resolution", ylim=LIMITS["resolution"])
        paths.append(save(fig, directory / f"{stem}_{label}_resolution.png", f"Energy resolution, {label}"))

        fig, ax = figure()
        plot_per_log_energy_bin(ax, bias, color=COLORS[0])
        ax.axhline(0, color=MUTED, lw=1)
        ax.set(xlabel="true energy (TeV)", ylabel="energy bias", ylim=LIMITS["bias"])
        paths.append(save(fig, directory / f"{stem}_{label}_bias.png", f"Energy bias, {label}"))

        fig, ax = figure()
        edges = np.geomspace(*LIMITS["energy"], 61)
        counts, _, _ = np.histogram2d(true.to_value(u.TeV), reco.to_value(u.TeV), bins=[edges, edges])
        mesh = ax.pcolormesh(edges, edges, np.ma.masked_equal(counts.T, 0), cmap="Blues")
        ax.plot(LIMITS["energy"], LIMITS["energy"], color=MUTED, lw=1, ls="--")
        ax.set(xscale="log", yscale="log", xlim=LIMITS["energy"], ylim=LIMITS["energy"],
               xlabel="true energy (TeV)", ylabel="reconstructed energy (TeV)")
        fig.colorbar(mesh, ax=ax, label="events")
        paths.append(save(fig, directory / f"{stem}_{label}_migration.png", f"Energy migration, {label}"))
    return paths


def plot_classifier_performance(cv_tables, prefix, directory, stem):
    """Gammaness distributions and ROC curves (all energies, per true energy)"""
    paths = []
    for label, table in cv_tables.items():
        truth, gammaness = np.asarray(table["truth"]), np.asarray(table[f"{prefix}_prediction"])  # truth 1: gammas

        fig, ax = figure()
        bins = np.linspace(0, 1, 41)
        for value, name, color in ((1, "gammas", COLORS[0]), (0, "background", COLORS[1])):
            ax.hist(gammaness[truth == value], bins=bins, histtype="step", density=True, lw=2, color=color, label=name)
        ax.set(xlabel="gammaness", ylabel="probability density", xlim=(0, 1))
        ax.legend(frameon=False)
        paths.append(save(fig, directory / f"{stem}_{label}_gammaness.png", f"Gammaness, {label}"))

        fig, ax = figure()
        ctaplot.plot_roc_curve_gammaness(truth, gammaness, gamma_label=1, ax=ax, color=COLORS[0])
        ax.set(xlim=LIMITS["fraction"], ylim=LIMITS["fraction"])
        paths.append(save(fig, directory / f"{stem}_{label}_roc.png", f"ROC curve, {label}"))

        fig, ax = figure()
        ctaplot.plot_roc_curve_gammaness_per_energy(
            truth, gammaness, quantity(table["true_energy"], u.TeV), gamma_label=1,
            energy_bins=ENERGY_BINS[::4], ax=ax,
        )
        ax.set(xlim=LIMITS["fraction"], ylim=LIMITS["fraction"])
        paths.append(save(fig, directory / f"{stem}_{label}_roc_per_energy.png", f"ROC curves per true energy, {label}"))
    return paths


def plot_disp_performance(cv_tables, prefix, directory, stem):
    """Disp norm migration, bias and resolution of the disp norm, sign accuracy per true energy"""
    paths = []
    for label, table in cv_tables.items():
        truth = quantity(table["truth"], u.deg).to_value(u.deg)
        disp = quantity(table[f"{prefix}_parameter"], u.deg).to_value(u.deg)
        energy = quantity(table["true_energy"], u.TeV)

        fig, ax = figure()
        edges = np.linspace(*LIMITS["disp"], 61)
        counts, _, _ = np.histogram2d(np.abs(truth), np.abs(disp), bins=[edges, edges])
        mesh = ax.pcolormesh(edges, edges, np.ma.masked_equal(counts.T, 0), cmap="Blues")
        ax.plot(LIMITS["disp"], LIMITS["disp"], color=MUTED, lw=1, ls="--")
        ax.set(xlim=LIMITS["disp"], ylim=LIMITS["disp"], xlabel="|true disp| (deg)", ylabel="|reconstructed disp| (deg)")
        fig.colorbar(mesh, ax=ax, label="events")
        paths.append(save(fig, directory / f"{stem}_{label}_disp_migration.png", f"Disp norm, {label}"))

        bias, resolution = bias_resolution(np.abs(truth), np.abs(disp), energy)
        fig, ax = figure()
        plot_per_log_energy_bin(ax, resolution, color=COLORS[0])
        ax.set(xlabel="true energy (TeV)", ylabel="disp norm resolution", ylim=LIMITS["resolution"])
        paths.append(save(fig, directory / f"{stem}_{label}_disp_resolution.png", f"Disp norm resolution, {label}"))

        fig, ax = figure()
        plot_per_log_energy_bin(ax, bias, color=COLORS[0])
        ax.axhline(0, color=MUTED, lw=1)
        ax.set(xlabel="true energy (TeV)", ylabel="disp norm bias", ylim=LIMITS["bias"])
        paths.append(save(fig, directory / f"{stem}_{label}_disp_bias.png", f"Disp norm bias, {label}"))

        index = np.digitize(energy.to_value(u.TeV), ENERGY_BINS.to_value(u.TeV)) - 1
        right = np.sign(truth) == np.sign(disp)
        accuracy = np.array([right[index == i].mean() if np.count_nonzero(index == i) >= 10 else np.nan
                             for i in range(len(ENERGY_BINS) - 1)])
        fig, ax = figure()
        plot_per_log_energy_bin(ax, accuracy, color=COLORS[0])
        ax.set(xlabel="true energy (TeV)", ylabel="right sign fraction", ylim=LIMITS["fraction"])
        paths.append(save(fig, directory / f"{stem}_{label}_disp_sign.png", f"Disp sign accuracy, {label}"))
    return paths

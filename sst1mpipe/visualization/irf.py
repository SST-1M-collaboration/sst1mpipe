"""
Plots of the IRFs and benchmarks of ``sst1mpipe-compute-irf`` (point-like), and of the gamma/hadron
separation of the DL2: one plot per figure, with the axis limits of `IRF_LIMITS` for all the figures.
The tables are read by `sst1mpipe.io.read_irf_directory` and `sst1mpipe.io.read_gammaness`.
Each function takes ``inputs`` {label: data} and draws one series per label: one label for the plots
of one mode (e.g. ``tel1``), several to compare them. ``references``: other IRF directories drawn as
lines, e.g. the published performance in `sst1mpipe.io.REFERENCE_DIRECTORY`.
"""
from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from pyirf.spectral import CRAB_MAGIC_JHEAP2015

from sst1mpipe.visualization.utils import COLORS, LIMITS, MUTED, figure, plot_per_log_energy_bin, save

__all__ = ["IRF_LIMITS", "compute_crab_energy_flux", "plot_irfs", "plot_gamma_hadron_separation"]

#: axis limits of the IRF figures, in addition to the ones of the models (`sst1mpipe.visualization.utils.LIMITS`)
IRF_LIMITS = {
    **LIMITS,
    "bias": (-20, 20),  # %
    "resolution": (0, 30),  # %
    "migration": (0, 2),  # reconstructed / true energy
    "effective_area": (1e0, 1e7),  # m2
    "angular_resolution": (0, 0.5),  # deg
    "theta_cut": (0, 0.6),  # deg
    "gammaness_cut": (0, 1),
    "background": (1e-6, 1e2),  # s-1 sr-1 TeV-1
    "sensitivity": (5e-14, 1e-10),  # TeV cm-2 s-1
    "crab": (1, 1e3),  # % Crab
}

#: axis labels of the IRF figures (matplotlib mathtext: the exponents do not depend on the glyphs of the font)
E_TRUE = r"$E_\mathrm{true}$ (TeV)"
E_RECO = r"$E_\mathrm{reco}$ (TeV)"
LABELS = {
    "effective_area": r"$A_\mathrm{eff}$ (m$^2$)",
    "effective_area_protons": r"$A_\mathrm{eff}$, protons (m$^2$)",
    "energy_bias": "energy bias (%)",
    "energy_resolution": "energy resolution (%)",
    "angular_resolution": r"$\theta_{68}$ (deg)",
    "theta_cut": r"$\theta$ cut (deg)",
    "gammaness_cut": "gammaness cut",
    "background": r"background (s$^{-1}$ sr$^{-1}$ TeV$^{-1}$)",
    "sensitivity_crab": "sensitivity (% Crab)",
    "sensitivity": r"$E^2\,\mathrm{d}N/\mathrm{d}E$ (TeV cm$^{-2}$ s$^{-1}$)",
    "migration": r"$E_\mathrm{reco}/E_\mathrm{true}$",
}


def compute_crab_energy_flux(energy):
    """E² dN/dE (TeV cm-2 s-1) of the Crab Nebula of MAGIC (Aleksić et al. 2015), as the SST-1M Crab paper"""
    energy = u.Quantity(energy, u.TeV)
    return (energy**2 * CRAB_MAGIC_JHEAP2015(energy)).to_value(u.TeV / u.cm**2 / u.s)


def get_energy_bins(row, prefix="ENERG"):
    """Energy bin edges (TeV) of one row of a GADF HDU (``ENERG_LO``, ``ENERG_HI``)"""
    return np.append(row[f"{prefix}_LO"].ravel().to_value(u.TeV), row[f"{prefix}_HI"].ravel()[-1].to_value(u.TeV))


def get_cut_values(table, min_events=10):
    """
    Energy bin edges (TeV) and cut per reconstructed energy bin of a table of ``cuts.fits``, NaN in the bins
    with fewer than ``min_events`` events (fill value of ctapipe). Only the percentile cuts have ``n_events``.
    """
    values = np.asarray(u.Quantity(table["cut"]).value, dtype=float)
    if "n_events" in table.colnames:
        values[np.asarray(table["n_events"]) < min_events] = np.nan
    return np.append(table["low"].to_value(u.TeV), table["high"][-1].to_value(u.TeV)), values


def plot_steps_per_energy_bin(ax, bins, values, **kwargs):
    """Values per energy bin (``bins``: edges in TeV) as a step line, with gaps where there is no value"""
    x = np.repeat(bins, 2)[1:-1]
    y = np.repeat(np.where(np.isfinite(values) & (values != 0), values, np.nan), 2)
    ax.plot(x, y, lw=1.5, **kwargs)


def plot_irfs(inputs, directory, title="", references=None):
    """
    One figure per quantity in ``directory`` (``<quantity>.png``), one series per input:
    ``inputs`` {label: tables of `sst1mpipe.io.read_irf_directory`} drawn as points, ``references``
    (same format) drawn as lines. The quantities of none of the inputs are not drawn. No figure titles:
    the labels of the series and ``title`` (e.g. ``30°, optimized cuts``, as the title of the legend)
    say what is drawn.
    """
    references = references or {}
    colors = dict(zip([*inputs, *(f"reference {label}" for label in references)], COLORS * 2, strict=False))
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []

    def legend(ax):
        if ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=8, title=title or None, title_fontsize=8)

    def draw(ax, file, hdu, get):
        """Series of the inputs and references with the HDU ``hdu`` of ``file``: False if none"""
        drawn = False
        for label, irfs in inputs.items():
            if hdu in irfs.get(file, {}):
                bins, values = get(irfs[file][hdu])
                plot_per_log_energy_bin(ax, values, bins=bins * u.TeV, color=colors[label], label=label)
                drawn = True
        for label, irfs in references.items():
            if hdu in irfs.get(file, {}):
                plot_steps_per_energy_bin(ax, *get(irfs[file][hdu]), color=colors[f"reference {label}"], label=label)
                drawn = True
        return drawn

    def plot_per_energy(name, xlabel, ylim, file, hdu, get, log=False, zero_line=False):
        fig, ax = figure()
        if not draw(ax, file, hdu, get):
            plt.close(fig)
            return
        if zero_line:
            ax.axhline(0, color=MUTED, lw=1)
        ax.set(xscale="log", xlim=IRF_LIMITS["energy"], ylim=ylim, xlabel=xlabel, ylabel=LABELS[name])
        if log:
            ax.set_yscale("log")
        legend(ax)
        paths.append(save(fig, directory / f"{name}.png"))

    def get_column(column, unit=None, scale=1):
        """Bins and values of a column of the first row of a GADF HDU"""
        def get(table):
            values = table[0][column].ravel()
            values = values.to_value(unit) if unit is not None else np.asarray(values, dtype=float)
            return get_energy_bins(table[0]), scale * values
        return get

    irf, benchmarks = "irf_point_like", "benchmarks_point_like"
    plot_per_energy("effective_area", E_TRUE, IRF_LIMITS["effective_area"], irf, "EFFECTIVE AREA",
                    get_column("EFFAREA", u.m**2), log=True)
    plot_per_energy("effective_area_protons", E_TRUE, IRF_LIMITS["effective_area"], irf, "EFFECTIVE AREA PROTONS",
                    get_column("EFFAREA", u.m**2), log=True)
    # bias and resolution in %
    plot_per_energy("energy_bias", E_TRUE, IRF_LIMITS["bias"], benchmarks, "ENERGY BIAS RESOLUTION",
                    get_column("BIAS", scale=100), zero_line=True)
    plot_per_energy("energy_resolution", E_TRUE, IRF_LIMITS["resolution"], benchmarks, "ENERGY BIAS RESOLUTION",
                    get_column("RESOLUTION", scale=100))
    plot_per_energy("angular_resolution", E_TRUE, IRF_LIMITS["angular_resolution"], benchmarks, "ANGULAR RESOLUTION",
                    get_column("ANGULAR_RESOLUTION_68", u.deg))
    plot_per_energy("theta_cut", E_RECO, IRF_LIMITS["theta_cut"], "cuts", "RAD_MAX", get_cut_values)
    plot_per_energy("gammaness_cut", E_RECO, IRF_LIMITS["gammaness_cut"], "cuts", "GH_CUTS", get_cut_values)
    plot_per_energy("background", E_RECO, IRF_LIMITS["background"], irf, "BACKGROUND",
                    get_column("BKG", u.Unit("s-1 sr-1 TeV-1")), log=True)
    plot_per_energy("sensitivity_crab", E_RECO, IRF_LIMITS["crab"], benchmarks, "SENSITIVITY",
                    get_column("RELATIVE_SENSITIVITY", scale=100), log=True)

    # E² flux sensitivity, with the Crab Nebula
    fig, ax = figure()
    energy = np.geomspace(*IRF_LIMITS["energy"], 50)
    for fraction in (1, 0.1, 0.01):
        ax.plot(energy, fraction * compute_crab_energy_flux(energy), color=MUTED, lw=1, ls="--")
        ax.annotate(f"{fraction:.0%} Crab", (0.15, fraction * compute_crab_energy_flux(0.15)), color=MUTED,
                    fontsize=9, xytext=(0, 4), textcoords="offset points")
    if draw(ax, benchmarks, "SENSITIVITY", get_column("ENERGY_FLUX_SENSITIVITY", u.TeV / u.cm**2 / u.s)):
        ax.set(xscale="log", yscale="log", xlim=IRF_LIMITS["energy"], ylim=IRF_LIMITS["sensitivity"], xlabel=E_RECO,
               ylabel=LABELS["sensitivity"])
        legend(ax)
        paths.append(save(fig, directory / "sensitivity.png"))
    else:
        plt.close(fig)

    # energy migration: one figure per input
    for label, irfs in inputs.items():
        if "ENERGY DISPERSION" not in irfs.get(irf, {}):
            continue
        row = irfs[irf]["ENERGY DISPERSION"][0]
        energy_bins = get_energy_bins(row)
        migra = np.append(row["MIGRA_LO"].ravel(), row["MIGRA_HI"].ravel()[-1])
        # (offset, migra, energy): first offset bin
        matrix = np.asarray(row["MATRIX"]).reshape(-1, len(migra) - 1, len(energy_bins) - 1)[0]
        fig, ax = figure()
        mesh = ax.pcolormesh(energy_bins, migra, np.ma.masked_equal(matrix, 0), cmap="Blues")
        ax.axhline(1, color=MUTED, lw=1, ls="--")
        ax.set(xscale="log", xlim=IRF_LIMITS["energy"], ylim=IRF_LIMITS["migration"], xlabel=E_TRUE,
               ylabel=LABELS["migration"])
        fig.colorbar(mesh, ax=ax, label="probability density")
        ax.text(0.03, 0.95, ", ".join(text for text in (label, title) if text), transform=ax.transAxes, fontsize=8,
                va="top")
        name = "energy_migration" if len(inputs) == 1 else f"energy_migration_{label.replace('/', '_')}"
        paths.append(save(fig, directory / f"{name}.png"))
    return paths


def plot_gamma_hadron_separation(inputs, directory, title=""):
    """
    Gammaness of the gammas and protons, and ROC curve (gamma: the positive class; true positive rate:
    gammas classified as gammas, false positive rate: protons classified as gammas) with its area
    (AUC), one series per input: ``inputs`` {label: (gammaness of the gammas, gammaness of the protons)},
    e.g. of `sst1mpipe.io.read_gammaness`
    """
    from sklearn.metrics import roc_auc_score, roc_curve

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    bins = np.linspace(0, 1, 41)
    for label, (gammas, protons) in inputs.items():
        fig, ax = figure()
        for values, name, color in ((gammas, "gammas", COLORS[0]), (protons, "protons", COLORS[1])):
            ax.hist(values, bins=bins, histtype="step", density=True, lw=2, color=color, label=name)
        ax.set(xlim=(0, 1), xlabel="gammaness", ylabel="probability density")
        ax.legend(frameon=False, fontsize=8, title=", ".join(text for text in (label, title) if text), title_fontsize=8)
        name = "gammaness" if len(inputs) == 1 else f"gammaness_{label.replace('/', '_')}"
        paths.append(save(fig, directory / f"{name}.png"))

    fig, ax = figure()
    for (label, (gammas, protons)), color in zip(inputs.items(), COLORS, strict=False):
        truth = np.concatenate([np.ones(len(gammas)), np.zeros(len(protons))])
        scores = np.concatenate([gammas, protons])
        false_positive, true_positive, _ = roc_curve(truth, scores)
        ax.plot(false_positive, true_positive, color=color, label=f"{label} (AUC {roc_auc_score(truth, scores):.3f})")
    ax.plot([0, 1], [0, 1], color=MUTED, lw=1, ls="--")
    ax.set(xlim=IRF_LIMITS["fraction"], ylim=IRF_LIMITS["fraction"], xlabel="false positive rate (protons)",
           ylabel="true positive rate (gammas)")
    ax.legend(frameon=False, fontsize=8, title=title or None, title_fontsize=8)
    paths.append(save(fig, directory / "roc.png"))
    return paths

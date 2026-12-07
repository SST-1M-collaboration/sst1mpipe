"""
Common plotting tools of sst1mpipe: style of the figures, axis limits (``LIMITS``), energy bins,
one plot per figure (``figure``, ``save``), bias and resolution per energy bin.
"""
import astropy.units as u
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from pyirf.binning import create_bins_per_decade  # noqa: E402

__all__ = [
    "LIMITS",
    "ENERGY_BINS",
    "COLORS",
    "MUTED",
    "quantity",
    "bias_resolution",
    "figure",
    "save",
    "plot_per_log_energy_bin",
]

#: true energy bins of the performance plots: 10^-1 to 10^3 TeV, 5 per decade
ENERGY_BINS = create_bins_per_decade(10**-1 * u.TeV, 10**3 * u.TeV, bins_per_decade=5)

#: axis limits of all the figures
LIMITS = {
    "energy": (0.1, 1000),  # TeV
    "bias": (-0.5, 0.5),  # relative
    "resolution": (0, 0.5),  # relative
    "disp": (0, 4),  # deg
    "fraction": (0, 1.02),
}

INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#8a5a2b"]
plt.rcParams.update({
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.titlecolor": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2, "lines.markersize": 5,
    "font.size": 11, "figure.facecolor": SURFACE, "savefig.facecolor": SURFACE,
})


def quantity(column, unit):
    """A table column as a quantity (in ``unit`` if it has no unit)"""
    return column.quantity.to(unit) if column.unit is not None else u.Quantity(np.asarray(column), unit)


def figure():
    """One plot per figure"""
    return plt.subplots(figsize=(7, 5))


def save(fig, path, title=None):
    """Save and close a figure, with a title if given"""
    if title:
        fig.axes[0].set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def bias_resolution(true, reco, energy, bins=ENERGY_BINS, min_events=10, quantiles=(16, 50, 84)):
    """
    Bias and resolution of the relative error ``reco / true - 1`` per bin of ``energy``, NaN with
    fewer than ``min_events`` events.

    With the default ``quantiles`` (16, 50, 84 %), bias = median and resolution = half of the
    16-84 % inter-quantile distance (the 68 % containment, percentile equivalent of the standard
    deviation), as in pyirf (``pyirf.benchmarks.energy_bias_resolution`` with ``bias_function=np.nanmedian``
    and ``resolution_function=inter_quantile_distance``, used by ``ctapipe-compute-irf``).
    pyirf is not called directly: it bins the events in the energy it measures (``true_energy``
    or ``reco_energy``), while the disp bias and resolution are binned in true energy.

    Parameters
    ----------
    true, reco: array-like
        True and reconstructed values (energy, disp norm)
    energy: astropy.units.Quantity
        Energy of the events for the binning (true energy)
    bins: astropy.units.Quantity
        Energy bin edges
    min_events: int
        Minimum number of events per bin
    quantiles: tuple of 3 floats
        Lower, middle and upper quantiles (%): bias = middle, resolution = (upper - lower) / 2
    """
    lower, middle, upper = quantiles
    error = np.asarray(reco / true - 1, dtype=float)
    index = np.digitize(energy.to_value(u.TeV), bins.to_value(u.TeV)) - 1
    bias, resolution = np.full(len(bins) - 1, np.nan), np.full(len(bins) - 1, np.nan)
    for i in range(len(bins) - 1):
        values = error[(index == i) & np.isfinite(error)]
        if len(values) >= min_events:
            q_low, q_mid, q_up = np.percentile(values, [lower, middle, upper])
            bias[i], resolution[i] = q_mid, (q_up - q_low) / 2
    return bias, resolution


def plot_per_log_energy_bin(ax, values, bins=ENERGY_BINS, **kwargs):
    """Values per bin of log-spaced energy (TeV): points at the geometric bin centres, with the bin widths, log x axis"""
    edges = bins.to_value(u.TeV)
    centers = np.sqrt(edges[:-1] * edges[1:])
    ok = np.isfinite(values)
    ax.errorbar(centers[ok], values[ok], xerr=[(centers - edges[:-1])[ok], (edges[1:] - centers)[ok]], fmt="o",
                elinewidth=2, capsize=0, **kwargs)
    ax.set(xscale="log", xlim=LIMITS["energy"])

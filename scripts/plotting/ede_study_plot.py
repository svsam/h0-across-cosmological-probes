"""Continuous-output-style corner figures for the EDE exponent study."""

from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.stats import gaussian_kde

from .continuous_postprocess import COLORS, contour_levels
from ede_analysis import LABELS
from ede_study import MODELS, PARAMETERS


PLOT_PARAMETERS = ("h0", "omega_m", "rd_mpc")
PROBE_COLORS = dict(zip(("des-y3", "pantheon", "desi", "planck-lite"), COLORS))
PROBE_COLORS["planck-compressed"] = "#8A527D"
PROBE_ORDER = tuple(PROBE_COLORS)


def plot_corners(output, draws, records):
    ranges = []
    for name in PLOT_PARAMETERS:
        low = min(values[name].min() for values in draws.values())
        high = max(values[name].max() for values in draws.values())
        pad = 0.06 * (high - low)
        ranges.append((low - pad, high + pad))
    random = np.random.default_rng(9492)
    for model, (_, _, _, title) in MODELS.items():
        probes = [probe for probe in PROBE_ORDER if (probe, model) in draws]
        if not probes:
            continue
        provisional = any(not records[probe, model]["converged"] for probe in probes)
        fig, axes = corner_layout(title, probes, model, records, ranges, provisional)
        for index, probe in enumerate(probes):
            samples = draws[probe, model]
            draw_ids = (random.choice(len(samples["h0"]), size=2500, replace=False)
                        if len(samples["h0"]) > 2500 else slice(None))
            color = PROBE_COLORS[probe]
            for col, name in enumerate(PLOT_PARAMETERS):
                x = np.linspace(*ranges[col], 1800)
                vector = samples[name]
                density = gaussian_kde(vector[draw_ids])(x)
                axis = axes[col, col]
                axis.plot(x, density / density.max(), lw=1.9, color=color)
                if col == 0:
                    mean, sigma = float(np.mean(vector)), float(np.std(vector, ddof=1))
                    axis.plot(x, np.exp(-0.5 * ((x - mean) / sigma) ** 2),
                              color=color, ls="--", lw=1.4)
                    axis.axvline(mean, color=color, ls=":", lw=1)
                    axis.annotate(f"{mean:.1f} ± {sigma:.1f}", (mean, 1.08 - index * 0.11),
                                  xytext=(4, 0), textcoords="offset points", ha="left", va="top",
                                  fontsize=8, color=color,
                                  bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.7))
            for row, col in ((1, 0), (2, 0), (2, 1)):
                xy = np.vstack((samples[PLOT_PARAMETERS[col]][draw_ids],
                                samples[PLOT_PARAMETERS[row]][draw_ids]))
                draw_contours(axes[row, col], xy, color)
        fig.savefig(output / f"{model}_corner.png", dpi=175)
        plt.close(fig)


def draw_contours(axis, xy, color):
    kde = gaussian_kde(xy)
    padding = 4 * np.sqrt(np.diag(kde.covariance))
    gx, gy = [np.linspace(low, high, 118)
              for low, high in zip(xy.min(axis=1) - padding, xy.max(axis=1) + padding)]
    xx, yy = np.meshgrid(gx, gy, indexing="ij")
    density = kde(np.vstack((xx.ravel(), yy.ravel()))).reshape(xx.shape)
    outer, inner = contour_levels(density, *xy, gx, gy)
    if 0 < outer < inner < density.max():
        upper = float(density.max()) * 1.001
        axis.contourf(gx, gy, density.T, levels=[outer, upper], colors=[color], alpha=0.14)
        axis.contourf(gx, gy, density.T, levels=[inner, upper], colors=[color], alpha=0.24)
        axis.contour(gx, gy, density.T, levels=[outer, inner], colors=[color],
                     linewidths=[0.7, 1.1], alpha=0.85)


def corner_layout(title, probes, model, records, ranges, provisional):
    fig, axes = plt.subplots(3, 3, figsize=(11, 9.5), facecolor="white")
    fig.subplots_adjust(left=0.103, right=0.95, bottom=0.113, top=0.793, wspace=0.1, hspace=0.09)
    fig.text(0.103, 0.963, f"Flat {title} · separate dataset posteriors", fontsize=17,
             fontweight="bold", va="top")
    shape_note = {"lcdm": r"$f_{\rm EDE}=0$",
                  "n2": r"Effective fluid with $n=2$ and $\theta_i=2.8$",
                  "n3": r"Effective fluid with $n=3$ and $\theta_i=2.8$",
                  "ninf": r"Stiff-fluid limit with $w_{\rm osc}=1$"}[model]
    if model != "lcdm":
        shape_note += r" · Peak redshift $z_c=3500$"
    fig.text(0.103, 0.912, shape_note + r" · CAMB drag horizon $r_d$", fontsize=10, va="top")
    note = "Post-burn-in chain draws (30% discarded) · Shared axes across model figures"
    missing = [LABELS[probe] for probe in PROBE_ORDER if (probe, model) in records and probe not in probes]
    if missing:
        note = "Awaiting first audited checkpoint · " + ", ".join(missing)
    fig.text(0.103, 0.875, note, fontsize=9.5, va="top")
    handles = [Patch(facecolor=PROBE_COLORS[probe], alpha=0.65,
                     label=f"{LABELS[probe]} ({records[probe, model]['steps_per_walker']:,} steps/walker)")
               for probe in probes]
    handles += [Line2D([0], [0], color="#555", lw=1.8, label="Smoothed chain density"),
                Line2D([0], [0], color="#555", lw=1.8, ls="--", label=r"$H_0$ Gaussian summary")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.103, 0.847),
               ncol=3, frameon=False, fontsize=9)
    fig.text(0.103, 0.051, r"Diagonal: relative density · Lower triangle: 68%/95% joint KDE contours · "
             r"Dotted $H_0$ lines: chain mean", fontsize=9, color="#444")
    if provisional or missing:
        fig.text(0.103, 0.024, "Provisional comparison · Convergence pending for this model.",
                 fontsize=9, color="#8b3030")
    for row in range(3):
        for col in range(3):
            axis = axes[row, col]
            if col > row:
                axis.set_visible(False)
                continue
            axis.set_xlim(*ranges[col])
            axis.xaxis.set_major_locator(MaxNLocator(nbins=4))
            if row == col:
                axis.set_ylim(0, 1.14)
                axis.set_yticks([0, 0.5, 1] if col == 0 else [])
            else:
                axis.set_ylim(*ranges[row])
                axis.yaxis.set_major_locator(MaxNLocator(nbins=4))
            axis.tick_params(direction="in", top=True, right=True, labelsize=8,
                             labelbottom=row == 2, labelleft=col == 0)
            axis.set_axisbelow(True)
            axis.grid(alpha=0.12)
            if row == 2:
                axis.set_xlabel(PARAMETERS[PLOT_PARAMETERS[col]][2], fontsize=11)
            if col == 0:
                axis.set_ylabel(PARAMETERS[PLOT_PARAMETERS[row]][2] if row else "Relative density")
    return fig, axes

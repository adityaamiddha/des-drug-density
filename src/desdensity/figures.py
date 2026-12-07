"""Figures 2-4 (spec Section 7). Fig. 1 is a hand-drawn diagram supplied by the authors."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from . import data  # noqa: E402
from .analyses import BOUNDARIES  # noqa: E402
from .paths import FIGURES_DIR  # noqa: E402

INK = "#191919"
SECONDARY = "#666666"
GRID = "#e8e8e8"
SINGLE = "#257de0"
FAMILY_COLORS = {"small": "#257de0", "medium": "#f47230", "workhorse": "#f47230",
                 "large": "#00b894", "xl": "#f2a600"}
FAMILY_NAMES = {"small": "Small", "medium": "Medium", "workhorse": "Workhorse",
                "large": "Large", "xl": "XL"}
SHORT_TITLES = {"XIENCE": "XIENCE", "ONYX": "Onyx", "SYNERGY": "SYNERGY XD",
                "ORSIRO": "Orsiro"}
PLATFORM_TITLES = {"XIENCE": "XIENCE Sierra/Skypoint", "ONYX": "Resolute Onyx/Onyx Frontier",
                   "SYNERGY": "SYNERGY XD", "ORSIRO": "Orsiro Mission"}


def _style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 6.5, "axes.titlesize": 7,
        "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 5.5, "text.color": INK, "axes.labelcolor": INK,
        "axes.edgecolor": SECONDARY, "xtick.color": SECONDARY, "ytick.color": SECONDARY,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "lines.linewidth": 1.0, "savefig.dpi": 400, "pdf.fonttype": 42,
        "svg.hashsalt": "desdensity",
    })


def _save(fig, name: str, outdir: Path) -> list[Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    png, pdf = outdir / f"{name}.png", outdir / f"{name}.pdf"
    fig.savefig(png, dpi=400, bbox_inches="tight", metadata={"Software": None})
    fig.savefig(pdf, bbox_inches="tight", metadata={"CreationDate": None, "Producer": None})
    plt.close(fig)
    return [png, pdf]


# ---------------------------------------------------------------- Fig. 2
def fig_density(nominal: pd.DataFrame, outdir: Path = FIGURES_DIR) -> list[Path]:
    """Mean nominal density vs nominal diameter; bars show the range across catalog lengths."""
    _style()
    fig, axes = plt.subplots(2, 2, figsize=(3.5, 3.1), sharey=True)
    for ax, p in zip(axes.flat, ["XIENCE", "ONYX", "SYNERGY", "ORSIRO"]):
        sub = nominal[nominal.platform == p]
        fams = data.families(p)
        for i, f in enumerate(fams):
            s = sub[sub.design_family == f].sort_values("diameter_mm")
            c = FAMILY_COLORS[f]
            ax.vlines(s.diameter_mm, s.min_ug_cm2, s.max_ug_cm2, color=c, alpha=0.3, lw=3.0)
            ax.plot(s.diameter_mm, s.mean_ug_cm2, "-o", color=c, ms=2.6, lw=1.0)
            x0, x1 = s.diameter_mm.min(), s.diameter_mm.max()
            ax.text((x0 + x1) / 2, 119 if i % 2 == 0 else 111, FAMILY_NAMES[f],
                    ha="center", va="center", fontsize=5.3, color=c)
            if i < len(fams) - 1:
                nxt = min(data.family_diameters(p, fams[i + 1]))
                ax.axvline((x1 + nxt) / 2, color=SECONDARY, ls="--", lw=0.5)
        ax.set_title(PLATFORM_TITLES[p], loc="left", pad=3)
        ax.set_ylim(30, 125)
        lo, hi = sub.diameter_mm.min(), sub.diameter_mm.max()
        ax.set_xlim(lo - 0.2, hi + 0.2)
        ax.set_xticks(np.arange(np.ceil(lo * 2) / 2, hi + 0.01, 0.5))
    for ax in axes[1]:
        ax.set_xlabel("Nominal diameter (mm)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Density (µg/cm²)")
    fig.tight_layout(pad=0.3, w_pad=0.6, h_pad=0.8)
    return _save(fig, "fig_density", outdir)


# ---------------------------------------------------------------- Fig. 3
def fig_families(f3: pd.DataFrame, outdir: Path = FIGURES_DIR) -> list[Path]:
    """Mean density at each target diameter for every eligible family."""
    _style()
    fig = plt.figure(figsize=(3.5, 3.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[2, 5])
    layout = {"XIENCE": gs[0, 0], "ONYX": gs[0, 1], "ORSIRO": gs[1, 0], "SYNERGY": gs[1, 1]}
    for p, spec in layout.items():
        ax = fig.add_subplot(spec)
        sub = f3[f3.platform == p]
        targets = sorted(sub.target_mm.unique())
        fams = [f for f in data.families(p) if f in set(sub.family)]
        width = 0.8 / len(fams)
        for j, f in enumerate(fams):
            xs, ys = [], []
            for i, t in enumerate(targets):
                r = sub[(sub.target_mm == t) & (sub.family == f)]
                if len(r):
                    xs.append(i - 0.4 + width * (j + 0.5))
                    ys.append(float(r.mean_density_ug_cm2.iloc[0]))
            ax.bar(xs, ys, width=width * 0.92, color=FAMILY_COLORS[f], label=FAMILY_NAMES[f])
            for x, y in zip(xs, ys):
                ax.text(x, y + 1.5, f"{y:.0f}", ha="center", va="bottom", fontsize=4.6, color=INK)
        ax.set_xticks(range(len(targets)))
        ax.set_xticklabels([f"{t:.2f}" for t in targets])
        ax.set_ylim(0, 108)
        ax.grid(axis="x", visible=False)
        ax.set_title(SHORT_TITLES[p], loc="left", pad=3)
        ax.legend(loc="upper right", frameon=False, ncol=len(fams) if len(fams) > 2 else 1,
                  handlelength=0.9, columnspacing=0.6, borderaxespad=0.1)
        if p in ("XIENCE", "ORSIRO"):
            ax.set_ylabel("Density (µg/cm²)")
        if p in ("ORSIRO", "SYNERGY"):
            ax.set_xlabel("Target diameter (mm)")
    fig.tight_layout(pad=0.3, w_pad=0.6, h_pad=0.8)
    return _save(fig, "fig_families", outdir)


# ---------------------------------------------------------------- Fig. 4
def fig_mc(summary: pd.DataFrame, single_samples: np.ndarray,
           outdir: Path = FIGURES_DIR) -> list[Path]:
    """(a) simulated deficit medians and 95% envelopes; (b) minimum P; (c) single-stent dilution."""
    _style()
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.1, 2.15),
                                  gridspec_kw={"width_ratios": [1.25, 1, 1]})
    labels = [bd.label for bd in BOUNDARIES]
    y = np.arange(len(labels))[::-1]

    a.barh(y, summary.envelope_hi - summary.envelope_lo, left=summary.envelope_lo, height=0.6,
           color=SINGLE, alpha=0.25, label="95% simulated envelope")
    a.barh(y, (summary.median_max - summary.median_min).clip(lower=0.4),
           left=summary.median_min, height=0.6, color=SINGLE, label="Range of medians")
    a.axvline(0, color=SECONDARY, ls="--", lw=0.6)
    a.set_yticks(y)
    a.set_yticklabels(labels)
    a.set_xlabel("Simulated density deficit Δ (%)")
    a.grid(axis="y", visible=False)
    a.set_ylim(-0.6, len(labels) + 0.4)
    a.set_xlim(-15, 47)
    a.legend(loc="upper center", frameon=False, handlelength=1.0, ncol=2,
             borderaxespad=0.1, columnspacing=1.0)
    a.set_title("(a) Deficit across matched lengths", loc="left", pad=3)

    pmin = summary.P_min_pct.to_numpy()
    b.barh(y, pmin - 50, left=50, height=0.6, color=SINGLE)
    b.axvline(95, color=SECONDARY, ls="--", lw=0.6)
    for yi, p in zip(y, pmin):
        txt = ">99.9" if p >= 99.95 else f"{p:.1f}"
        b.text(min(p, 100) - 0.8, yi, txt, ha="right", va="center", fontsize=5.5, color="white")
    b.set_xlim(50, 100)
    b.set_ylim(-0.6, len(labels) + 0.4)
    b.set_yticks(y)
    b.set_yticklabels([])
    b.set_xlabel("Minimum P(Δ > 0) across lengths (%)")
    b.grid(axis="y", visible=False)
    b.set_title("(b) Probability S has lower density", loc="left", pad=3)

    lo, med, hi = np.percentile(single_samples, [2.5, 50, 97.5])
    c.hist(single_samples, bins=80, range=(-10, 22), color=SINGLE, alpha=0.85)
    c.axvline(med, color=INK, lw=0.8)
    for v in (lo, hi):
        c.axvline(v, color=INK, lw=0.6, ls="--")
    c.text(0.02, 0.97, f"median {med:.1f}%\n95%: {lo:.1f} to {hi:.1f}%",
           transform=c.transAxes, fontsize=5.5, va="top", ha="left",
           bbox={"fc": "white", "ec": "none", "pad": 1.0})
    c.set_xlim(-10, 22)
    c.set_xlabel("Simulated dilution, XIENCE 3.25 → 3.50 mm (%)")
    c.set_ylabel("Draws")
    c.set_title("(c) Single-stent dilution", loc="left", pad=3)
    fig.tight_layout(pad=0.3, w_pad=0.8)
    return _save(fig, "fig_mc", outdir)


CAPTIONS = {
    "fig_density": ("Fig. 2. Mean theoretical drug density at nominal diameter and length for each "
                    "nominal size. Vertical bars show the range across catalog lengths (labeled "
                    "sizes, not a statistical interval). Dashed lines separate design families."),
    "fig_families": ("Fig. 3. Mean theoretical drug density at each target diameter for every "
                     "design family that can reach it, over lengths common to all eligible families."),
    "fig_mc": ("Fig. 4. Monte Carlo analysis (N = 100,000 per length). (a) Dark bars: range of "
               "simulated medians across matched lengths; light bars: envelope of the simulated "
               "95% intervals. (b) Minimum probability that the overexpanded smaller stent has "
               "lower density. (c) Simulated dilution of a XIENCE 3.25 mm stent deployed at "
               "3.50 mm; lines mark the median and 2.5th/97.5th percentiles."),
}

"""Matplotlib figures: per-galaxy rotation curves and sample summaries."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .data import Galaxy  # noqa: E402
from .fit import FitResult, model_velocity  # noqa: E402
from .models import MODELS  # noqa: E402

INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
BARYON = "#8a8a8a"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "legend.frameon": False,
        "legend.labelcolor": INK2,
        "savefig.facecolor": "white",
    }
)


def plot_galaxy(gal: Galaxy, results: dict[str, FitResult], path: Path | None = None, best: str | None = None):
    """Rotation curve with baryonic components and every halo fit, plus residuals."""
    fig, (ax, axr) = plt.subplots(
        2, 1, figsize=(6.4, 6.0), sharex=True, gridspec_kw={"height_ratios": [3.2, 1], "hspace": 0.06}
    )
    r = gal.r
    rr = np.linspace(r.min(), r.max(), 300)

    # Baryons at the fitted Upsilon of the best model (or fixed defaults).
    ref = results[best] if best else next(iter(results.values()))
    yd, yb = ref.ups_disk, (ref.ups_bul if gal.has_bulge else 0.0)

    def comp(v, ups=1.0):
        return np.sign(v) * np.sqrt(ups) * np.abs(v)

    ax.plot(r, comp(gal.v_gas), ls=":", lw=1.4, color=BARYON, label="Gas")
    ax.plot(r, comp(gal.v_disk, yd), ls="--", lw=1.4, color=BARYON, label=f"Disk (Υ={yd:.2f})")
    if gal.has_bulge:
        ax.plot(r, comp(gal.v_bul, yb), ls="-.", lw=1.4, color=BARYON, label=f"Bulge (Υ={yb:.2f})")
    vbar = np.sqrt(np.clip(gal.v_baryon_sq(yd, yb), 0, None))
    ax.plot(r, vbar, ls="-", lw=1.4, color=BARYON, alpha=0.7, label="All baryons")

    ymax = np.max(gal.v_obs + gal.v_err)
    label_y = []
    for key, res in results.items():
        m = MODELS[key]
        vm = model_velocity(gal, m, list(res.params.values()), res.ups_disk, res.ups_bul if gal.has_bulge else 0.0, r=rr)
        lw = 2.6 if key == best else 1.8
        ax.plot(rr, vm, color=m.color, lw=lw, label=f"{m.label}  χ²ν={res.chi2_red:.2f}", zorder=3)
        label_y.append((vm[-1], m.label, m.color))
        ymax = max(ymax, vm.max())
        vm_d = model_velocity(gal, m, list(res.params.values()), res.ups_disk, res.ups_bul if gal.has_bulge else 0.0)
        axr.plot(r, gal.v_obs - vm_d, color=m.color, lw=1.4, marker="o", ms=3.0, mec="white", mew=0.6)

    ax.errorbar(
        r, gal.v_obs, yerr=gal.v_err, fmt="o", ms=4.5, color=INK, mec="white", mew=0.7,
        elinewidth=1.0, capsize=0, zorder=5, label="Observed (SPARC)",
    )

    # Direct labels at the right end of each model curve, nudged apart.
    label_y.sort()
    min_gap = 0.055 * ymax * 1.15
    placed = []
    for y, text, color in label_y:
        if placed and y - placed[-1] < min_gap:
            y = placed[-1] + min_gap
        placed.append(y)
        ax.annotate(text, xy=(rr[-1], y), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8, color=INK2,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=color, lw=1.0))

    ax.set_ylim(0, ymax * 1.15)
    ax.set_xlim(0, r.max() * 1.22)
    ax.set_ylabel("V (km/s)")
    meta = gal.meta or {}
    sub = f"{meta.get('Type', '?')}  ·  D = {gal.distance:g} Mpc  ·  i = {meta.get('Inc', '?')}°  ·  quality {meta.get('Q', '?')}"
    ax.set_title(f"{gal.name}", loc="left", fontsize=12, fontweight="bold", pad=16)
    ax.text(0, 1.02, sub, transform=ax.transAxes, fontsize=8.5, color=INK2)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=7.5, handlelength=2.2,
               columnspacing=1.2, bbox_to_anchor=(0.54, 0.0))

    axr.axhline(0, color=AXIS, lw=1)
    axr.set_ylabel("Obs − model")
    axr.set_xlabel("Radius (kpc)")
    lim = np.nanmax(np.abs(axr.get_ylim()))
    axr.set_ylim(-lim, lim)

    fig.subplots_adjust(left=0.11, right=0.97, top=0.91, bottom=0.215)
    if path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, dpi=110)
        plt.close(fig)
    return fig


def plot_cusp_core(delta_bic: np.ndarray, path: Path):
    """Histogram of BIC(NFW) - BIC(Burkert): > 0 means the cored halo is preferred."""
    fig, ax = plt.subplots(figsize=(6.4, 3.3))
    d = np.clip(delta_bic, -60, 120)
    bins = np.arange(-60, 125, 5)
    ax.hist(d, bins=bins, color="#257de0", edgecolor="white", linewidth=1.0, zorder=3)
    ax.axvline(0, color=INK, lw=1.0, zorder=4)
    for x, txt, ha in [(-6, "← NFW (cusp) preferred", "right"), (6, "Burkert (core) preferred →", "left")]:
        ax.text(x, 0.96, txt, transform=ax.get_xaxis_transform(), ha=ha, va="top", fontsize=8.5, color=INK2)
    n_core = int(np.sum(delta_bic > 6))
    n_cusp = int(np.sum(delta_bic < -6))
    ax.set_title(
        f"Cusp vs core across {len(delta_bic)} galaxies\n"
        f"Strong preference (|ΔBIC| > 6): core in {n_core}, cusp in {n_cusp}",
        loc="left", fontsize=9.5, linespacing=1.5,
    )
    ax.set_xlabel("ΔBIC = BIC(NFW) − BIC(Burkert)   (clipped to [−60, 120])")
    ax.set_ylabel("Galaxies")
    ax.grid(axis="x", visible=False)
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=120)
    plt.close(fig)

"""Homepage figure: predicted against observed life of notched specimens, one panel per notch method.

Data: ``examples/data/notched/predictions.csv`` and ``summary.csv`` (``examples/notched_evaluation.py``).
Every method is calibrated on each dataset's own plain and calibration-notch curves. Open markers:
the calibration notch (fit); filled markers: the other notches (prediction). Dashed lines: a factor
3 on life. Predictions beyond the axes are drawn on the frame.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.notched_evaluation import read_csv  # noqa: E402
from examples.style import (  # noqa: E402
    DOCS_IMG_DIR,
    INK,
    SERIES,
    apply_homepage_style,
    homepage_title,
)

METHODS = ("TCD-PM", "TCD-LM", "SED", "MWCM+TCD", "ECP-SWT", "ECP-FS")
TITLE = {
    "TCD-PM": "TCD, Point Method",
    "TCD-LM": "TCD, Line Method",
    "SED": "Averaged SED",
    "MWCM+TCD": "MWCM + TCD",
    "ECP-SWT": "ECP, SWT",
    "ECP-FS": "ECP, Fatemi-Socie",
}
NOTE = {  # method limits shown in the panel (README "Notched specimens")
    "MWCM+TCD": "EN-GJS-600: method limit (triaxial root\nat L_M/2, rho_lim = 0.96 < 1)",
    "ECP-FS": "EN-GJS-600: k_FS at its bound (3);\nFS scale open (factor 1/2)",
}
DATASETS = {  # dataset -> (label, colour, marker)
    "En3B_SusmelTaylor2007": ("En3B flat bars, axial (Susmel & Taylor 2007)", SERIES[0], "o"),
    "En3B_SusmelTaylor2008": ("En3B round bars, multiaxial (Susmel & Taylor 2008)", SERIES[1], "s"),
    "GJS600_Pedranz2023": ("EN-GJS-600 round bars (Pedranz et al. 2023)", SERIES[3], "^"),
}


def headline() -> dict[str, dict[str, dict]]:
    """n, mean and RMS of e_L and the fraction within a factor 3, per method and role (all groups)."""
    out: dict[str, dict[str, dict]] = {}
    for r in read_csv("summary.csv"):
        if r["group"] == "all":
            out.setdefault(r["method"], {})[r["role"]] = dict(
                n=int(r["n"]), rms=float(r["e_L_rms"]), mean=float(r["e_L_mean"]),
                f3=float(r["within_factor_3"]), w20=float(r["within_20pct"]),
            )  # fmt: skip
    return out


def plot_notched_methods(out_path: Path = DOCS_IMG_DIR / "notched_methods.png") -> Path:
    import matplotlib.pyplot as plt

    apply_homepage_style()
    rows = read_csv("predictions.csv")
    stats = headline()
    fig, axes = plt.subplots(3, 2, figsize=(8.6, 13.4), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.905, bottom=0.1, wspace=0.08, hspace=0.14)
    lo, hi = 1e3, 1e8
    for ax, method in zip(axes.flat, METHODS):
        x = np.array([lo, hi])
        ax.plot(x, x, color=INK["secondary"], lw=1.0)
        for f in (3.0, 1 / 3.0):
            ax.plot(x, x * f, color=INK["muted"], lw=0.9, ls="--")
        for ds, (_, colour, marker) in DATASETS.items():
            for role in ("design", "assessed"):
                sel = [
                    r for r in rows
                    if r["method"] == method and r["dataset"] == ds and r["role"] == role
                    and r["N_pred"]
                ]  # fmt: skip
                if not sel:
                    continue
                N_exp = np.array([float(r["N_exp"]) for r in sel])
                N_pred = np.clip([float(r["N_pred"]) for r in sel], lo, hi)
                ax.scatter(N_exp, N_pred, s=24, marker=marker, linewidths=1.1,
                           facecolors=colour if role == "assessed" else "white",
                           edgecolors=colour, alpha=0.85, zorder=3, clip_on=False)  # fmt: skip
        if method in NOTE:
            ax.text(
                0.97,
                0.03,
                NOTE[method],
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=8,
                color=INK["secondary"],
                zorder=5,
                bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.9),
            )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        s = stats[method]["assessed"]
        ax.set_title(TITLE[method], loc="left", fontsize=11.5, fontweight="bold",
                     color=INK["primary"])  # fmt: skip
        ax.text(0.03, 0.97,
                f"predicted (n = {s['n']}): RMS $e_L$ = {s['rms']:.2f}\n"
                f"mean {s['mean']:+.2f}, {100 * s['f3']:.0f} % within ×3",
                transform=ax.transAxes, ha="left", va="top", fontsize=9, zorder=5,
                color=INK["secondary"],
                bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.9))  # fmt: skip
    for ax in axes[-1]:
        ax.set_xlabel("observed life $N_f$ (cycles)")
    for ax in axes[:, 0]:
        ax.set_ylabel("predicted life (cycles)")
    handles = [
        plt.Line2D([], [], ls="", marker=m, color=c, markersize=6.5, label=label)
        for label, c, m in DATASETS.values()
    ]
    handles += [
        plt.Line2D([], [], ls="", marker="o", markerfacecolor="white", markeredgecolor=INK["muted"],
                   markersize=6.5, label="calibration notch (fit)"),
        plt.Line2D([], [], ls="", marker="o", color=INK["muted"], markersize=6.5,
                   label="other notches (prediction)"),
        plt.Line2D([], [], color=INK["muted"], ls="--", label="factor 3 on life"),
    ]  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    homepage_title(
        fig,
        "Notched specimens: five notch methods on our data",
        "Each method calibrated on the dataset's own plain and notch curves; linear-elastic FE "
        "of\ntools/fe_notched. TCD and SED see the axial tests only; points on the frame lie "
        "beyond it.",
    )
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    print(plot_notched_methods())
    for m, s in headline().items():
        print(m, s)

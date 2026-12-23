"""Homepage figure: predicted against observed life of notched specimens, Theory of Critical Distances.

Data: ``examples/data/notched/predictions.csv`` and ``summary.csv`` (``examples/notched_evaluation.py``).
Each panel is one method (Point and Line Method, Susmel & Taylor 2007), calibrated on each dataset's
own plain curve and sharpest-notch curve. Open markers: the calibration notch (fit); filled markers:
the other notches (prediction). Dashed lines: a factor 3 on life.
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

METHODS = ("TCD-PM", "TCD-LM")
TITLE = {"TCD-PM": "Point Method", "TCD-LM": "Line Method"}
DATASETS = {  # dataset -> (label, colour, marker)
    "En3B_SusmelTaylor2007": ("En3B flat (Susmel & Taylor 2007)", SERIES[0], "o"),
    "42CrMo4_FABEST_notched": ("42CrMo4 round (FABEST)", SERIES[1], "s"),
    "GJS600_Pedranz2023": ("EN-GJS-600 round (Pedranz 2023)", SERIES[3], "^"),
}


def headline() -> dict[str, dict[str, float]]:
    """RMS e_L and the fraction within a factor 3 of the assessed tests, per method (all groups)."""
    out = {}
    for r in read_csv("summary.csv"):
        if r["group"] == "all":
            out.setdefault(r["method"], {})[r["role"]] = dict(
                n=int(r["n"]), rms=float(r["e_L_rms"]), mean=float(r["e_L_mean"]),
                f3=float(r["within_factor_3"]), w20=float(r["within_20pct"]),
            )  # fmt: skip
    return out


def plot_notched_tcd(out_path: Path = DOCS_IMG_DIR / "notched_tcd.png") -> Path:
    import matplotlib.pyplot as plt

    apply_homepage_style()
    rows = read_csv("predictions.csv")
    stats = headline()
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 5.7), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.76, bottom=0.22, wspace=0.1)
    lo, hi = 1e3, 1e7
    for ax, method in zip(axes, METHODS):
        x = np.array([lo, hi])
        ax.plot(x, x, color=INK["secondary"], lw=1.0)
        for f in (3.0, 1 / 3.0):
            ax.plot(x, x * f, color=INK["muted"], lw=0.9, ls="--")
        for ds, (label, colour, marker) in DATASETS.items():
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
                ax.scatter(N_exp, N_pred, s=30, marker=marker, linewidths=1.2,
                           facecolors=colour if role == "assessed" else "white",
                           edgecolors=colour, alpha=0.9, zorder=3)  # fmt: skip
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        s = stats[method]["assessed"]
        ax.set_title(TITLE[method], loc="left", fontsize=11.5, fontweight="bold",
                     color=INK["primary"])  # fmt: skip
        ax.text(0.03, 0.97,
                f"predicted notches (n = {s['n']}):\nRMS $e_L$ = {s['rms']:.2f}, "
                f"{100 * s['f3']:.0f} % within ×3",
                transform=ax.transAxes, ha="left", va="top", fontsize=9.3,
                color=INK["secondary"])  # fmt: skip
        ax.set_xlabel("observed life $N_f$ (cycles)")
    axes[0].set_ylabel("predicted life (cycles)")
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
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8.8, bbox_to_anchor=(0.5, 0.0))
    s = stats[METHODS[0]]
    homepage_title(
        fig,
        "Notched specimens: Theory of Critical Distances",
        f"{s['design']['n'] + s['assessed']['n']} notched failures of 3 materials "
        f"({s['design']['n']} calibration, {s['assessed']['n']} predicted); L_M(N_f) from each\n"
        "dataset's own plain and sharpest-notch curves (Susmel & Taylor 2007), linear-elastic FE.",
    )
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    print(plot_notched_tcd())
    for m, s in headline().items():
        print(m, {k: {q: round(v, 3) if isinstance(v, float) else v for q, v in d.items()}
                  for k, d in s.items()})  # fmt: skip

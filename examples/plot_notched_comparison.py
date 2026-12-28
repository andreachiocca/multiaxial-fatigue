"""Homepage figure: the notch methods compared by their load-equivalent error on the predicted tests.

Data: ``examples/data/notched/predictions.csv`` and ``skipped.csv`` (``examples/notched_evaluation.py``).
One row per method: the RMS of ``e_L`` on the predicted (assessed) tests of all datasets (large dot),
per dataset (small markers) and, for reference, on the method's own calibration tests (open grey
marker: a fit, not a prediction). The share of predicted tests within a factor 3 on life is
written next to each row. Methods differ in the datasets they can assess (TCD and SED: axial tests
only; ECP: the EN-GJS-600 bars), so the overall values are not on identical test sets; the
per-dataset markers compare like with like.

Base material only (wrought and cast, d165): additively manufactured and welded results, calibrated
within their own route, are compared in tables or figures of their own
(``comparison_table(route_family=...)``), never pooled with base material.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.notched_evaluation import read_csv  # noqa: E402
from examples.plot_notched_methods import DATASETS, route_family_rows  # noqa: E402
from examples.style import (  # noqa: E402
    DOCS_IMG_DIR,
    INK,
    apply_homepage_style,
    homepage_title,
)

METHODS = ("TCD-PM", "TCD-LM", "SED", "MWCM+TCD", "ECP-SWT", "ECP-FS", "ECP-FIN", "ECP-CAIM")
LABEL = {
    "TCD-PM": "TCD, Point Method",
    "TCD-LM": "TCD, Line Method",
    "SED": "Averaged SED",
    "MWCM+TCD": "MWCM + TCD",
    "ECP-SWT": "ECP, SWT",
    "ECP-FS": "ECP, Fatemi-Socie",
    "ECP-FIN": "ECP, Findley*",
    "ECP-CAIM": "ECP, CAIM*",
}


def comparison_table(route_family: str = "base") -> dict[str, dict]:
    """Per method: n, RMS e_L and share within x3 of the predicted tests of one route family
    (all and per dataset), the RMS of the calibration tests, or the reason the method was not
    evaluated."""
    rows = route_family_rows(route_family)
    out: dict[str, dict] = {}
    for method in METHODS:
        sel = [r for r in rows if r["method"] == method and r["e_L"]]
        if not sel:
            why = [s["reason"] for s in read_csv("skipped.csv") if s["method"] == method]
            out[method] = dict(n=0, reason=why[0] if why else "not evaluated")
            continue

        def stats(rs):
            e = np.array([float(r["e_L"]) for r in rs])
            life = np.array([float(r["life_error_log10"]) for r in rs if r["life_error_log10"]])
            return dict(n=int(e.size), rms=float(np.sqrt(np.mean(e**2))),
                        f3=float(np.mean(np.abs(life) <= math.log10(3))))  # fmt: skip

        pred = [r for r in sel if r["role"] == "assessed"]
        cal = [r for r in sel if r["role"] == "design"]
        out[method] = dict(
            **stats(pred),
            calibration=stats(cal)["rms"] if cal else math.nan,
            datasets={ds: stats([r for r in pred if r["dataset"] == ds])
                      for ds in DATASETS if any(r["dataset"] == ds for r in pred)},
        )  # fmt: skip
    return out


def plot_notched_comparison(
    out_path: Path = DOCS_IMG_DIR / "notched_methods_comparison.png",
) -> Path:
    import matplotlib.pyplot as plt

    apply_homepage_style()
    table = comparison_table()
    order = sorted((m for m in METHODS if table[m]["n"]), key=lambda m: table[m]["rms"])
    order += [m for m in METHODS if not table[m]["n"]]
    fig, ax = plt.subplots(figsize=(9.0, 6.4))
    fig.subplots_adjust(left=0.22, right=0.7, top=0.8, bottom=0.2)
    xmax = 0.8
    for y, method in enumerate(reversed(order)):
        t = table[method]
        ax.text(-0.02, y, LABEL[method], transform=ax.get_yaxis_transform(), ha="right",
                va="center", fontsize=10.5, color=INK["primary"])  # fmt: skip
        if not t["n"]:
            import re

            ratio = re.search(r"f_-1/t_-1 = ([0-9.]+)", t["reason"])
            text = (f"not evaluated: EN-GJS-600 has Sigm1/Taum1 = {ratio.group(1)} < 1, "
                    "outside the CAIM scope" if ratio else "not evaluated")  # fmt: skip
            ax.text(0.01, y, text, va="center", fontsize=9, color=INK["muted"], style="italic")
            continue
        ax.plot([0, min(t["rms"], xmax)], [y, y], color="#d9d8d4", lw=1.2, zorder=1)
        for ds, s in t["datasets"].items():
            _, colour, marker = DATASETS[ds]
            ax.plot(min(s["rms"], xmax), y, marker, color=colour, ms=6.5, alpha=0.9, zorder=3,
                    clip_on=False)  # fmt: skip
        if not math.isnan(t["calibration"]):
            ax.plot(t["calibration"], y, "o", ms=8, markerfacecolor="white",
                    markeredgecolor=INK["muted"], markeredgewidth=1.3, zorder=2)  # fmt: skip
        ax.plot(min(t["rms"], xmax), y, "o", color=INK["primary"], ms=10, zorder=4,
                clip_on=False)  # fmt: skip
        ax.text(1.02, y, f"{t['rms']:.2f}   n = {t['n']},  {100 * t['f3']:.0f} % within ×3",
                transform=ax.get_yaxis_transform(), va="center", fontsize=9.5,
                color=INK["secondary"])  # fmt: skip
    ax.set_yticks([])
    ax.set_ylim(-0.6, len(order) - 0.4)
    ax.set_xlim(0, xmax)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("RMS of the load-equivalent error $e_L$ on the predicted tests")
    ax.text(1.02, len(order) - 0.2, "RMS   tests, share within ×3 on life",
            transform=ax.get_yaxis_transform(), fontsize=9, color=INK["muted"])  # fmt: skip
    handles = [plt.Line2D([], [], ls="", marker="o", color=INK["primary"], ms=9,
                          label="all predicted tests (base)")]  # fmt: skip
    handles += [
        plt.Line2D([], [], ls="", marker=m, color=c, ms=6.5, label=label.split(" (")[0])
        for label, c, m in DATASETS.values()
    ]
    handles += [plt.Line2D([], [], ls="", marker="o", markerfacecolor="white",
                           markeredgecolor=INK["muted"], ms=8,
                           label="own calibration tests (fit)")]  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.6, bbox_to_anchor=(0.46, 0))
    homepage_title(
        fig,
        "Notched specimens: which notch method misjudges the load least?",
        "Base materials (wrought, cast): RMS of e_L on the tests each method predicts after\n"
        "calibration on the same dataset; the methods do not all see the same tests.\n"
        "* repository extensions of the ECP.",
    )
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    print(plot_notched_comparison())
    for m, t in comparison_table().items():
        print(m, {k: v for k, v in t.items() if k != "datasets"})

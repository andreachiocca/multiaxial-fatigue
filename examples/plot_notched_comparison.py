"""Homepage figure: the notch methods compared by their load-equivalent error on the predicted tests.

Data: ``examples/data/notched/predictions.csv`` and ``skipped.csv`` (``examples/notched_evaluation.py``).
One row per method: the RMS of ``e_L`` on the predicted (assessed) tests of all datasets (large dot),
per dataset (small markers) and, for reference, on the method's own calibration tests (open grey
marker: a fit, not a prediction). The share of predicted tests within a factor 3 on life is
written next to each row. Methods differ in the datasets they can assess (TCD and SED: axial tests
only; ECP: the EN-GJS-600 bars), so the overall values are not on identical test sets; the
per-dataset markers compare like with like.

Base material only (d165), with wrought and cast material in separate panels (maintainer,
"Righe separate", d169): their statistics are never pooled. A method with no test of a route in
a panel is listed under it with the reason. Additively manufactured and welded results,
calibrated within their own route, are compared in tables or figures of their own
(``comparison_table(route_family=...)``), never pooled with base material.
"""

from __future__ import annotations

import math
import sys
import textwrap
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from multifat.imp.notched import NOTCHED_DIR, load_notched_dataset  # noqa: E402

from examples.notched_evaluation import read_csv  # noqa: E402
from examples.plot_notched_methods import (  # noqa: E402
    BASE_ROUTES,
    DATASETS,
    route_family_rows,
)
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


def _dataset_routes(name: str) -> set[str]:
    """Production routes of the specimen types of a notched dataset."""
    ds = load_notched_dataset(NOTCHED_DIR / name)
    return {ds.production_route(st) for st in ds.geometry}


def _skip_reasons(method: str, route_family: str) -> list[str]:
    """Why ``method`` has no test of the route: the skipped.csv reasons of its datasets."""
    family = "ECP" if method.startswith("ECP-") else None
    reasons = []
    for s in read_csv("skipped.csv"):
        names = {m.strip() for m in s["method"].split(",")}
        if method not in names and family not in names:
            continue
        if not any(route_family in _dataset_routes(d.strip()) for d in s["dataset"].split(",")):
            continue
        reasons.append(s["reason"])
    return list(dict.fromkeys(reasons))


def comparison_table(route_family: str = "wrought") -> dict[str, dict]:
    """Per method: n, RMS e_L and share within x3 of the predicted tests of one route family
    (all and per dataset), the RMS of the calibration tests, or the reason the method has no
    predicted test of that route (``calibration_only`` when it has calibration tests only)."""
    rows = route_family_rows(route_family)
    out: dict[str, dict] = {}
    for method in METHODS:
        sel = [r for r in rows if r["method"] == method and r["e_L"]]
        pred = [r for r in sel if r["role"] == "assessed"]
        cal = [r for r in sel if r["role"] == "design"]
        if not pred:
            why = [] if cal else _skip_reasons(method, route_family)
            out[method] = dict(
                n=0,
                calibration_only=bool(cal),
                reason="calibration tests only: none left to predict" if cal else
                "; ".join(why) or "not evaluated",
                short="; ".join(dict.fromkeys(w.split(":")[0].split(" (")[0] for w in why)),
            )  # fmt: skip
            continue

        def stats(rs):
            e = np.array([float(r["e_L"]) for r in rs])
            life = np.array([float(r["life_error_log10"]) for r in rs if r["life_error_log10"]])
            return dict(n=int(e.size), rms=float(np.sqrt(np.mean(e**2))),
                        f3=float(np.mean(np.abs(life) <= math.log10(3))))  # fmt: skip

        out[method] = dict(
            **stats(pred),
            calibration=stats(cal)["rms"] if cal else math.nan,
            datasets={ds: stats([r for r in pred if r["dataset"] == ds])
                      for ds in DATASETS if any(r["dataset"] == ds for r in pred)},
        )  # fmt: skip
    return out


ROUTE_TITLE = {
    "wrought": "Wrought: En3B flat and round bars, 42CrMo4 round bars",
    "cast": "Cast: EN-GJS-600 round bars",
}


def _panel(ax, route: str, table: dict, xmax: float) -> None:
    """One route: evaluated methods by RMS, then the others with their reason (muted text)."""
    import re

    order = sorted((m for m in METHODS if table[m]["n"]), key=lambda m: table[m]["rms"])
    order += [m for m in METHODS if not table[m]["n"]]
    for y, method in enumerate(reversed(order)):
        t = table[method]
        ax.text(-0.02, y, LABEL[method], transform=ax.get_yaxis_transform(), ha="right",
                va="center", fontsize=10.5,
                color=INK["primary"] if t["n"] else INK["muted"])  # fmt: skip
        if not t["n"]:
            ratio = re.search(r"f_-1/t_-1 = ([0-9.]+)", t["reason"])
            text = (f"not evaluated: EN-GJS-600 has Sigm1/Taum1 = {ratio.group(1)} < 1, "
                    "outside the CAIM scope" if ratio else
                    t["reason"] if t.get("calibration_only") else
                    f"not evaluated: {t['short'] or t['reason']}")  # fmt: skip
            text = textwrap.fill(text, 100)  # long reasons on two lines, inside the figure
            ax.text(0.01, y, text, va="center", fontsize=8.6, color=INK["muted"], style="italic")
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
    ax.set_title(ROUTE_TITLE[route], loc="left", fontsize=11.5, fontweight="bold",
                 color=INK["primary"], pad=18)  # fmt: skip
    ax.text(1.02, len(order) - 0.2, "RMS   tests, share within ×3 on life",
            transform=ax.get_yaxis_transform(), fontsize=9, color=INK["muted"])  # fmt: skip


def plot_notched_comparison(
    out_path: Path = DOCS_IMG_DIR / "notched_methods_comparison.png",
) -> Path:
    import matplotlib.pyplot as plt

    apply_homepage_style()
    tables = {route: comparison_table(route) for route in BASE_ROUTES}
    fig, axes = plt.subplots(2, 1, figsize=(9.0, 10.4), sharex=True)
    fig.subplots_adjust(left=0.22, right=0.7, top=0.85, bottom=0.13, hspace=0.22)
    xmax = 0.8
    for ax, route in zip(axes, BASE_ROUTES):
        _panel(ax, route, tables[route], xmax)
    axes[-1].set_xlabel("RMS of the load-equivalent error $e_L$ on the predicted tests")
    handles = [plt.Line2D([], [], ls="", marker="o", color=INK["primary"], ms=9,
                          label="all predicted tests of the panel's route")]  # fmt: skip
    handles += [
        plt.Line2D([], [], ls="", marker=m, color=c, ms=6.5, label=label.split(" (")[0])
        for label, c, m in DATASETS.values()
    ]
    handles += [plt.Line2D([], [], ls="", marker="o", markerfacecolor="white",
                           markeredgecolor=INK["muted"], ms=8,
                           label="own calibration tests (fit)")]  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8.6, bbox_to_anchor=(0.46, 0))
    homepage_title(
        fig,
        "Notched specimens: which notch method misjudges the load least?",
        "Base materials, wrought and cast in separate panels (never pooled): RMS of e_L on the\n"
        "tests each method predicts after calibration on the same dataset; the methods do not\n"
        "all see the same tests. * repository extensions of the ECP.",
    )
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    print(plot_notched_comparison())
    for route in BASE_ROUTES:
        for m, t in comparison_table(route).items():
            print(route, m, {k: v for k, v in t.items() if k != "datasets"})

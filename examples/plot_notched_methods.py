"""Homepage figure: predicted against observed life of notched specimens, one panel per notch method.

Data: ``examples/data/notched/predictions.csv`` and ``summary.csv`` (``examples/notched_evaluation.py``).
Every method is calibrated on each dataset's own plain and calibration-notch curves. Open markers:
the calibration notch (fit); filled markers: the other notches (prediction). Dashed lines: a factor
3 on life. Predictions beyond the axes are drawn on the frame.

One figure shows base material (d165) and keeps its two routes apart (maintainer, "Righe
separate", d169): every dataset is its own labelled series with its route, and the statistics in
each panel are given for wrought and for cast material separately, never pooled. Additively
manufactured and welded results, calibrated within their own route, get figures of their own and
are never drawn with base material: ``plot_notched_methods_additive`` draws the additive groups
(AM 316L, L-PBF, Wang et al. 2021) in ``docs/images/notched_methods_additive.png``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.notched_evaluation import ROUTE_FAMILY_LABEL, read_csv, row_route_family  # noqa: E402
from examples.style import (  # noqa: E402
    DOCS_IMG_DIR,
    INK,
    SERIES,
    apply_homepage_style,
    homepage_title,
)

#: panels: (title, methods). The ECP criteria share the GJS data, so they are told apart by
#: colour and marker in their panels.
PANELS = (
    ("TCD, Point Method", ("TCD-PM",)),
    ("TCD, Line Method", ("TCD-LM",)),
    ("Averaged SED", ("SED",)),
    ("MWCM + TCD", ("MWCM+TCD",)),
    ("ECP: SWT and Findley", ("ECP-SWT", "ECP-FIN")),
    ("ECP: Fatemi-Socie", ("ECP-FS",)),
)
METHODS = tuple(m for _, ms in PANELS for m in ms)
LABEL = {"ECP-SWT": "SWT", "ECP-FIN": "Findley", "ECP-FS": "FS"}
ECP_STYLE = {"ECP-SWT": (SERIES[3], "^"), "ECP-FIN": (SERIES[1], "D"), "ECP-FS": (SERIES[3], "^")}
NOTE = {  # method limits shown in the panel (README "Notched specimens")
    "MWCM+TCD": "EN-GJS-600: method limit (triaxial root\nat L_M/2, rho_lim < 1)",
    "ECP-FS": "(k_FS, r_c) from (c), (f) axial and (d)\ntorsion; FS scale open (factor 1/2)",
    "ECP-FIN": "Findley: repository extension,\n(k_FI, r_c) with (d) torsion",
}
#: base-material routes of the homepage figures, always reported apart (d169)
BASE_ROUTES = ("wrought", "cast")
DATASETS = {  # dataset -> (label, colour, marker)
    "En3B_SusmelTaylor2007": ("wrought En3B flat bars, axial (Susmel & Taylor 2007)", SERIES[0],
                              "o"),
    "En3B_SusmelTaylor2008": ("wrought En3B round bars, multiaxial (Susmel & Taylor 2008)",
                              SERIES[1], "s"),
    "42CrMo4_FABEST_notched": ("wrought 42CrMo4 round bars, axial (FABEST)", SERIES[2], "D"),
    "GJS600_Pedranz2023": ("cast EN-GJS-600 round bars (Pedranz et al. 2023)", SERIES[3], "^"),
}  # fmt: skip


#: additive figure: specimen type -> (label, colour, marker), AM 316L (Wang et al. 2021, d174)
ADDITIVE_TYPES = {
    "sharp_r0.07": ("V notch r = 0.07 mm", SERIES[0], "o"),
    "intermediate_r2": ("U notch r = 2 mm", SERIES[1], "s"),
    "blunt_r5": ("groove r = 5 mm", SERIES[2], "D"),
}
ADDITIVE_PANELS = PANELS[:4]  # TCD-PM, TCD-LM, SED, MWCM + TCD (ECP: one axial notch, skipped)


def route_family_rows(route_family: str = "wrought") -> list[dict]:
    """Prediction rows of one route family (wrought, cast, additive or welded); never pooled."""
    rows = read_csv("predictions.csv")
    sel = [r for r in rows if row_route_family(r) == route_family]
    unknown = {r["dataset"] for r in sel} - set(DATASETS)
    if route_family in BASE_ROUTES and unknown:
        raise KeyError(f"base-material datasets without a label in DATASETS: {sorted(unknown)}")
    return sel


def headline(route_family: str = "wrought") -> dict[str, dict[str, dict]]:
    """n, mean and RMS of e_L and the fraction within a factor 3, per method and role, over the
    groups of one route family (rows ``all wrought``, ``all cast``, ``all additive``,
    ``all welded`` of ``summary.csv``)."""
    out: dict[str, dict[str, dict]] = {}
    for r in read_csv("summary.csv"):
        if r["group"] == ROUTE_FAMILY_LABEL[route_family]:
            out.setdefault(r["method"], {})[r["role"]] = dict(
                n=int(r["n"]), rms=float(r["e_L_rms"]), mean=float(r["e_L_mean"]),
                f3=float(r["within_factor_3"]), w20=float(r["within_20pct"]),
            )  # fmt: skip
    return out


def plot_notched_methods(out_path: Path = DOCS_IMG_DIR / "notched_methods.png") -> Path:
    import matplotlib.pyplot as plt

    apply_homepage_style()
    rows = [r for route in BASE_ROUTES for r in route_family_rows(route)]
    stats = {route: headline(route) for route in BASE_ROUTES}
    fig, axes = plt.subplots(3, 2, figsize=(8.6, 13.8), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.88, bottom=0.115, wspace=0.08, hspace=0.14)
    lo, hi = 1e3, 1e8
    for ax, (title, methods) in zip(axes.flat, PANELS):
        x = np.array([lo, hi])
        ax.plot(x, x, color=INK["secondary"], lw=1.0)
        for f in (3.0, 1 / 3.0):
            ax.plot(x, x * f, color=INK["muted"], lw=0.9, ls="--")
        for method in methods:
            for ds, (_, colour, marker) in DATASETS.items():
                if len(methods) > 1:
                    colour, marker = ECP_STYLE[method]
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
        notes = [NOTE[m] for m in methods if m in NOTE]
        if notes:
            ax.text(0.97, 0.03, "\n".join(notes), transform=ax.transAxes, ha="right",
                    va="bottom", fontsize=8, color=INK["secondary"], zorder=5,
                    bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.9))  # fmt: skip
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_title(title, loc="left", fontsize=11.5, fontweight="bold", color=INK["primary"])
        lines = []
        for method in methods:
            head = f"{LABEL[method]}, " if len(methods) > 1 else ""
            for route in BASE_ROUTES:  # wrought and cast never pooled (d169)
                roles = stats[route].get(method, {})
                st = roles.get("assessed")
                if st:
                    lines.append(f"{head}{route}, predicted (n = {st['n']}): "
                                 f"RMS $e_L$ = {st['rms']:.2f}")  # fmt: skip
                    lines.append(f"    mean {st['mean']:+.2f}, {100 * st['f3']:.0f} % within ×3")
                elif roles:
                    lines.append(f"{head}{route}: calibration tests only")
        ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, ha="left", va="top",
                fontsize=8.6, zorder=5, color=INK["secondary"],
                bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.9))  # fmt: skip
        if len(methods) > 1:
            ax.legend(handles=[plt.Line2D([], [], ls="", marker=ECP_STYLE[m][1],
                                          color=ECP_STYLE[m][0], markersize=6, label=LABEL[m])
                               for m in methods], loc="center right", fontsize=8.5)  # fmt: skip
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
        "Base materials; wrought and cast reported apart, never pooled. Each method calibrated on\n"
        "the dataset's own tests (EN-GJS-600: notched only); linear-elastic FE of tools/fe_notched.\n"
        "TCD and SED see the axial tests only, ECP the EN-GJS-600 bars; frame points lie beyond it.",
    )
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


def plot_notched_methods_additive(
    out_path: Path = DOCS_IMG_DIR / "notched_methods_additive.png",
) -> Path:
    """Predicted against observed life of the additive groups only (never with base material)."""
    import matplotlib.pyplot as plt

    apply_homepage_style()
    rows = route_family_rows("additive")
    unknown = {r["specimen_type"] for r in rows} - set(ADDITIVE_TYPES)
    if unknown:
        raise KeyError(f"additive specimen types without a label: {sorted(unknown)}")
    stats = headline("additive")
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 9.6), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.83, bottom=0.15, wspace=0.08, hspace=0.14)
    lo, hi = 1e3, 1e8
    for ax, (title, methods) in zip(axes.flat, ADDITIVE_PANELS):
        x = np.array([lo, hi])
        ax.plot(x, x, color=INK["secondary"], lw=1.0)
        for f in (3.0, 1 / 3.0):
            ax.plot(x, x * f, color=INK["muted"], lw=0.9, ls="--")
        for st, (_, colour, marker) in ADDITIVE_TYPES.items():
            for role in ("design", "assessed"):
                sel = [
                    r for r in rows
                    if r["method"] in methods and r["specimen_type"] == st and r["role"] == role
                    and r["N_pred"]
                ]  # fmt: skip
                if not sel:
                    continue
                N_exp = np.array([float(r["N_exp"]) for r in sel])
                N_pred = np.clip([float(r["N_pred"]) for r in sel], lo, hi)
                ax.scatter(N_exp, N_pred, s=24, marker=marker, linewidths=1.1,
                           facecolors=colour if role == "assessed" else "white",
                           edgecolors=colour, alpha=0.85, zorder=6, clip_on=False)  # fmt: skip
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_title(title, loc="left", fontsize=11.5, fontweight="bold", color=INK["primary"])
        lines = []
        for method in methods:
            roles = stats.get(method, {})
            for role, label in (("assessed", "predicted"), ("design", "calibration")):
                st = roles.get(role)
                if st:
                    lines.append(f"additive, {label} (n = {st['n']}): RMS $e_L$ = {st['rms']:.2f}")
                    lines.append(f"    mean {st['mean']:+.2f}, {100 * st['f3']:.0f} % within ×3")
            if roles and "assessed" not in roles:
                lines.append("no other axial notch to predict")
        # predicted panels: the statistics at the lower right (points drawn above the box)
        where = (
            (0.97, 0.03, "right", "bottom")
            if any("assessed" in stats.get(m, {}) for m in methods)
            else (0.03, 0.97, "left", "top")
        )
        ax.text(where[0], where[1], "\n".join(lines), transform=ax.transAxes, ha=where[2],
                va=where[3], fontsize=8.6, zorder=5, color=INK["secondary"],
                bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.9))  # fmt: skip
    for ax in axes[-1]:
        ax.set_xlabel("observed life $N_f$ (cycles)")
    for ax in axes[:, 0]:
        ax.set_ylabel("predicted life (cycles)")
    handles = [
        plt.Line2D([], [], ls="", marker=m, color=c, markersize=6.5, label=label)
        for label, c, m in ADDITIVE_TYPES.values()
    ]
    handles += [
        plt.Line2D([], [], ls="", marker="o", markerfacecolor="white", markeredgecolor=INK["muted"],
                   markersize=6.5, label="calibration notch, axial (fit)"),
        plt.Line2D([], [], ls="", marker="o", color=INK["muted"], markersize=6.5,
                   label="tension-torsion, R = -1 and 0 (prediction)"),
        plt.Line2D([], [], color=INK["muted"], ls="--", label="factor 3 on life"),
    ]  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    homepage_title(
        fig,
        "Notched specimens, additive: AISI 316L L-PBF",
        "Additively manufactured round bars (Wang et al. 2021), calibrated on their own plain and\n"
        "V-notch tests, never pooled with base material. TCD and SED see the axial V notch only;\n"
        "ECP is not evaluated (one axial notch geometry). Frame points lie beyond it.",
    )
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    print(plot_notched_methods())
    print(plot_notched_methods_additive())
    for route in BASE_ROUTES:
        for m, s in headline(route).items():
            print(route, m, s)

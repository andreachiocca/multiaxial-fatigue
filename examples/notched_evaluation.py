"""Evaluate the notch methods on the notched datasets of ``Experimental_Data/notched``.

For every notched test with an accepted FE geometry, the script predicts the life with each notch
method on ``main`` that is in scope for the test. Every method is calibrated on the same dataset
(a user can recalibrate everything on their own data by adding a dataset and a group). It writes:

- ``examples/data/notched/predictions.csv``: one row per test and method (role, N_exp, N_pred,
  load-equivalent error e_L, life error);
- ``examples/data/notched/summary.csv``: per method, group and role: n, mean, SD and RMS of e_L,
  the fraction within +-20 % of the load and within a factor 3 of the life;
- ``examples/data/notched/calibration.csv``: the curves and constants of every method and group;
- ``examples/data/notched/skipped.csv``: every method, dataset and series not evaluated, and why.

Calibration data (shared by the methods of one group):

- plain curve: the plain failures of the same dataset (for FABEST: every solid plain batch turned
  at VSB and tested at R = -1 at CTU, the laboratory of the axial notched curves), fitted as
  ``N = N_A (sigma_A / S)^k`` (least squares of log N on log S, run-outs and tests of unclear
  status excluded). Several candidate plain curves are pooled only when an F-test of one common
  line against separate lines does not reject at 5 %; otherwise the curve whose removal raises
  the p-value most is dropped and the test repeated. If no compatible pool of at least one curve
  remains among candidates that disagree, the group is skipped (no forced choice). Where a paper
  prints no plain per-test values its published curve is used (``plain_curve = published``);
- calibration notch: the sharpest notch of the group, fitted the same way;
- calibration lives ``N_1 = 1e4`` and ``N_2 = min(2e6, longest failure life of each fitted
  curve)``: Susmel & Taylor (2007) use 1e4 and 2e6, the knee of their En3B data; on data whose
  failures end earlier (FABEST, knee and run-outs between 4e5 and 1e7) a Basquin line
  extrapolated to 2e6 falls below the run-out levels, so the calibration stays inside the data.

Methods:

- **TCD** (``multifat.notch.tcd``, Susmel & Taylor 2007), Point and Line Methods with
  ``L_M(N_f) = A N_f^B`` from the PM argument on the plain and calibration-notch curves at
  ``N_1`` and ``N_2`` (strategy 2); mode I only, any R with curves at that R.
- **SED** (``multifat.notch.sed``, Lazzarin & Berto 2005, Berto et al. 2011): ``W_bar`` over the
  exact control volume from the nodal FE stresses (``tests/data/notch/sed_nodes_evaluation.csv``).
  ``R_0`` is calibrated so that the calibration notch at its amplitude of ``N_2`` carries the
  plain energy at ``N_2`` (``W_bar = sigma_A^2 / 2E``), the condition behind Eq. (15a) of Berto et
  al. (2011) written for a notch of finite radius, as in the inverse search of Pedranz et al.
  (2023). The fatigue curve ``c_W Delta W_bar = W_A (N_A / N)^(1/k_W)`` is fitted on the design
  failures (plain per-test failures where printed, and the calibration notch). ``c_W`` is defined
  for R = 0 and -1 only (BLY p. 938); axial loading only (one ``R_0``).
- **MWCM + TCD** (``multifat.notch.mwcm_tcd``, Susmel & Taylor 2008): constants from the plain
  axial and torsional curves of the dataset at ``N_A`` (``m`` from the plain R = 0 curve by Eq. 10
  where printed, otherwise 1, the paper's choice when no such limit is available), ``L_M`` from
  the plain and calibration-notch axial curves (``calibrate_length_curve``, lives ``1e4`` and
  ``N_A``), tensor histories from the unit load cases along the bisector, default plane rule.

Error measures, as on the homepage ranking (``multifat.eval.load_error``): ``e_L = ln(1/s*)``,
with ``s*`` the load factor at which the method predicts the observed life; ``e_L > 0`` is
conservative. All three are closed form at fixed ``N_exp`` (the critical distance or the curve
point is fixed by ``N_exp``, the local quantities scale with the load): TCD
``e_L = ln(sigma_eff / S_plain(N_exp))`` (Susmel & Taylor 2007, Eq. 18, at the observed life);
SED ``e_L = ln(W_bar / W_curve(N_exp)) / 2``; MWCM + TCD ``e_L = ln(N_exp / N_12) / k_tau`` with
``N_12`` the Eq. (12) life at ``L_M(N_exp)/2``; ECP: ``ECP(s) = a s + c s^2`` at the selected
centre and plane (exact for SWT, ``c`` only, and FS, both), from the factors at ``s = 1`` and 2,
solved for ``ECP(s*) = A N_exp^b``. The life error ``log10(N_pred / N_exp)`` is
reported next to it. Role ``design``: the calibration-notch tests (their errors measure the fit);
``assessed``: every other notched failure (prediction).

- **ECP** (``multifat.notch.ecp``, Chiocca & Frendo 2024, Chiocca et al. 2025), on the 2D
  axisymmetric models (``tests/data/notch/ecp_axi_elements.csv``, mesh level 1, uniform 0.02 mm
  around the root): FS, SWT and Findley (repository extension) on the tensors averaged over the
  circle of radius ``r_c`` in the meridional plane, element areas as weights (FFEMS 2026, p. 3);
  the critical centre by the iterative search of the 2025 paper (Eqs. 12-13) over the element
  centroids within ``ECP_CANDIDATES`` of the root, screened on the 522-plane grid. Calibration on
  the axial R = -1 failures of two notch geometries (the papers' calibration sets): SWT
  ``r_c* = arg min S(r_c)``; FS and Findley ``(k*, r_c*) = arg min S(k, r_c)`` jointly on the
  grids ``ECP_RC_GRID`` x ``ECP_CONSTANT_GRID`` (``ecp.calibrate_radius_and_constant``; no
  plain-specimen bound; the surface is written to ``ecp_scatter_surface.csv`` and its edges are
  flagged). The surface uses the 522-plane grid, the centre of each calibration series at its
  median amplitude and the exact polynomial dependence of the factor on the amplitude; the
  design curve and the predictions use the refined plane search at the optimum. ``Sy`` from the
  dataset summary. The repository FS scale (engineering shear strain) may be twice the authors'
  (open, ECP guide): ``A`` changes, ``r_c*`` and the lives do not. The authors' calibration
  polynomials (``tests/data/ecp/``) are never used here.

Not evaluated (reasons in ``skipped.csv``): the Braun specimens (Kt basis unknown) and the series
listed in ``SKIPPED``.

Usage::

    uv run python examples/notched_evaluation.py           # write examples/data/notched/
    uv run python examples/notched_evaluation.py --check   # fail if the committed files differ
"""

from __future__ import annotations

import argparse
import csv
import io
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import optimize, stats

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from multifat.imp.notched import NOTCHED_DIR, load_notched_dataset  # noqa: E402
from multifat.notch import mwcm_tcd as mt  # noqa: E402
from multifat.notch import sed, tcd  # noqa: E402

OUT_DIR = REPO_ROOT / "examples" / "data" / "notched"
NOTCH_DATA = REPO_ROOT / "tests" / "data" / "notch"
FLAT_PROFILES = NOTCH_DATA / "en3b07_bisector.csv"
TENSOR_PROFILES = (
    NOTCH_DATA / "en3b08_bisector_tensors.csv",
    NOTCH_DATA / "notched_bar_bisector_tensors.csv",
)
SED_NODES = NOTCH_DATA / "sed_nodes_evaluation.csv"
ECP_ELEMENTS = NOTCH_DATA / "ecp_axi_elements.csv"
ECP_CANDIDATES = 0.2  # mm: critical-centre candidates (centroids within this distance of the root)
ECP_RC_GRID = tuple(round(0.04 + 0.02 * i, 2) for i in range(14))  # 0.04 ... 0.30 mm
ECP_MIN_COUNT = 5
#: grids of the constants calibrated with r_c (no plain-specimen bound): FS k_FS, Findley k_FI
ECP_CONSTANT_GRID = {
    "FS": tuple(float(i) for i in range(21)),  # 0 ... 20
    "FIN": tuple(round(0.05 * i, 2) for i in range(21)),  # 0 ... 1
}
FE_CASES = REPO_ROOT / "tools" / "fe_notched" / "cases.csv"
N_1, N_A = 1e4, 2e6
LIFE_BOUNDS = (1e2, 1e9)
ALPHA = 0.05  # significance of the plain-curve compatibility test


@dataclass(frozen=True)
class Group:
    """One calibration group: a dataset at one load ratio (and production lot)."""

    name: str
    dataset: str
    R: float
    plain: tuple[tuple[str, str], ...]  # candidate plain curves: (specimen type, source) pairs
    calibration: str  # specimen type of the calibration notch
    assessed: tuple[str, ...]
    case: dict[str, str]  # specimen type -> FE case (profiles, SED nodes)
    methods: tuple[str, ...] = ("TCD", "SED")
    sed_types: tuple[str, ...] = ()  # specimen types with SED nodes (calibration first)
    plain_published: bool = False


@dataclass(frozen=True)
class MWCMGroup:
    """One MWCM + TCD group: plain axial and torsion curves, calibration notch, assessed series."""

    name: str
    dataset: str
    calibration: str
    assessed: tuple[str, ...]
    case: dict[str, str]
    published: bool = False  # constants from the paper's curves (curves.csv)
    plain_axial: str = ""
    plain_torsion: str = ""
    N_ref: float = 2e6
    notes: dict = field(default_factory=dict)


#: Plain FABEST candidates: every solid plain bar turned at VSB and tested axially at R = -1 at
#: CTU (the laboratory of the axial notched curves; one heat for the whole database). Pooled
#: only as far as the F-test accepts a common line (``select_plain``).
FABEST_CTU_PLAIN = (
    ("plain_v01_d4", "sheet FAB014"), ("plain_v01_d4", "sheet FAB001"),
    ("plain_v04_d8", "sheet FAB004"),
    *(("plain_v03C_d8", f"sheet FAB0{i}") for i in (25, 26, 27, 28, 29, 35, 36, 37)),
    ("plain_v03D_d8", "sheet FAB038"),
)  # fmt: skip

GROUPS = (
    Group("En3B 2007, R = -1", "En3B_SusmelTaylor2007", -1.0, (), "V_notch",
          ("U_notch", "hole_8", "hole_3.5"),
          {"V_notch": "EN3B07_V", "U_notch": "EN3B07_U", "hole_8": "EN3B07_H80",
           "hole_3.5": "EN3B07_H35"}, sed_types=("V_notch", "U_notch"), plain_published=True),
    Group("En3B 2007, R = 0.1", "En3B_SusmelTaylor2007", 0.1, (), "V_notch",
          ("U_notch", "hole_8", "hole_3.5"),
          {"V_notch": "EN3B07_V", "U_notch": "EN3B07_U", "hole_8": "EN3B07_H80",
           "hole_3.5": "EN3B07_H35"}, methods=("TCD",), plain_published=True),
    Group("42CrMo4 FABEST, May 2021 lot", "42CrMo4_FABEST_notched", -1.0,
          FABEST_CTU_PLAIN, "V_r0.5_D20",
          ("V_r2_D20",), {"V_r0.5_D20": "FAB051_V05", "V_r2_D20": "FAB052_V20"},
          sed_types=("V_r0.5_D20", "V_r2_D20")),
    Group("42CrMo4 FABEST, Nov 2021 lot", "42CrMo4_FABEST_notched", -1.0,
          FABEST_CTU_PLAIN, "V_r0.375_D12",
          ("V_r1.2_D12",), {"V_r0.375_D12": "FAB055_V0375", "V_r1.2_D12": "FAB056_V12"},
          sed_types=("V_r0.375_D12", "V_r1.2_D12")),
    Group("EN-GJS-600, R = -1", "GJS600_Pedranz2023", -1.0, (("plain_a", ""),), "sharp_c",
          ("blunt_f",), {"sharp_c": "GJS_C_SHARP_AX", "blunt_f": "GJS_F_BLUNT_AX"},
          sed_types=("sharp_c", "blunt_f")),
)  # fmt: skip

MWCM_GROUPS = (
    MWCMGroup("En3B 2008", "En3B_SusmelTaylor2008", "sharp_r0.2",
              ("sharp_r0.2", "intermediate_r1.25", "blunt_r4"),
              {"sharp_r0.2": "EN3B08_R020", "intermediate_r1.25": "EN3B08_R125",
               "blunt_r4": "EN3B08_R400"}, published=True, N_ref=1e6),
    MWCMGroup("EN-GJS-600", "GJS600_Pedranz2023", "sharp_c",
              ("sharp_c", "blunt_f", "sharp_d", "blunt_g", "sharp_e", "sharp90_i"),
              {"sharp_c": "GJS_C_SHARP_AX", "blunt_f": "GJS_F_BLUNT_AX",
               "sharp_d": "GJS_D_SHARP_TOR", "blunt_g": "GJS_G_BLUNT_TOR",
               "sharp_e": "GJS_E_SHARP_COMB", "sharp90_i": "GJS_I_90_AX_AXI"},
              plain_axial="plain_a", plain_torsion="plain_b"),
)  # fmt: skip

#: Series not evaluated, with the reason ("all" = every notch method or every series).
SKIPPED = (
    ("TCD, SED", "En3B_SusmelTaylor2008", "all", "multiaxial and torsion tests only: outside the "
     "mode I scope of the implemented TCD and SED (MWCM + TCD evaluates them)"),
    ("all", "42CrMo4_FABEST_notched", "hole_d2_D12, hole_d2_D12_tor", "transverse hole in a "
     "round bar: no notch bisector, and the hot spot on the bore moves with the load type "
     "(axial, torsion); the general alternative is the focus path (stress along the normal to "
     "the surface from the hot spot of each load case, Taylor 2007 book), not implemented"),
    ("TCD, SED", "42CrMo4_FABEST_notched", "V_r0.5_D20_tor", "torsion: outside the mode I scope"),
    ("MWCM+TCD", "42CrMo4_FABEST_notched", "all", "no plain torsion curve of the lots of the "
     "axial notched curves (the only one, FAB017, is a tube of the February 2022 lot, which has "
     "no plain axial curve)"),
    ("MWCM+TCD", "En3B_SusmelTaylor2007", "all", "no torsion data (flat bars, uniaxial only)"),
    ("all", "GJS600_Pedranz2023", "blunt_h", "no FE case (bar dimensions of Fig. 1h not "
     "transcribed)"),
    ("TCD, SED", "GJS600_Pedranz2023", "blunt_f (R = 0.5), sharp90_i (R = 0.1), sharp_d, blunt_g",
     "no plain and calibration-notch curves at R = 0.5 or 0.1 (TCD), c_W undefined at R = 0.5 "
     "and 0.1 (SED); torsion outside the mode I scope"),
    ("SED", "En3B_SusmelTaylor2007", "R = 0.1; hole_8, hole_3.5", "c_W is given for R = 0 and "
     "-1 only (Berto et al. 2011, p. 938); the node extraction covers edge notches, not central "
     "holes"),
    ("all", "AISI316L_Braun2024", "U_notch, V_notch", "FE Kt (net) 2.36 and 7.53 against 1.87 "
     "and 5.75 published (+26 %, +31 %); the paper (p. 3) says only 'determined by finite "
     "element simulations', with no basis or reference: unresolvable from the literature"),
    ("ECP", "En3B_SusmelTaylor2007, 42CrMo4_FABEST_notched", "all", "3D meshes only: they do "
     "not resolve the control sphere (1 node within r_c = 0.2 mm at the En3B 8 mm hole, V notch "
     "2.1x the published unit factors, tests/methods/test_ecp.py); no 2D axisymmetric case"),
    ("ECP", "En3B_SusmelTaylor2008", "all", "no axial notched per-test data to calibrate r_c on "
     "two notch geometries (Tables 1-3 hold multiaxial and torsion tests only); the ECP authors "
     "calibrated on the 2007 flat bars, whose 3D FE does not resolve the sphere"),
    ("ECP", "GJS600_Pedranz2023", "plain_a, plain_b", "plain specimens: not used by the ECP (constants from the notched calibration sets)"),
)  # fmt: skip


# ----------------------------------------------------------------------------------- inputs


def _rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def fe_cases() -> dict[str, dict]:
    """Rows of ``tools/fe_notched/cases.csv`` by case name."""
    return {r["case"]: r for r in _rows(FE_CASES)}


def load_tensor_profiles() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Bisector tensors of the round bars: case -> (r, unit tensors (n, 2, 3, 3))."""
    out = {}
    for path in TENSOR_PROFILES:
        rows = _rows(path)
        for case in dict.fromkeys(r["case"] for r in rows):
            steps = []
            for step in ("1", "2"):
                sel = [x for x in rows if x["case"] == case and x["step"] == step]
                steps.append(np.array([[[float(x["S_xx"]), float(x["S_xy"]), float(x["S_xz"])],
                                        [float(x["S_xy"]), float(x["S_yy"]), float(x["S_yz"])],
                                        [float(x["S_xz"]), float(x["S_yz"]), float(x["S_zz"])]]
                                       for x in sel]))  # fmt: skip
                r = np.array([float(x["r"]) for x in sel])
            out[case] = (r, np.stack(steps, axis=1))
    return out


def load_profiles() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """sigma_1 profiles per unit nominal stress: flat bars (gross) and round bars (net, axial)."""
    out: dict[str, list] = {}
    for row in _rows(FLAT_PROFILES):
        out.setdefault(row["case"], []).append((float(row["r"]), float(row["sigma_1"])))
    prof = {c: (np.array([r for r, _ in v]), np.array([s for _, s in v])) for c, v in out.items()}
    for case, (r, U) in load_tensor_profiles().items():
        prof[case] = (r, np.linalg.eigvalsh(U[:, 0])[:, -1])
    return prof


def load_sed_nodes() -> dict[str, dict[str, np.ndarray]]:
    """SED nodes of step 1 (axial) per case."""
    out: dict[str, list] = {}
    for r in _rows(SED_NODES):
        if r["step"] == "1":
            out.setdefault(r["case"], []).append(r)
    keys = ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")
    return {
        case: dict(
            s=np.array([float(x["s"]) for x in v]), t=np.array([float(x["t"]) for x in v]),
            w=np.array([float(x["w"]) if x["w"] else np.nan for x in v]),
            S=np.array([[float(x[k]) for k in keys] for x in v]),
        )
        for case, v in out.items()
    }  # fmt: skip


# ------------------------------------------------------------------------------ curve fits


def fit_basquin(S, N, N_ref: float = N_A) -> tuple[float, float]:
    """Return ``(sigma_A, k)`` of ``N = N_ref (sigma_A / S)^k``, least squares of log N on log S."""
    x, y = np.log10(np.asarray(S, float)), np.log10(np.asarray(N, float))
    b, a = np.polyfit(x, y, 1)
    if not b < 0:
        raise ValueError("the fitted curve does not decrease")
    return float(10 ** ((math.log10(N_ref) - a) / b)), float(-b)


def common_line_test(curves: dict[str, list]) -> float:
    """p-value of the F-test of one line (log N on log S) against one line per curve."""
    X, Y, G = [], [], []
    for i, pts in enumerate(curves.values()):
        X += [math.log10(t.sigma_a or t.tau_a) for t in pts]
        Y += [math.log10(t.N_f) for t in pts]
        G += [i] * len(pts)
    X, Y, G = np.array(X), np.array(Y), np.array(G)
    b, a = np.polyfit(X, Y, 1)
    rss0 = float(np.sum((Y - a - b * X) ** 2))
    rss1 = 0.0
    for i in set(G.tolist()):
        m = G == i
        bi, ai = np.polyfit(X[m], Y[m], 1)
        rss1 += float(np.sum((Y[m] - ai - bi * X[m]) ** 2))
    k, n = len(curves), len(Y)
    df1, df2 = 2 * (k - 1), n - 2 * k
    F = ((rss0 - rss1) / df1) / (rss1 / df2)
    return float(stats.f.sf(F, df1, df2))


def select_plain(candidates: dict[str, list]) -> tuple[list[str], float, str]:
    """Pool the compatible plain curves (see the module docstring); return names, p and a note."""
    names = list(candidates)
    if len(names) == 1:
        return names, math.nan, "single curve"
    p = common_line_test(candidates)
    dropped = []
    while p < ALPHA and len(names) > 2:
        trials = {n: common_line_test({k: candidates[k] for k in names if k != n}) for n in names}
        worst = max(trials, key=trials.get)
        names.remove(worst)
        dropped.append(worst)
        p = trials[worst]
    if p < ALPHA:
        return [], p, f"candidates {', '.join(candidates)} incompatible (F-test p = {p:.2g})"
    note = f"F-test p = {p:.2g}" + (f"; dropped {', '.join(dropped)}" if dropped else "")
    return names, p, note


def _published_curve(ds, specimen_type: str, R: float, load: str = "axial"):
    for c in ds.curves:
        if c["specimen_type"] == specimen_type and float(c["R"]) == R and c["load"] == load:
            return float(c["amplitude_A"]), float(c["k"]), float(c["N_A"])
    raise KeyError((specimen_type, R, load))


@dataclass
class Calibration:
    """Shared calibration data of one group."""

    plain: tuple[float, float]  # (sigma_A at N_A, k)
    notched: tuple[float, float]
    N_2: float
    record: dict
    reason: str = ""
    plain_tests: list = field(default_factory=list)
    cal_tests: list = field(default_factory=list)


def calibrate_group(group: Group, ds) -> Calibration:
    """Plain and calibration-notch curves and the calibration lives of one group."""

    def axial_failures(st, source=""):
        return [
            t
            for t in ds.failures(st)
            if t.R == group.R and t.load == "axial" and (not source or t.source == source)
        ]

    rec = dict(group=group.name, dataset=group.dataset, R=group.R)
    n_max = [math.inf]
    if group.plain_published:
        sA, k, NA = _published_curve(ds, "plain", group.R)
        plain, ptests = (sA * (NA / N_A) ** (1 / k), k), []
        rec.update(plain_curve="published", plain_curves="curves.csv", plain_test="")
    else:
        cand = {f"{st} {src}".strip(): axial_failures(st, src) for st, src in group.plain}
        names, p, note = select_plain(cand)
        rec.update(plain_curve="fitted", plain_curves=" + ".join(names), plain_test=note)
        if not names:
            return Calibration((math.nan, math.nan), (math.nan, math.nan), math.nan, rec,
                               reason=f"no compatible plain curve: {note}")  # fmt: skip
        ptests = [t for n in names for t in cand[n]]
        plain = fit_basquin([t.sigma_a for t in ptests], [t.N_f for t in ptests])
        n_max.append(max(t.N_f for t in ptests))
    cal = axial_failures(group.calibration)
    notched = fit_basquin([t.sigma_a for t in cal], [t.N_f for t in cal])
    n_max.append(max(t.N_f for t in cal))
    N_2 = min(N_A, *n_max)
    rec.update(plain_n=len(ptests), plain_sigma_A=plain[0], plain_k=plain[1],
               calibration_type=group.calibration, notched_n=len(cal),
               notched_sigma_A=notched[0], notched_k=notched[1], N_A=N_A, N_1=N_1, N_2=N_2)  # fmt: skip
    return Calibration(plain, notched, N_2, rec, plain_tests=ptests, cal_tests=cal)


# -------------------------------------------------------------------------------------- TCD


def evaluate_tcd(group: Group, ds, cal: Calibration, profiles) -> tuple[list[dict], dict, str]:
    """Calibrate the TCD on one group and evaluate its design and assessed tests."""
    rec = dict(cal.record, method="TCD")
    if cal.reason:
        return [], dict(rec, skipped=cal.reason), cal.reason
    r, s = profiles[group.case[group.calibration]]
    ratios = [
        tcd.woehler_amplitude(N, *cal.plain, N_A) / tcd.woehler_amplitude(N, *cal.notched, N_A)
        for N in (N_1, cal.N_2)
    ]
    rec.update(ratio_1=ratios[0], ratio_2=ratios[1], peak_sigma_1=float(s[0]),
               profile=group.case[group.calibration])  # fmt: skip
    try:
        c = tcd.two_curve_length_curve(r, s, cal.plain, cal.notched, N_cal=(N_1, cal.N_2), N_A=N_A)
    except ValueError as err:  # e.g. the notch weaker than its Kt: no PM critical distance
        why = (f"{group.name}: TCD calibration failed ({err}): plain/notched amplitude ratio "
               f"{ratios[0]:.3g} at N = {N_1:g} and {ratios[1]:.3g} at {cal.N_2:.3g}, peak "
               f"sigma_1 per unit nominal stress {s[0]:.3g}")  # fmt: skip
        return [], dict(rec, skipped=why), why
    rec.update(L_1=c["L_1"], L_2=c["L_2"], A=c["A"], B=c["B"], skipped="")
    first = float(r[1])  # profile resolution next to the root
    if c["L_2"] / 2 < first:
        why = (f"{group.name}: TCD calibration degenerate: the calibration notch is about as weak "
               f"as its elastic peak predicts at N_2 = {cal.N_2:.3g} (plain/notched amplitude "
               f"ratio {ratios[1]:.4g}, peak sigma_1 {s[0]:.4g}), so L_M(N_2)/2 = "
               f"{c['L_2'] / 2:.2g} mm lies below the first profile point ({first:.3g} mm): "
               "no resolved critical distance")  # fmt: skip
        return [], dict(rec, skipped=why), why
    rows = []
    for role, types in (("design", (group.calibration,)), ("assessed", group.assessed)):
        for st in types:
            r, s = profiles[group.case[st]]
            for t in ds.failures(st):
                if t.R != group.R or t.load != "axial":
                    continue
                for method in tcd.METHODS:
                    rows.append(_tcd_row(group, ds.name, role, t, method, r, s, c, cal.plain))
    return rows, rec, ""


def _tcd_row(group, dataset, role, t, method, r, s, const, plain) -> dict:
    A, B = const["A"], const["B"]
    L = A * t.N_f**B
    try:
        s_eff = t.sigma_a * tcd.effective_stress(r, s, L, method)
        e_L = math.log(s_eff / tcd.woehler_amplitude(t.N_f, plain[0], plain[1], N_A))
    except ValueError:
        e_L = math.nan
    # the life search starts where the critical distance first fits in the profile
    L_max = float(r[-1]) / tcd.critical_distance(1.0, method)
    N_lo = max(LIFE_BOUNDS[0], 1.001 * (L_max / A) ** (1.0 / B))
    try:
        N_pred = tcd.predict_life(r, s, t.sigma_a, A, B, plain[0], plain[1], method, N_A=N_A,
                                  N_bounds=(N_lo, LIFE_BOUNDS[1]))  # fmt: skip
    except ValueError:
        N_pred = math.nan
    return _row(f"TCD-{method}", group.name, dataset, role, t, N_pred, e_L)


def _row(method, group, dataset, role, t, N_pred, e_L) -> dict:
    return dict(
        method=method, group=group, dataset=dataset, specimen_type=t.specimen_type,
        test_id=t.test_id, role=role, R=t.R, sigma_a=t.sigma_a, tau_a=t.tau_a, N_exp=t.N_f,
        N_pred=N_pred, e_L=e_L,
        life_error_log10=math.log10(N_pred / t.N_f) if N_pred == N_pred else math.nan,
    )  # fmt: skip


# -------------------------------------------------------------------------------------- SED


def _unit_sed(case: str, nodes, geo) -> callable:
    """Return ``R_0 -> W_bar`` per unit nominal stress of the tests (gross for plates)."""
    g = geo[case]
    E, nu, rho, a = (float(g[k]) for k in ("EMOD", "PNU", "RHO", "OMEGA"))
    n = nodes[case]
    if g["macro"] == "notched_bar":
        return lambda R_0: sed.average_sed_nodal(
            n["s"], n["t"], n["S"], E, nu, rho, a, R_0, root_radius=float(g["DN"]) / 2
        )
    WG = float(g["WG"])
    scale = (WG / (WG - float(g["HN"]) - float(g["HC"] or 0))) ** 2  # net unit -> gross unit
    return lambda R_0: scale * sed.average_sed_nodal(
        n["s"], n["t"], n["S"], E, nu, rho, a, R_0, layer=n["w"]
    )


def evaluate_sed(group: Group, ds, cal: Calibration, nodes, geo) -> tuple[list[dict], dict, str]:
    """Calibrate R_0 and the SED curve on one group and evaluate its tests (R = 0 or -1)."""
    rec = dict(cal.record, method="SED")
    if cal.reason:
        return [], dict(rec, skipped=cal.reason), cal.reason
    E = float(geo[group.case[group.calibration]]["EMOD"])
    cW = sed.c_W(group.R)
    W_cal = _unit_sed(group.case[group.calibration], nodes, geo)
    s_n = tcd.woehler_amplitude(cal.N_2, *cal.notched, N_A)
    s_p = tcd.woehler_amplitude(cal.N_2, *cal.plain, N_A)
    g = geo[group.case[group.calibration]]
    r0 = sed.r_0(float(g["RHO"]), float(g["OMEGA"]))
    hi = 0.8 * 3.0 - r0  # nodes kept within 3 mm of the tip (tools/fe_notched/extract_sed_nodes.py)

    def gap(R_0):
        return W_cal(R_0) * s_n**2 - s_p**2 / (2 * E)

    try:
        R_0 = optimize.brentq(gap, 1e-3, hi, xtol=1e-6)
    except ValueError:
        why = (f"{group.name}: no R_0 in (0.001, {hi:.2f}) mm gives the calibration notch the "
               f"plain energy at N_2 = {cal.N_2:.3g} (W ratio {W_cal(1e-3) * s_n**2 * 2 * E / s_p**2:.3g}"
               f" at 0.001 mm, {W_cal(hi) * s_n**2 * 2 * E / s_p**2:.3g} at {hi:.2f} mm)")  # fmt: skip
        return [], dict(rec, skipped=why), why
    unit = {st: _unit_sed(group.case[st], nodes, geo)(R_0) for st in group.sed_types}
    rng = 2.0  # c_W Delta W_bar from the stress ranges (2 amplitudes; W ~ stress^2)

    def energy(t):
        return cW * (rng * t.sigma_a) ** 2 * unit[t.specimen_type]

    design_W = [cW * (rng * t.sigma_a) ** 2 / (2 * E) for t in cal.plain_tests]
    design_N = [t.N_f for t in cal.plain_tests]
    design_W += [energy(t) for t in cal.cal_tests]
    design_N += [t.N_f for t in cal.cal_tests]
    W_A, k_W = fit_basquin(design_W, design_N)
    rec.update(R_0=R_0, r_0=r0, W_A=W_A, k_W=k_W, design_n=len(design_N),
               unit_W_calibration=unit[group.calibration], skipped="")  # fmt: skip
    rows = []
    for role, types in (("design", (group.calibration,)), ("assessed", group.assessed)):
        for st in types:
            if st not in unit:
                continue
            for t in ds.failures(st):
                if t.R != group.R or t.load != "axial":
                    continue
                W = energy(t)
                W_curve = W_A * (N_A / t.N_f) ** (1 / k_W)
                N_pred = sed.life(W, W_A, k_W, N_A)
                rows.append(_row("SED", group.name, ds.name, role, t, N_pred,
                                 0.5 * math.log(W / W_curve)))  # fmt: skip
    return rows, rec, ""


# -------------------------------------------------------------------------------- MWCM + TCD


def mwcm_constants(group: MWCMGroup, ds) -> tuple[mt.MWCMConstants, tuple, tuple, dict]:
    """Return the MWCM constants, plain and notched axial curves at N_ref, and a record."""
    N = group.N_ref
    if group.published:
        sA, k1, n1 = _published_curve(ds, "plain", -1, "axial")
        tA, k0, n0 = _published_curve(ds, "plain", -1, "torsion")
        nA, kn, nn = _published_curve(ds, group.calibration, -1, "axial")
        if not n1 == n0 == nn == N:
            raise ValueError("published curves at different N_A")
        s0, _, _ = _published_curve(ds, "plain", 0, "axial")  # R = 0 limit for m (Eq. 10)
        q = mt.critical_plane(np.diag([0.0, s0, 0.0]), np.diag([0.0, s0, 0.0]), np.zeros((3, 3)),
                              plane_rule="strict")  # fmt: skip
        m = mt.mean_stress_sensitivity(q.tau_a, q.sigma_n_m, q.sigma_n_a, sA, tA)
        src, m_src = "published (curves.csv)", "Eq. 10 on the plain R = 0 curve"
        counts = (0, 0, 0)
    else:

        def fit(st, load):
            pts = [t for t in ds.failures(st) if t.R == -1 and t.load == load]
            amp = [t.sigma_a if load == "axial" else t.tau_a for t in pts]
            return (*fit_basquin(amp, [t.N_f for t in pts], N), len(pts))

        sA, k1, c1 = fit(group.plain_axial, "axial")
        tA, k0, c0 = fit(group.plain_torsion, "torsion")
        nA, kn, cn = fit(group.calibration, "axial")
        m, src, m_src = 1.0, "fitted", "1 (no plain limit at R > -1)"
        counts = (c1, c0, cn)
    c = mt.MWCMConstants(sigma_A=sA, tau_A=tA, k_tau_1=k1, k_tau_0=k0, N_A=N, m_MWCM=m)
    rec = dict(group=group.name, dataset=group.dataset, method="MWCM+TCD", plain_curve=src,
               sigma_A=sA, k_tau_1=k1, tau_A=tA, k_tau_0=k0, N_A=N, m_MWCM=m, m_source=m_src,
               rho_lim=c.rho_lim, calibration_type=group.calibration, notched_sigma_A=nA,
               notched_k=kn, n_plain_axial=counts[0], n_plain_torsion=counts[1],
               n_notched=counts[2])  # fmt: skip
    return c, (sA, k1), (nA, kn), rec


def evaluate_mwcm(group: MWCMGroup, tensors) -> tuple[list[dict], dict]:
    """Calibrate MWCM + TCD on one group and evaluate its tests."""
    ds = load_notched_dataset(NOTCHED_DIR / group.dataset)
    c, plain, notched, rec = mwcm_constants(group, ds)
    r, U = tensors[group.case[group.calibration]]
    L = mt.calibrate_length_curve(r, U, plain, notched, c.N_A)
    A, B = L["A"], L["B"]
    rec.update(L_1=L["L_1"], L_2=L["L_2"], A=A, B=B, skipped="")
    rows = []
    for st in group.assessed:
        r, U = tensors[group.case[st]]
        for t in ds.failures(st):
            if t.sigma_b_a:
                continue
            role = "design" if (st == group.calibration and t.load == "axial" and t.R == -1
                                and not group.published) else "assessed"  # fmt: skip
            mean, amp = [t.sigma_m, t.tau_m], [t.sigma_a, t.tau_a]
            phase = [0.0, -t.phase_deg]  # module convention: torsion lags by delta
            try:
                q = mt.assess_at(r, U, 0.5 * A * t.N_f**B, mean, amp, phase, c)
                e_L = math.log(t.N_f / q["N_f"]) / q["k_tau"]
            except ValueError:
                e_L = math.nan
            try:
                N_pred = mt.predict_life(r, U, mean, amp, phase, c, A, B, tol=1e-5)["N_f_e"]
            except ValueError:
                N_pred = math.nan
            rows.append(_row("MWCM+TCD", group.name, ds.name, role, t, N_pred, e_L))
    return rows, rec


# ------------------------------------------------------------------------------------- ECP


@dataclass(frozen=True)
class ECPGroup:
    """One ECP group: calibration geometries (axial R = -1) and assessed series, 2D cases."""

    name: str
    dataset: str
    calibration: tuple[str, ...]
    assessed: tuple[str, ...]
    case: dict[str, str]
    plain_axial: str
    plain_torsion: str


ECP_GROUPS = (
    ECPGroup("EN-GJS-600", "GJS600_Pedranz2023", ("sharp_c", "blunt_f"),
             ("blunt_f", "sharp_d", "blunt_g", "sharp_e", "sharp90_i"),
             {"sharp_c": "GJS_C_SHARP_AX_AXI", "blunt_f": "GJS_F_BLUNT_AX_AXI",
              "sharp_d": "GJS_D_SHARP_TOR_AXI", "blunt_g": "GJS_G_BLUNT_TOR_AXI",
              "sharp_e": "GJS_E_SHARP_COMB_AXI", "sharp90_i": "GJS_I_90_AX_AXI"},
             "plain_a", "plain_b"),
)  # fmt: skip


def load_axi_elements() -> dict[str, dict[str, np.ndarray]]:
    """Element centroids (x, y, 0), areas and unit tensors (n, 2, 3, 3) of the 2D cases."""
    out: dict[str, list] = {}
    for r in _rows(ECP_ELEMENTS):
        out.setdefault(r["case"], []).append(r)
    data = {}
    for case, rows in out.items():
        n = len(rows)
        T = np.zeros((n, 2, 3, 3))
        f = {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k not in ("case",)}
        T[:, 0, 0, 0], T[:, 0, 1, 1], T[:, 0, 2, 2] = f["S_xx"], f["S_yy"], f["S_zz"]
        T[:, 0, 0, 1] = T[:, 0, 1, 0] = f["S_xy"]
        T[:, 1, 1, 2] = T[:, 1, 2, 1] = f["T_yz"]
        T[:, 1, 0, 2] = T[:, 1, 2, 0] = f["T_xz"]
        data[case] = dict(x=np.column_stack([f["x"], f["y"], np.zeros(n)]), area=f["area"], T=T)
    return data


def _loads(t):
    """Amplitudes, means and phase lags (deg) of the unit axial and torsion cases of a test."""
    return [t.sigma_a, t.tau_a], [t.sigma_m, t.tau_m], [0.0, -t.phase_deg]


def _ecp_search(d, F, criterion, E, nu, r_c, kw, cand):
    """Iterative search (2025, Eqs. 12-13) over the candidate centroids; refined factor at the end."""
    from multifat.notch import ecp

    a, m, phi = F
    local = np.array([ecp.cp_factor(d["T"][i], a, criterion, E, nu, F_m=m, phi=phi,
                                    refine=False, **kw) for i in cand])  # fmt: skip
    best, best_i = -math.inf, cand[0]
    for j in np.argsort(-local, kind="stable"):
        if best > -math.inf and local[j] <= best:
            break
        v = ecp.ecp_factor(d["x"], d["T"], d["x"][cand[j]], r_c, a, criterion, E, nu,
                           volume=d["area"], min_count=ECP_MIN_COUNT, F_m=m, phi=phi,
                           refine=False, **kw)  # fmt: skip
        if v > best:
            best, best_i = v, cand[j]
    return best_i


def _ecp_value(d, centre, F, scale, criterion, E, nu, r_c, kw, refine=True):
    from multifat.notch import ecp

    a, m, phi = F
    return ecp.ecp_factor(d["x"], d["T"], d["x"][centre], r_c, [scale * v for v in a], criterion,
                          E, nu, volume=d["area"], min_count=ECP_MIN_COUNT,
                          F_m=[scale * v for v in m], phi=phi, refine=refine, **kw)  # fmt: skip


def _ecp_kw(criterion: str, k: float | None, Sy: float) -> dict:
    if criterion == "FS":
        return dict(k_FS=k, Sy=Sy)
    if criterion == "FIN":
        return dict(k_FI=k)
    return {}


def evaluate_ecp(group: ECPGroup, elements, geo) -> tuple[list[dict], list[dict], list[dict]]:
    """Calibrate (r_c, k) per criterion on the calibration sets, then evaluate the assessed series.

    Returns the prediction rows, the calibration records and the scatter surfaces.
    """
    from multifat.notch import ecp

    ds = load_notched_dataset(NOTCHED_DIR / group.dataset)
    E, nu, Sy = ds.constant("E"), ds.constant("nu"), ds.constant("sigma_y")
    cand = {}
    for st, case in group.case.items():
        d = elements[case]
        x0 = float(geo[case]["DN"]) / 2
        cand[case] = np.nonzero(np.hypot(d["x"][:, 0] - x0, d["x"][:, 1]) <= ECP_CANDIDATES)[0]
    cal_tests = [t for st in group.calibration for t in ds.failures(st)
                 if t.load == "axial" and t.R == -1]  # fmt: skip
    N_cal = [t.N_f for t in cal_tests]
    rows, records, surfaces = [], [], []
    for criterion in ecp.CRITERIA:
        name = f"ECP-{criterion}"
        k_grid = ECP_CONSTANT_GRID.get(criterion, (None,))

        def centre(t, r_c, kw, refine_search=False):
            d = elements[group.case[t.specimen_type]]
            F = _loads(t)
            return (
                d,
                _ecp_search(d, F, criterion, E, nu, r_c, kw, cand[group.case[t.specimen_type]]),
                F,
            )

        # scatter surface on the 522-plane grid (screening). The calibration tests of one series
        # (specimen type, axial, R = -1) differ only by the amplitude s: the centre is searched
        # at the series' median amplitude and ECP(s) = lin s + quad s^2 (exact: SWT quad only,
        # Findley lin only, FS both) is read from the factors at s = 1 and 2 of that load.
        series: dict[str, list] = {}
        for n, t in enumerate(cal_tests):
            series.setdefault(t.specimen_type, []).append(n)
        M = np.empty((len(k_grid), len(ECP_RC_GRID), len(cal_tests)))
        for i, k in enumerate(k_grid):
            kw = _ecp_kw(criterion, k, Sy)
            for j, r_c in enumerate(ECP_RC_GRID):
                for st, idx in series.items():
                    ref = sorted(idx, key=lambda n: cal_tests[n].sigma_a)[len(idx) // 2]
                    d, c, F = centre(cal_tests[ref], r_c, kw)
                    unit = cal_tests[ref].sigma_a
                    F1 = ([1.0, 0.0], [0.0, 0.0], [0.0, 0.0])
                    e1 = _ecp_value(d, c, F1, unit, criterion, E, nu, r_c, kw, refine=False)
                    e2 = _ecp_value(d, c, F1, 2 * unit, criterion, E, nu, r_c, kw, refine=False)
                    lin, quad = (2 * e1 - e2 / 2) / unit, (e2 / 2 - e1) / unit**2
                    for n in idx:
                        a = cal_tests[n].sigma_a
                        M[i, j, n] = lin * a + quad * a**2
        if k_grid == (None,):
            cal = ecp.calibrate_control_radius(ECP_RC_GRID, M[0], N_cal)
            k, on_bound, S_grid = (
                None,
                (cal.index in (0, len(ECP_RC_GRID) - 1), False),
                cal.S_curve[None],
            )
        else:
            cal = ecp.calibrate_radius_and_constant(ECP_RC_GRID, k_grid, M, N_cal)
            k, on_bound, S_grid = cal.constant, cal.on_bound, cal.S_surface
        r_c = cal.r_c
        for i, kk in enumerate(k_grid):
            for j, rr in enumerate(ECP_RC_GRID):
                surfaces.append(dict(group=group.name, method=name,
                                     constant="" if kk is None else kk, r_c=rr, S=S_grid[i, j]))  # fmt: skip
        # design curve at the optimum with the refined plane search
        kw = _ecp_kw(criterion, k, Sy)
        values = []
        for t in cal_tests:
            d, c, F = centre(t, r_c, kw)
            values.append(_ecp_value(d, c, F, 1.0, criterion, E, nu, r_c, kw))
        curve = ecp.fit_design_curve(values, N_cal)
        records.append(dict(
            group=group.name, dataset=group.dataset, method=name, r_c=r_c,
            constant_name={"FS": "k_FS", "FIN": "k_FI"}.get(criterion, ""),
            constant="" if k is None else k, A=curve.A, b=curve.b, S=curve.S,
            S_screening=float(S_grid.min()), T_ECP=curve.T_ECP, n=curve.n,
            r_c_on_bound=on_bound[0], constant_on_bound=on_bound[1] if k is not None else "",
            Sy=Sy if criterion == "FS" else "", E=E, nu=nu,
            calibration_type=" + ".join(group.calibration), skipped="",
        ))  # fmt: skip
        done = set()
        for role, types in (("design", group.calibration), ("assessed", group.assessed)):
            for st in types:
                for t in ds.failures(st):
                    cal_test = t.load == "axial" and t.R == -1 and st in group.calibration
                    if (role == "design") != cal_test or t.test_id in done:
                        continue
                    done.add(t.test_id)
                    d, c, F = centre(t, r_c, kw)
                    e1 = _ecp_value(d, c, F, 1.0, criterion, E, nu, r_c, kw)
                    e2 = _ecp_value(d, c, F, 2.0, criterion, E, nu, r_c, kw)
                    lin, quad = 2 * e1 - e2 / 2, e2 / 2 - e1  # ECP(s) = lin s + quad s^2
                    target = float(curve.ecp_at(t.N_f))
                    if abs(quad) < 1e-12 * abs(lin):
                        s_star = target / lin
                    else:
                        s_star = (-lin + math.sqrt(lin**2 + 4 * quad * target)) / (2 * quad)
                    N_pred = float(curve.life(e1))
                    rows.append(_row(name, group.name, ds.name, role, t, N_pred,
                                     -math.log(s_star)))  # fmt: skip
    return rows, records, surfaces


# ---------------------------------------------------------------------------------- outputs


def summarise(rows: list[dict]) -> list[dict]:
    """Statistics of e_L and of the life error per method, group and role (and over all groups)."""
    out = []
    keys = sorted({(r["method"], r["group"], r["role"]) for r in rows})
    keys += sorted({(r["method"], "all", r["role"]) for r in rows})
    for method, group, role in keys:
        sel = [
            r
            for r in rows
            if r["method"] == method and r["role"] == role and group in ("all", r["group"])
        ]
        e = np.array([r["e_L"] for r in sel], float)
        life = np.array([r["life_error_log10"] for r in sel], float)
        fin, lf = e[np.isfinite(e)], life[np.isfinite(life)]
        out.append(
            dict(
                method=method, group=group, role=role, n=len(sel), n_finite=int(fin.size),
                e_L_mean=float(fin.mean()), e_L_sd=float(fin.std(ddof=1)) if fin.size > 1 else 0.0,
                e_L_rms=float(np.sqrt(np.mean(fin**2))),
                within_20pct=float(np.mean(np.abs(np.expm1(fin)) <= 0.2)),
                n_life=int(lf.size),
                within_factor_3=float(np.mean(np.abs(lf) <= math.log10(3))) if lf.size else math.nan,
            )
        )  # fmt: skip
    return out


def build() -> dict[str, str]:
    """Return the four CSV texts (file name -> content)."""
    profiles, tensors, nodes, geo = (
        load_profiles(),
        load_tensor_profiles(),
        load_sed_nodes(),
        fe_cases(),
    )
    rows, records, surfaces = [], [], []
    skipped = [dict(method=m, dataset=d, specimen_types=s, reason=why) for m, d, s, why in SKIPPED]
    for group in GROUPS:
        ds = load_notched_dataset(NOTCHED_DIR / group.dataset)
        cal = calibrate_group(group, ds)
        evaluators = dict(
            TCD=lambda: evaluate_tcd(group, ds, cal, profiles),
            SED=lambda: evaluate_sed(group, ds, cal, nodes, geo),
        )
        for method in group.methods:
            g_rows, rec, why = evaluators[method]()
            rows += g_rows
            records.append(rec)
            if why:
                types = ", ".join((group.calibration,) + group.assessed)
                skipped.append(dict(method=method, dataset=group.dataset, specimen_types=types,
                                    reason=why if why.startswith(group.name) else
                                    f"{group.name}: {why}"))  # fmt: skip
    for group in MWCM_GROUPS:
        g_rows, rec = evaluate_mwcm(group, tensors)
        rows += g_rows
        records.append(rec)
    elements = load_axi_elements()
    for group in ECP_GROUPS:
        g_rows, recs, surf = evaluate_ecp(group, elements, geo)
        rows += g_rows
        records += recs
        surfaces += surf
    head = ["Generated by examples/notched_evaluation.py; do not edit by hand."]
    columns = list(dict.fromkeys(k for rec in records for k in rec))
    records = [{k: rec.get(k, "") for k in columns} for rec in records]
    return {
        "predictions.csv": _csv(head, rows),
        "summary.csv": _csv(head, summarise(rows)),
        "calibration.csv": _csv(head, records),
        "skipped.csv": _csv(head, skipped),
        "ecp_scatter_surface.csv": _csv(head, surfaces),
    }


def _fmt(v) -> str:
    if isinstance(v, float):
        return "" if math.isnan(v) else f"{v:.6g}"
    return str(v)


def _csv(head: list[str], rows: list[dict]) -> str:
    buf = io.StringIO()
    for line in head:
        buf.write(f"# {line}\n")
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(list(rows[0]))
    for r in rows:
        w.writerow([_fmt(v) for v in r.values()])
    return buf.getvalue()


def read_csv(name: str) -> list[dict]:
    """Rows of a committed output file."""
    return _rows(OUT_DIR / name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed files differ")
    args = parser.parse_args()
    files = build()
    stale = []
    for name, text in files.items():
        path = OUT_DIR / name
        if args.check:
            if not path.is_file() or path.read_text(encoding="utf-8") != text:
                stale.append(name)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
    if stale:
        raise SystemExit(f"stale: {stale}; rerun examples/notched_evaluation.py")
    print(f"{'checked' if args.check else 'wrote'} {len(files)} files in {OUT_DIR}")


if __name__ == "__main__":
    main()

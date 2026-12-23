"""Evaluate the notch methods on the notched datasets of ``Experimental_Data/notched``.

For every notched test with an accepted FE geometry the script predicts the life with each notch
method that is on ``main`` and in scope for the test, calibrated on the same dataset, and writes:

- ``examples/data/notched/predictions.csv``: one row per test and method (role, N_exp, N_pred,
  load-equivalent error e_L, life error);
- ``examples/data/notched/summary.csv``: per method, group and role, n, mean, SD and RMS of e_L,
  the fraction within +-20 % of the load and within a factor 3 of the life;
- ``examples/data/notched/calibration.csv``: the curves and constants each group was calibrated on;
- ``examples/data/notched/skipped.csv``: every method, dataset and specimen type that was not
  evaluated, with the reason.

Theory of Critical Distances (``multifat.notch.tcd``, Susmel & Taylor 2007), Point and Line
Methods, medium-cycle form with ``L_M(N_f) = A N_f^B``, calibrated by strategy 2 (the PM argument
on two calibration curves at N = 1e4 and 2e6) on the plain curve and on the sharpest notch of the
same dataset (and production lot), both fitted here on the dataset's own failures
(``N = N_A (sigma_A / S)^k``, least squares of log N on log S, run-outs excluded). Where a paper
prints no plain per-test values, its published plain curve is used and marked in
``calibration.csv``. Role ``design``: the tests of the calibration notch (their errors measure the
fit); role ``assessed``: every other notched failure (prediction).

Error measures, as on the homepage ranking (``multifat.eval.load_error``): the load-equivalent
error ``e_L = ln(1/s*)``, with ``s*`` the load factor at which the method predicts the observed
life. For the linear-elastic TCD it is closed form: ``L`` is fixed by ``N_exp`` and
``e_L = ln(sigma_eff(L_M(N_exp)) / S_plain(N_exp))``, the stress error of Susmel & Taylor (2007)
Eq. (18) written at the observed life; ``e_L > 0`` is conservative. The life error
``log10(N_pred / N_exp)`` is reported next to it (the life equation of Fig. 4 solved by
``tcd.predict_life``).

Methods not evaluated here, with the reason in ``skipped.csv``: ECP (the repository meshes do not
resolve the control sphere of the calibration geometries; the 2D axisymmetric results are not yet
available), SED and MWCM + TCD (not on ``main`` when this file was written: hooks below).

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
from dataclasses import dataclass
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from multifat.imp.notched import NOTCHED_DIR, load_notched_dataset  # noqa: E402
from multifat.notch import tcd  # noqa: E402

OUT_DIR = REPO_ROOT / "examples" / "data" / "notched"
PROFILES = (
    REPO_ROOT / "tests" / "data" / "notch" / "en3b07_bisector.csv",
    REPO_ROOT / "tests" / "data" / "notch" / "notched_bar_bisector.csv",
)
N_CAL = (1e4, 2e6)  # Susmel & Taylor (2007), strategy 2
N_A = 2e6
LIFE_BOUNDS = (1e2, 1e9)


@dataclass(frozen=True)
class Group:
    """One calibration group: a dataset at one load ratio (and production lot)."""

    name: str
    dataset: str
    R: float
    plain: tuple[str, ...]  # specimen types of the plain curve (fitted) ...
    calibration: str  # specimen type of the calibration notch
    assessed: tuple[str, ...]
    profile: dict[str, str]  # specimen type -> bisector profile case
    rmax: dict[str, float]  # specimen type -> largest r of the profile (axis of a round bar)
    plain_published: bool = False  # ... or the published plain curve of curves.csv


GROUPS = (
    Group("En3B 2007, R = -1", "En3B_SusmelTaylor2007", -1.0, ("plain",), "V_notch",
          ("U_notch", "hole_8", "hole_3.5"),
          {"V_notch": "EN3B07_V", "U_notch": "EN3B07_U", "hole_8": "EN3B07_H80",
           "hole_3.5": "EN3B07_H35"}, {}, plain_published=True),
    Group("En3B 2007, R = 0.1", "En3B_SusmelTaylor2007", 0.1, ("plain",), "V_notch",
          ("U_notch", "hole_8", "hole_3.5"),
          {"V_notch": "EN3B07_V", "U_notch": "EN3B07_U", "hole_8": "EN3B07_H80",
           "hole_3.5": "EN3B07_H35"}, {}, plain_published=True),
    Group("42CrMo4 FABEST, May 2021 lot", "42CrMo4_FABEST_notched", -1.0,
          ("plain_v01_d4", "plain_v04_d8"), "V_r0.5_D20", ("V_r2_D20",),
          {"V_r0.5_D20": "FAB051_V05_L2", "V_r2_D20": "FAB052_V20_L2"},
          {"V_r0.5_D20": 5.0, "V_r2_D20": 5.0}),
    Group("42CrMo4 FABEST, Nov 2021 lot", "42CrMo4_FABEST_notched", -1.0, ("plain_v03C_d8",),
          "V_r0.375_D12", ("V_r1.2_D12",),
          {"V_r0.375_D12": "FAB055_V0375_L2", "V_r1.2_D12": "FAB056_V12_L2"},
          {"V_r0.375_D12": 3.0, "V_r1.2_D12": 3.0}),
    Group("EN-GJS-600, R = -1", "GJS600_Pedranz2023", -1.0, ("plain_a",), "sharp_c",
          ("blunt_f",), {"sharp_c": "GJS_C_SHARP_AX_L2", "blunt_f": "GJS_F_BLUNT_AX_L2"},
          {"sharp_c": 7.0, "blunt_f": 7.0}),
)  # fmt: skip

#: Specimen series not evaluated, with the reason (method "all" = every notch method).
SKIPPED = (
    ("TCD", "En3B_SusmelTaylor2008", "all", "multiaxial and torsion tests only (Tables 1-3): "
     "outside the mode I scope of the TCD of Susmel & Taylor (2007); MWCM + TCD is the method"),
    ("TCD", "42CrMo4_FABEST_notched", "hole_d2_D12", "transverse hole in a round bar: 3D hot "
     "spot on the bore; the source and the macro define no notch bisector (mid-bore path only)"),
    ("TCD", "42CrMo4_FABEST_notched", "hole_d2_D12_tor, V_r0.5_D20_tor",
     "torsion: outside the mode I scope of the implemented TCD"),
    ("TCD", "GJS600_Pedranz2023", "sharp90_i", "FE Kt 5.61 against 4.46 published (+26 %): "
     "geometry not accepted"),
    ("TCD", "GJS600_Pedranz2023", "blunt_f (R = 0.5), sharp90_i (R = 0.1)",
     "no plain or calibration-notch curve at the same load ratio (L_M depends on R)"),
    ("TCD", "GJS600_Pedranz2023", "sharp_d, sharp_e, blunt_g, blunt_h",
     "torsion and multiaxial: outside the mode I scope of the implemented TCD"),
    ("all", "AISI316L_Braun2024", "U_notch, V_notch", "FE Kt (net) 2.36 and 7.53 against "
     "1.87 and 5.75 published (+26 %, +31 %), basis unresolved: geometry not accepted"),
    ("ECP", "all", "all", "the repository 3D meshes do not resolve the control sphere: 1 node "
     "within r_c = 0.2 mm at the En3B 8 mm hole (calibration geometry), V notch 2.1x the "
     "published unit factors (tests/methods/test_ecp.py); 2D axisymmetric results pending (#228)"),
    ("SED", "all", "all", "not on main when this file was generated (PR #229): hook "
     "evaluate_sed"),
    ("MWCM+TCD", "all", "all", "not on main when this file was generated (branch "
     "feat/mwcm-tcd-susmel-taylor): hook evaluate_mwcm_tcd"),
)  # fmt: skip


def load_profiles() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Bisector profiles (r, sigma_1 per unit nominal stress) of every committed case."""
    out: dict[str, list[tuple[float, float]]] = {}
    for path in PROFILES:
        with open(path, encoding="utf-8") as fh:
            for row in csv.DictReader(line for line in fh if not line.startswith("#")):
                out.setdefault(row["case"], []).append((float(row["r"]), float(row["sigma_1"])))
    return {
        case: (np.array([abs(r) for r, _ in v]), np.array([s for _, s in v]))
        for case, v in out.items()
    }


def fit_basquin(S, N, N_ref: float = N_A) -> tuple[float, float]:
    """Return ``(sigma_A, k)`` of ``N = N_ref (sigma_A / S)^k``, least squares of log N on log S."""
    x, y = np.log10(np.asarray(S, float)), np.log10(np.asarray(N, float))
    b, a = np.polyfit(x, y, 1)
    if not b < 0:
        raise ValueError("the fitted curve does not decrease")
    return float(10 ** ((math.log10(N_ref) - a) / b)), float(-b)


def _published_curve(ds, specimen_type: str, R: float) -> tuple[float, float]:
    for c in ds.curves:
        if c["specimen_type"] == specimen_type and float(c["R"]) == R and c["load"] == "axial":
            sA, k, NA = float(c["amplitude_A"]), float(c["k"]), float(c["N_A"])
            return sA * (NA / N_A) ** (1 / k), k  # moved to N_A on the same curve
    raise KeyError((specimen_type, R))


def _cut(profile, rmax):
    r, s = profile
    keep = r <= rmax + 1e-9 if rmax else np.ones_like(r, bool)
    return r[keep], s[keep]


def evaluate_tcd(group: Group, profiles) -> tuple[list[dict], dict]:
    """Calibrate the TCD on one group and evaluate its design and assessed tests."""
    ds = load_notched_dataset(NOTCHED_DIR / group.dataset)

    def failures(st):
        return [t for t in ds.failures(st) if t.R == group.R and t.load == "axial"]

    if group.plain_published:
        plain, plain_src, n_plain = _published_curve(ds, "plain", group.R), "published", 0
    else:
        pts = [t for st in group.plain for t in failures(st)]
        plain = fit_basquin([t.sigma_a for t in pts], [t.N_f for t in pts])
        plain_src, n_plain = "fitted", len(pts)
    cal = failures(group.calibration)
    notched = fit_basquin([t.sigma_a for t in cal], [t.N_f for t in cal])
    prof = {st: _cut(profiles[c], group.rmax.get(st)) for st, c in group.profile.items()}
    r, s = prof[group.calibration]
    ratios = [
        tcd.woehler_amplitude(N, *plain, N_A) / tcd.woehler_amplitude(N, *notched, N_A)
        for N in N_CAL
    ]
    try:
        const = tcd.two_curve_length_curve(r, s, plain, notched, N_cal=N_CAL, N_A=N_A)
    except ValueError as err:  # e.g. the notch weaker than its Kt: no PM critical distance
        const = dict(L_1=math.nan, L_2=math.nan, A=math.nan, B=math.nan)
        reason = (
            f"calibration failed ({err}): plain/notched amplitude ratio "
            f"{ratios[0]:.3g} at N = {N_CAL[0]:g} and {ratios[1]:.3g} at {N_CAL[1]:g}, "
            f"peak sigma_1 per unit nominal stress {s[0]:.3g}"
        )
    else:
        reason = ""
    record = dict(
        group=group.name, dataset=group.dataset, R=group.R, plain_types=" ".join(group.plain),
        plain_curve=plain_src, plain_n=n_plain, plain_sigma_A=plain[0], plain_k=plain[1],
        calibration_type=group.calibration, notched_n=len(cal), notched_sigma_A=notched[0],
        notched_k=notched[1], N_A=N_A, L_1=const["L_1"], L_2=const["L_2"], A=const["A"],
        B=const["B"], ratio_1=ratios[0], ratio_2=ratios[1], peak_sigma_1=float(s[0]),
        profile=group.profile[group.calibration], skipped=reason,
    )  # fmt: skip
    rows = []
    if reason:
        return rows, record
    for role, types in (("design", (group.calibration,)), ("assessed", group.assessed)):
        for st in types:
            r, s = prof[st]
            for t in failures(st):
                for method in tcd.METHODS:
                    rows.append(
                        _tcd_row(group, ds.name, role, t, method, r, s, const, plain)
                    )  # fmt: skip
    return rows, record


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
    return dict(
        method=f"TCD-{method}", group=group.name, dataset=dataset, specimen_type=t.specimen_type,
        test_id=t.test_id, role=role, R=t.R, sigma_a=t.sigma_a, N_exp=t.N_f, N_pred=N_pred,
        e_L=e_L, life_error_log10=math.log10(N_pred / t.N_f) if N_pred == N_pred else math.nan,
    )  # fmt: skip


def evaluate_sed(group: Group, profiles):  # pragma: no cover - hook
    """Hook for the SED of ``multifat.notch.sed`` once it is on ``main`` (PR #229)."""
    raise NotImplementedError("SED is not on main yet")


def evaluate_mwcm_tcd(group: Group, profiles):  # pragma: no cover - hook
    """Hook for MWCM + TCD (Susmel & Taylor 2008) once it is on ``main``."""
    raise NotImplementedError("MWCM + TCD is not on main yet")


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
        fin = e[np.isfinite(e)]
        lf = life[np.isfinite(life)]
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
    profiles = load_profiles()
    rows, records = [], []
    for group in GROUPS:
        g_rows, record = evaluate_tcd(group, profiles)
        rows += g_rows
        records.append(record)
    skipped = [dict(method=m, dataset=d, specimen_types=s, reason=why) for m, d, s, why in SKIPPED]
    for g, rec in zip(GROUPS, records):
        if rec["skipped"]:
            types = ", ".join((g.calibration,) + g.assessed)
            skipped.append(dict(method="TCD", dataset=g.dataset, specimen_types=types,
                                reason=f"{g.name}: {rec['skipped']}"))  # fmt: skip
    head = ["Generated by examples/notched_evaluation.py; do not edit by hand."]
    return {
        "predictions.csv": _csv(head, rows),
        "summary.csv": _csv(head, summarise(rows)),
        "calibration.csv": _csv(head, records),
        "skipped.csv": _csv(head, skipped),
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
    with open(OUT_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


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

"""Round-3 design analyses of the accuracy-ceiling article (post hoc, P1).

Implements `docs/research/round3-design-protocol.md`, registered after the simulated review
round 2 and before this script was run. Every analysis is post hoc; no primary output changes.

Usage:
    uv run python examples/round3_design.py <pipeline_results_dir>
    uv run python examples/round3_design.py --check

- D1: calibration type of the criteria (life-dependent or fixed constants); LODO, panel median
  and oracle within each type, against the Gough-Pollard (GP) rule on the same tests;
- D2: minimum detectable effect at dataset level of LODO - von Mises control;
- D3: design numbers per estimator: share within a life factor of 2 and 3, safety factor on
  load (and life) that covers 95 % of the tests on the non-conservative side;
- D4: error budget of round 3 (reference scatter, residual, selection, formulation,
  calibration data), with test-level and dataset-level intervals.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import COHORT_DIR, LODO_MIN_COVERAGE, fixed_panels  # noqa: E402
from examples.error_budget import CLASSES, N_BOOT, SEED  # noqa: E402
from examples.error_budget_goodman import load_budget_tests  # noqa: E402
from examples.revision_b import goodman_errors, rule_errors  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402

DATA = REPO_ROOT / "examples" / "data"
OUT_DIR = DATA / "round3_design"
PROTOCOL = REPO_ROOT / "docs" / "research" / "round3-design-protocol.md"
CEILING_DIR = DATA / "accuracy_ceiling"
COHORT_MANIFEST = COHORT_DIR / "cohort_manifest.json"
INPUTS = {
    "ceiling_tests.csv": CEILING_DIR / "ceiling_tests.csv",
    "ceiling_by_material.csv": CEILING_DIR / "ceiling_by_material.csv",
    "ceiling_manifest.json": CEILING_DIR / "manifest.json",
    "cv_oracle_tests.csv": DATA / "error_budget" / "cv_oracle_tests.csv",
    "budget_by_class.csv": DATA / "error_budget" / "budget_by_class.csv",
    "voi_tests.csv": DATA / "value_of_information" / "voi_tests.csv",
    "voi_by_class.csv": DATA / "value_of_information" / "voi_by_class.csv",
    "b1_goodman_s1a_by_class.csv": DATA / "revision_b" / "b1_goodman_s1a_by_class.csv",
    "cohort_manifest.json": COHORT_MANIFEST,
    "cell_stats_all.csv": COHORT_DIR / "cell_stats_all.csv",
    "ranking_all.csv": COHORT_DIR / "ranking_all.csv",
    "ranking_life.csv": COHORT_DIR / "ranking_life.csv",
}
OUTPUTS = (
    "d1_calibration_types.csv",
    "d1_type_picks.csv",
    "d1_type_comparison.csv",
    "d2_mde.csv",
    "d3_design_numbers.csv",
    "budget_round3_by_class.csv",
)

POOLED_SETS = (
    ("all_life", CLASSES),
    ("no_Umean", ("Tmean", "IP", "OP", "IPm", "OPm")),
    ("zero_mean", ("IP", "OP")),
    ("mean_stress", ("Tmean", "IPm", "OPm")),
)
SETS = tuple((c, (c,)) for c in CLASSES) + POOLED_SETS
ZERO_MEAN = ("IP", "OP")
# Display labels and figure order (notes/round3/naming.md: IP, OP, Um, Tm, IPm, OPm, pooled).
LABELS = {
    "IP": "IP",
    "OP": "OP",
    "Umean": "Um",
    "Tmean": "Tm",
    "IPm": "IPm",
    "OPm": "OPm",
    "all_life": "All life",
    "no_Umean": "All life without Um",
    "zero_mean": "Zero mean (IP+OP)",
    "mean_stress": "Mean stress (Tm, IPm, OPm)",
}
ORDER = {k: i for i, k in enumerate(LABELS)}

# --------------------------------------------------------------------------- D1 classification
LD = ("LIUMAHADEVAN", "MDC", "MMCCM")
FL = (
    "BP", "CAIM", "CARSPA", "COIN", "CROSSLAND", "DANGVAN", "GAM", "GOLOS", "KAKUNO", "KHALIJ",
    "MATAKE", "MCD", "MMMH", "MMP", "MOREL", "MWCM", "NINIC", "OTT", "PAPADOPOULOS", "PBP", "PI",
    "RFB", "SIH", "SINES", "VHN", "WANG2018", "WANG2022", "ZHANGYAO",
)  # fmt: skip
FC = ("FIN", "FS", "LI", "MGSE_ZHU", "MSWT", "PDS_FS")
FF = (
    "EK", "GSA", "GSE", "KUJAWSKI2021", "LIU2021", "LIU2025", "MATSUBARA", "MGSE_YU", "MKBM",
    "MWHS", "PDS_SWT", "SWT", "SWTD", "VSE",
)  # fmt: skip
CAL_TYPES = {"LD": LD, "FL": FL, "FC": FC, "FF": FF}
TYPE_GROUPS = (("LD", LD), ("FIXED", FL + FC + FF), ("FL", FL), ("FC", FC), ("FF", FF))
TYPE_NOTES = {
    "LD": "constants read on the axial and torsion S-N (or strain-life) curves at the life of "
    "each test; torsion/axial ratio varies with life",
    "FL": "constants from the axial and torsional fatigue limits (Sigm1, Taum1, possibly Su); "
    "one fixed ratio; life from one master curve",
    "FC": "one constant fitted on the R = -1 tension and torsion failures (scatter "
    "minimisation); fixed ratio",
    "FF": "elastic constants and/or static strength only; no torsion fatigue data in the "
    "constants; ratio fixed by the formula",
}
METHOD_NOTES = {
    "MWCM": "life-dependent in its source; run in its endurance form here",
    "MOREL": "native life law fitted on the axial curve; fixed limits",
    "MWHS": "master curve on the torsion failures; fixed constants",
    "WANG2018": "master curve on the torsion failures; fixed constants",
    "WANG2022": "master curve on the torsion failures; fixed constants",
}

# --------------------------------------------------------------------------- D3 estimators
DESIGN_ESTIMATORS = ("VM", "GP", "GM_VM", "GM_AX", "LODO", "PANEL_MEDIAN", "ORACLE")
LN2, LN3 = math.log(2.0), math.log(3.0)


# --------------------------------------------------------------------------- small helpers
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x))) if x.size else float("nan")


def six(x: float) -> float:
    """A number rounded to the 6 significant digits of the committed CSV files."""
    return float(f"{x:.6g}")


def excludes_zero(lo: float, hi: float) -> bool:
    return bool((lo > 0 and hi > 0) or (lo < 0 and hi < 0))


def median_of(wide: pd.DataFrame, oid: str, methods) -> float:
    """Median of the finite errors of `methods` on one test (NaN if none)."""
    cols = [m for m in methods if m in wide.columns]
    if oid not in wide.index or not cols:
        return float("nan")
    vals = wide.loc[oid, cols].to_numpy(float)
    vals = vals[np.isfinite(vals)]
    return float(np.median(vals)) if vals.size else float("nan")


def value_of(wide: pd.DataFrame, oid: str, method: str | None) -> float:
    if method is None or oid not in wide.index or method not in wide.columns:
        return float("nan")
    return float(wide.at[oid, method])


# --------------------------------------------------------------------------- bootstrap
class Resampler:
    """Index draws of one set of tests: within datasets (test level) or of datasets within
    classes (dataset level)."""

    def __init__(self, material: np.ndarray, klass: np.ndarray):
        self.n = material.size
        self.by_material = [np.flatnonzero(material == m) for m in np.unique(material)]
        self.by_class = []
        for c in np.unique(klass):
            cells = [
                np.flatnonzero((klass == c) & (material == m))
                for m in np.unique(material[klass == c])
            ]
            self.by_class.append(cells)

    def test_level(self, rng) -> np.ndarray:
        return np.concatenate([g[rng.integers(0, g.size, g.size)] for g in self.by_material])

    def dataset_level(self, rng) -> np.ndarray:
        parts = []
        for cells in self.by_class:
            for j in rng.integers(0, len(cells), len(cells)):
                parts.append(cells[j])
        return np.concatenate(parts)


def with_intervals(arrays: dict, stat, material, klass, rng, row: dict) -> dict:
    """Point values of `stat` and both 95 % percentile intervals (test, then dataset level)."""
    point = stat(arrays, np.arange(material.size))
    rs = Resampler(material, klass)
    for level, draw in (("test", rs.test_level), ("ds", rs.dataset_level)):
        boot = pd.DataFrame([stat(arrays, draw(rng)) for _ in range(N_BOOT)])
        for k in point:
            row[f"{k}_lo_{level}"] = float(boot[k].quantile(0.025))
            row[f"{k}_hi_{level}"] = float(boot[k].quantile(0.975))
    for k, v in point.items():
        row[k] = v
    return row


# --------------------------------------------------------------------------- inputs
def load_tests(results: Path) -> tuple[pd.DataFrame, float, dict, FrozenCohort]:
    """Budget tests with every estimator of the protocol; squared batch scatter; data."""
    cohort = FrozenCohort.from_json(COHORT_MANIFEST)
    life, batch2 = load_budget_tests()
    life["GM_VM"] = goodman_errors(life, cohort, "von_mises")
    life["GM_AX"] = goodman_errors(life, cohort, "hydrostatic")
    rules, data = rule_errors(results, life, cohort)
    if float(np.nanmax(np.abs(rules["LODO_recomputed"] - life["LODO"]))) > 1e-5:
        raise SystemExit("LODO is not reproduced from the run")
    life["PANEL_MEDIAN"] = rules["PANEL_MEDIAN"]
    voi = pd.read_csv(INPUTS["voi_tests.csv"])[["Material", "Observation_id", "L2"]]
    life = life.merge(voi, on=["Material", "Observation_id"], how="left", validate="one_to_one")
    missing = life["L2"].isna()
    for r in life[missing].itertuples():
        comp = data[r.Material]["comps"][r.Observation_id][0]
        if abs(comp["tau_a"]) > 1e-9:
            raise SystemExit(f"GP rule missing on a test with shear ({r.Material})")
    life["GP"] = np.where(missing, life["VM"], life["L2"])
    life["gp_equals_vm_no_shear"] = missing
    k = pd.read_csv(INPUTS["ceiling_by_material.csv"]).set_index("Material")["k"]
    life["k"] = life["Material"].map(k)
    if life["k"].isna().any():
        raise SystemExit("a life dataset has no S-N exponent")
    zero = life["Class"].isin(ZERO_MEAN)
    life["SIMPLE_VM"] = np.where(zero, life["GP"], life["GM_VM"])
    life["SIMPLE_AX"] = np.where(zero, life["GP"], life["GM_AX"])
    return life.reset_index(drop=True), batch2, data, cohort


# --------------------------------------------------------------------------- D1
def calibration_types(ranking: pd.DataFrame) -> pd.DataFrame:
    """One row per criterion of the ranking: its calibration type and declared inputs."""
    of = {m: t for t, ms in CAL_TYPES.items() for m in ms}
    missing = sorted(set(ranking["Method"]) - set(of))
    extra = sorted(set(of) - set(ranking["Method"]))
    if missing or extra:
        raise SystemExit(f"classification incomplete: missing {missing}, extra {extra}")
    out = ranking[["Method", "Family", "input_classes", "fitted_constants"]].copy()
    out["cal_type"] = out["Method"].map(of)
    out["life_dependent"] = out["cal_type"] == "LD"
    out["type_rule"] = out["cal_type"].map(TYPE_NOTES)
    out["note"] = out["Method"].map(METHOD_NOTES).fillna("")
    return out.sort_values(["cal_type", "Method"]).reset_index(drop=True)


def lodo_within(cells: pd.DataFrame, methods) -> dict[str, tuple[str | None, bool]]:
    """Per life dataset: LODO pick among `methods` and whether the coverage rule was dropped.

    Same rule as `accuracy_ceiling.lodo_selection` (lowest mean z on the other datasets, coverage
    >= 75 % of the other datasets of the kind, scored on the held-out one), restricted to
    `methods`. If no criterion of the type passes the coverage rule, the rule is dropped
    (candidates scored on the held-out dataset and on at least one other).
    """
    life = cells[cells["Assessment"] == "fatigue_life"]
    mats = sorted(life["Material"].unique())
    sub = life[life["Method"].isin(methods)]
    out = {}
    for held in mats:
        others = sub[sub["Material"] != held]
        on_held = set(sub.loc[sub["Material"] == held, "Method"])
        cov = others.groupby("Method")["Material"].nunique()
        ok = set(cov[cov >= LODO_MIN_COVERAGE * (len(mats) - 1)].index) & on_held
        dropped = False
        if not ok:
            ok = set(cov[cov >= 1].index) & on_held
            dropped = True
        cand = others[others["Method"].isin(ok)]
        pick = cand.groupby("Method")["z"].mean().idxmin() if len(cand) else None
        out[held] = (pick, dropped and pick is not None)
    return out


def oracle_within(cells: pd.DataFrame, methods) -> dict[str, str | None]:
    life = cells[(cells["Assessment"] == "fatigue_life") & cells["Method"].isin(methods)]
    out = {}
    for mat in sorted(cells.loc[cells["Assessment"] == "fatigue_life", "Material"].unique()):
        g = life[life["Material"] == mat]
        out[mat] = g.loc[g["rms"].idxmin(), "Method"] if len(g) else None
    return out


def type_estimators(life: pd.DataFrame, data: dict, cells: pd.DataFrame):
    """Per-test LODO_T, PANEL_MEDIAN_T, ORACLE_T for every type; picks table; acceptance."""
    panel = fixed_panels(COHORT_DIR)["fatigue_life"]
    all_methods = sorted(set(cells["Method"]))
    picks, checks = [], {}
    lodo_all, or_all = lodo_within(cells, all_methods), oracle_within(cells, all_methods)
    primary = life.groupby("Material")[["LODO_method", "ORACLE_method"]].first()
    for mat, r in primary.iterrows():
        ok = lodo_all[mat][0] == r["LODO_method"] and or_all[mat] == r["ORACLE_method"]
        checks[f"ALL:{mat}"] = dict(
            lodo=lodo_all[mat][0], lodo_primary=r["LODO_method"], oracle=or_all[mat],
            oracle_primary=r["ORACLE_method"], ok=bool(ok),
        )  # fmt: skip
    for name, methods in TYPE_GROUPS:
        lodo, orc = lodo_within(cells, methods), oracle_within(cells, methods)
        in_panel = [m for m in panel if m in methods]
        pm_methods = in_panel if in_panel else list(methods)
        for mat in sorted(lodo):
            picks.append(
                dict(
                    cal_type=name, Material=mat, LODO_pick=lodo[mat][0],
                    coverage_rule_dropped=lodo[mat][1], ORACLE_pick=orc[mat],
                    panel_median_methods=len(in_panel) if in_panel else 0,
                    panel_median_rule="full-coverage panel" if in_panel else "type criteria "
                    "scoring the test",
                )
            )  # fmt: skip
        wides = [data[r.Material]["wide"] for r in life.itertuples()]
        life[f"LODO_{name}"] = [
            value_of(w, r.Observation_id, lodo[r.Material][0])
            for w, r in zip(wides, life.itertuples())
        ]
        life[f"ORACLE_{name}"] = [
            value_of(w, r.Observation_id, orc[r.Material]) for w, r in zip(wides, life.itertuples())
        ]
        life[f"PANEL_MEDIAN_{name}"] = [
            median_of(w, r.Observation_id, pm_methods) for w, r in zip(wides, life.itertuples())
        ]
    return life, pd.DataFrame(picks), checks


def d1_stat(cols: tuple[str, ...]):
    """RMS of every column and the paired RMS differences against GP and the simple rule."""

    def stat(a: dict, idx: np.ndarray) -> dict:
        r = {f"rms_{c}": rms(a[c][idx]) for c in cols}
        for x in ("LODO_T", "PANEL_MEDIAN_T", "ORACLE_T"):
            r[f"d_{x}_GP"] = r[f"rms_{x}"] - r["rms_GP"]
        r["d_LODO_T_SIMPLE_AX"] = r["rms_LODO_T"] - r["rms_SIMPLE_AX"]
        return r

    return stat


def d1_comparison(life: pd.DataFrame, rng) -> pd.DataFrame:
    rows = []
    base = ("VM", "GP", "GM_AX", "SIMPLE_AX", "LODO")
    for name, _ in TYPE_GROUPS:
        t = life.rename(
            columns={
                f"LODO_{name}": "LODO_T",
                f"PANEL_MEDIAN_{name}": "PANEL_MEDIAN_T",
                f"ORACLE_{name}": "ORACLE_T",
            }
        )
        cols = base + ("LODO_T", "PANEL_MEDIAN_T", "ORACLE_T")
        ok = np.isfinite(t[["LODO_T", "PANEL_MEDIAN_T", "ORACLE_T"]].to_numpy(float)).all(axis=1)
        t = t[ok]
        for set_name, classes in SETS:
            g = t[t["Class"].isin(classes)]
            if g.empty:
                continue
            arrays = {c: g[c].to_numpy(float) for c in cols}
            row = dict(
                cal_type=name, Set=set_name, label=LABELS[set_name], n=len(g),
                n_datasets=g["Material"].nunique(), datasets=";".join(sorted(g["Material"].unique())),
                n_all_tests=int(life["Class"].isin(classes).sum()),
            )  # fmt: skip
            with_intervals(
                arrays, d1_stat(cols), g["Material"].to_numpy(), g["Class"].to_numpy(), rng, row
            )
            row["LODO_T_GP_resolved"] = excludes_zero(
                row["d_LODO_T_GP_lo_ds"], row["d_LODO_T_GP_hi_ds"]
            )
            rows.append(row)
    table = pd.DataFrame(rows)
    table["reading"] = ""
    for set_name in ("IP", "OP", "zero_mean"):
        sel = table["Set"] == set_name
        ld = table[sel & (table["cal_type"] == "LD")]
        fx = table[sel & (table["cal_type"] == "FIXED")]
        if ld.empty or fx.empty:
            continue
        table.loc[sel & table["cal_type"].isin(["LD", "FIXED"]), "reading"] = d1_reading(
            ld.iloc[0], fx.iloc[0]
        )
    return table


def d1_reading(ld, fx) -> str:
    """Reading rule of D1 on a zero-mean set (LD row, FIXED row)."""
    ld_res, fx_res = bool(ld["LODO_T_GP_resolved"]), bool(fx["LODO_T_GP_resolved"])
    if ld_res and ld["d_LODO_T_GP"] <= 0 and fx_res and fx["d_LODO_T_GP"] > 0:
        return "the calibration format explains the gap"
    same_sign = np.sign(ld["d_LODO_T_GP"]) == np.sign(fx["d_LODO_T_GP"])
    if (ld_res and fx_res and same_sign) or (not ld_res and not fx_res):
        return "no evidence that the format matters"
    return "inconclusive"


# --------------------------------------------------------------------------- D2
def mde(sd: float, m: int, alpha: float = 0.05, power: float = 0.8) -> float:
    """Smallest true mean difference that a two-sided one-sample t-test detects with `power`."""
    if m < 3 or not np.isfinite(sd) or sd <= 0:
        return float("nan")
    df = m - 1
    tc = stats.t.ppf(1 - alpha / 2, df)

    def gap(nc: float) -> float:
        lower = float(np.nan_to_num(stats.nct.cdf(-tc, df, nc)))  # negligible, NaN-prone tail
        return float(stats.nct.sf(tc, df, nc)) + lower - power

    nc = optimize.brentq(gap, 1e-9, 30.0, xtol=1e-12)  # noncentrality at the target power
    return float(nc * sd / math.sqrt(m))


def d2_mde(life: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for comparison, x, ref in (
        ("LODO - VM", "LODO", "VM"),
        ("LODO - simple (axial-mean Goodman)", "LODO", "SIMPLE_AX"),
    ):
        for set_name, classes in SETS:
            g = life[life["Class"].isin(classes)]
            per = g.groupby("Material").apply(
                lambda h: pd.Series(
                    dict(
                        n=len(h),
                        rms_x=rms(h[x]),
                        rms_ref=rms(h[ref]),
                        rms_vm=rms(h["VM"]),
                    )
                ),
                include_groups=False,
            )
            d = (per["rms_x"] - per["rms_ref"]).to_numpy()
            rel = (per["rms_x"] / per["rms_ref"] - 1.0).to_numpy()
            m = d.size
            row = dict(
                Comparison=comparison, Set=set_name, label=LABELS[set_name], n=len(g),
                m_datasets=m, rms_VM=rms(g["VM"]), delta_pooled=rms(g[x]) - rms(g[ref]),
            )  # fmt: skip
            for tag, v in (("abs", d), ("rel", rel)):
                sd = float(np.std(v, ddof=1)) if m >= 2 else float("nan")
                mean = float(np.mean(v))
                e = mde(sd, m)
                p = float(stats.ttest_1samp(v, 0.0).pvalue) if m >= 2 and sd > 0 else float("nan")
                row |= {
                    f"mean_{tag}": mean,
                    f"sd_{tag}": sd,
                    f"mde_{tag}": e,
                    f"p_{tag}": p,
                    f"detectable_{tag}": bool(np.isfinite(e) and abs(mean) >= e),
                }
            row["mde_abs_pct_of_VM"] = 100.0 * row["mde_abs"] / row["rms_VM"]
            row["per_dataset_abs"] = ";".join(f"{mm}:{dd:+.4f}" for mm, dd in zip(per.index, d))
            rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- D3
def design_stat(a: dict, idx: np.ndarray) -> dict:
    e, k = a["e"][idx], a["k"][idx]
    defined = np.isfinite(e)
    e_n = np.where(defined, k * e, np.inf)  # undefined Goodman: conservative failure
    nc_load = np.where(defined, np.maximum(0.0, -e), 0.0)
    nc_life = np.where(defined, np.maximum(0.0, -k * e), 0.0)
    return dict(
        within_F2=float(np.mean(np.abs(e_n) <= LN2)),
        within_F3=float(np.mean(np.abs(e_n) <= LN3)),
        SF95_load=float(math.exp(np.quantile(nc_load, 0.95))),
        SF95_life=float(math.exp(np.quantile(nc_life, 0.95))),
        rms_load=rms(e[defined]),
        noncons_share=float(np.mean(defined & (e < 0))),
    )


def d3_design(life: pd.DataFrame, rng) -> pd.DataFrame:
    rows = []
    for set_name, classes in SETS:
        g = life[life["Class"].isin(classes)]
        for est in DESIGN_ESTIMATORS:
            arrays = dict(e=g[est].to_numpy(float), k=g["k"].to_numpy(float))
            row = dict(
                Set=set_name, label=LABELS[set_name], Estimator=est, n=len(g),
                n_datasets=g["Material"].nunique(),
                n_undefined=int((~np.isfinite(arrays["e"])).sum()),
            )  # fmt: skip
            with_intervals(
                arrays, design_stat, g["Material"].to_numpy(), g["Class"].to_numpy(), rng, row
            )
            rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- D4
def budget_shares(m: dict) -> dict:
    """Round-3 shares of M_VM: phi_ref + phi_res + phi_sel + phi_form + phi_cal = 1."""
    v = m["VM"]
    return dict(
        phi_cal=(v - m["SIMPLE"]) / v,
        phi_form=(m["SIMPLE"] - m["LODO"]) / v,
        phi_sel=(m["LODO"] - m["OR"]) / v,
        phi_res=(m["OR"] - m["REF"]) / v,
        phi_ref=m["REF"] / v,
        phi_sel_cv=(m["LODO"] - m["ORcv"]) / v,
        phi_res_cv=(m["ORcv"] - m["REF"]) / v,
        batch_line=m["BATCH"] / v,
        rms_VM=math.sqrt(v),
        rms_SIMPLE=math.sqrt(m["SIMPLE"]),
        rms_LODO=math.sqrt(m["LODO"]),
        rms_OR=math.sqrt(m["OR"]),
        rms_ORcv=math.sqrt(m["ORcv"]),
        rms_REF=math.sqrt(m["REF"]),
    )


def budget_stat(a: dict, idx: np.ndarray) -> dict:
    return budget_shares({k: float(np.mean(v[idx])) for k, v in a.items()})


def d4_budget(life: pd.DataFrame, batch2: float, rng) -> pd.DataFrame:
    rows = []
    for form, col in (("vm_mean", "SIMPLE_VM"), ("axial_mean", "SIMPLE_AX")):
        defined = np.isfinite(life[col].to_numpy(float))
        t = life[defined]
        for set_name, classes in SETS:
            g = t[t["Class"].isin(classes)]
            sq = dict(
                VM=np.square(g["VM"].to_numpy(float)),
                SIMPLE=np.square(g[col].to_numpy(float)),
                LODO=np.square(g["LODO"].to_numpy(float)),
                OR=np.square(g["ORACLE"].to_numpy(float)),
                ORcv=g["q"].to_numpy(float),
                REF=g["floor2"].to_numpy(float),
                BATCH=np.full(len(g), batch2),
            )
            zero = set(classes) <= set(ZERO_MEAN)
            row = dict(
                Set=set_name, label=LABELS[set_name], order=ORDER[set_name], goodman_form=form,
                simple_rule="GP" if zero else ("GP on IP, OP; Goodman on the mean classes"
                if set(classes) & set(ZERO_MEAN) else "Goodman"),
                n=len(g), n_datasets=g["Material"].nunique(),
                n_dropped_undefined=int(life["Class"].isin(classes).sum()) - len(g),
            )  # fmt: skip
            with_intervals(
                sq, budget_stat, g["Material"].to_numpy(), g["Class"].to_numpy(), rng, row
            )
            row["sum_shares"] = sum(
                row[k] for k in ("phi_cal", "phi_form", "phi_sel", "phi_res", "phi_ref")
            )
            row["negative_shares"] = ";".join(
                k for k in ("phi_cal", "phi_form", "phi_sel", "phi_res") if row[k] < 0
            )
            rows.append(row)
    return pd.DataFrame(rows).sort_values(["goodman_form", "order"], kind="mergesort")


def budget_checks(life: pd.DataFrame) -> dict:
    """Class RMS of the levels against the committed outputs (6 printed digits)."""
    checks = {}
    bud = pd.read_csv(INPUTS["budget_by_class.csv"]).set_index("Class")
    for cls in CLASSES + ("all_life",):
        g = life if cls == "all_life" else life[life["Class"] == cls]
        for col, ref in (("VM", "rms_VM"), ("LODO", "rms_LODO"), ("ORACLE", "rms_OR")):
            got, want = rms(g[col]), float(bud.at[cls, ref])
            checks[f"{col}:{cls}"] = dict(rms=got, reference=want, ok=six(got) == want)
    voi = pd.read_csv(INPUTS["voi_by_class.csv"])
    voi = voi[voi["Comparison"] == "L2-L1_VM"].set_index("Class")
    for cls in ZERO_MEAN:
        got, want = rms(life.loc[life["Class"] == cls, "GP"]), float(voi.at[cls, "rms_a"])
        checks[f"GP:{cls}"] = dict(rms=got, reference=want, ok=six(got) == want)
    b1 = pd.read_csv(INPUTS["b1_goodman_s1a_by_class.csv"])
    for cls in CLASSES:
        for col, rung, tests in (("GM_VM", "S1a", "S1a_defined"), ("GM_AX", "S1b", "all")):
            g = life[life["Class"] == cls]
            v = g[col].to_numpy(float)
            got = rms(v[np.isfinite(v)])
            want = float(
                b1.loc[
                    (b1["Set"] == cls) & (b1["Rung"] == rung) & (b1["Tests"] == tests), "rms_rung"
                ].iloc[0]
            )
            checks[f"{col}:{cls}"] = dict(rms=got, reference=want, ok=six(got) == want)
    return checks


# --------------------------------------------------------------------------- manifest
def _combined_sha(files: list[Path]) -> str:
    h = hashlib.sha256()
    for f in sorted(files, key=lambda p: p.as_posix()):
        h.update(f"{f.name}:{_sha256(f)}\n".encode())
    return h.hexdigest()


def write_manifest(out_dir: Path, results: Path, checks: dict) -> Path:
    run_files = sorted(results.glob("*.csv")) + sorted((results / "FatigueLimit").glob("*.csv"))
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        post_hoc=True,
        git_commit=_git_head(),
        n_boot=N_BOOT,
        seed=SEED,
        run_files=len(run_files),
        run_files_sha256=_combined_sha(run_files),
        acceptance=checks,
        all_accepted=all(v["ok"] for part in checks.values() for v in part.values()),
        inputs={name: _sha256(path) for name, path in INPUTS.items()},
        outputs={name: _sha256(out_dir / name) for name in OUTPUTS},
    )
    path = out_dir / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def check(out_dir: Path = OUT_DIR) -> list[str]:
    """Problems between the committed outputs, their inputs and the manifest (empty: intact)."""
    path = out_dir / "manifest.json"
    if not path.is_file():
        return [f"missing {path}"]
    manifest = json.loads(path.read_text(encoding="utf-8"))
    problems = [
        f"{name}: hash differs from manifest"
        for name, sha in manifest["outputs"].items()
        if not (out_dir / name).is_file() or _sha256(out_dir / name) != sha
    ]
    problems += [
        f"input {name} changed since the run"
        for name, sha in manifest["inputs"].items()
        if _sha256(INPUTS[name]) != sha
    ]
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    if not manifest["all_accepted"]:
        problems.append("an acceptance check of the protocol failed")
    return problems


# --------------------------------------------------------------------------- main
def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"round-3 design outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")

    life, batch2, data, _ = load_tests(args.results_dir)
    cells = pd.read_csv(INPUTS["cell_stats_all.csv"])
    types = calibration_types(pd.read_csv(INPUTS["ranking_all.csv"]))
    life, picks, pick_checks = type_estimators(life, data, cells)

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    checks = {"D1_all_type_reproduces_primary": pick_checks, "D4_level_rms": budget_checks(life)}
    types.to_csv(out / "d1_calibration_types.csv", **fmt)
    picks.to_csv(out / "d1_type_picks.csv", **fmt)
    d1_comparison(life, np.random.default_rng(SEED)).to_csv(out / "d1_type_comparison.csv", **fmt)
    d2_mde(life).to_csv(out / "d2_mde.csv", **fmt)
    d3_design(life, np.random.default_rng(SEED)).to_csv(out / "d3_design_numbers.csv", **fmt)
    budget = d4_budget(life, batch2, np.random.default_rng(SEED))
    budget.to_csv(out / "budget_round3_by_class.csv", **fmt)
    write_manifest(out, args.results_dir, checks)
    bad = {k: [n for n, v in part.items() if not v["ok"]] for k, part in checks.items()}
    bad = {k: v for k, v in bad.items() if v}
    print(json.dumps(bad, indent=1) if bad else "all accepted")


if __name__ == "__main__":
    main()

"""Accuracy ceiling: post hoc secondary and sensitivity analyses (S1-S4).

Implements `docs/research/accuracy-ceiling-sensitivity-protocol.md` (d163), registered before the
run and post hoc with respect to the primary protocol `accuracy-ceiling-protocol.md`.

Usage:
    uv run python examples/accuracy_ceiling_sensitivity.py <pipeline_results_dir> \
        --cohort3-dir <dir of a cohort frozen with --min-tests 3>
    uv run python examples/accuracy_ceiling_sensitivity.py --check

- S1: von Mises control with a Goodman mean-stress correction using Su only (S1a: von Mises
  mean, signed by the axial mean, no benefit from compression; S1b: hydrostatic mean of Sines);
- S2: alternative selection rules without hindsight and leakage checks;
- S3: cohort threshold min_tests = 3, and the life error instead of the load error;
- S4: oracle values below the leave-one-out floor (split-half oracle, floor uncertainty).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    COHORT_DIR,
    LODO_MIN_COVERAGE,
    _git_head,
    _life_errors,
    _limit_errors,
    _sha256,
    axial_fit,
    collect,
    fixed_panels,
    harmonic_components,
    lodo_selection,
    loo_residuals,
    rms,
    stratified_boot_diff,
    stratified_boot_rms,
    summarise,
)
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

OUT_DIR = REPO_ROOT / "examples" / "data" / "accuracy_ceiling_sensitivity"
CEILING_DIR = REPO_ROOT / "examples" / "data" / "accuracy_ceiling"
CEILING_TESTS = CEILING_DIR / "ceiling_tests.csv"
CEILING_BY_MAT = CEILING_DIR / "ceiling_by_material.csv"
PROTOCOL = REPO_ROOT / "docs" / "research" / "accuracy-ceiling-sensitivity-protocol.md"
N_BOOT = 2000
SEED = 0
N_SPLITS = 500
MIN_TORSION_FLOOR = 5  # torsion reference failures needed for a descriptive torsion floor (S4)
# S2.2: the only documented case of a method whose paper supplied a cohort dataset
# (Experimental_Data/PROVENANCE.md, section 18_Al7075_T651_Wang; references.py WANG2018)
SOURCE_PAPER_CELLS = {("WANG2018", "Al7075_T651_Wang")}
FATLIM_METHOD = "BP"  # Boehme & Papuga 2024, developed on the FatLim database
OUTPUTS = (
    "s1_mean_stress_control.csv",
    "s2_selection_by_class.csv",
    "s2_selection_picks.csv",
    "s3_min_tests3_by_class.csv",
    "s3_life_metric_by_class.csv",
    "s4_oracle_floor.csv",
)


# --------------------------------------------------------------------------- S1 controls
def goodman_amplitude(sigma_a, tau_a, sigma_m, tau_m, su, *, mean: str = "von_mises") -> float:
    """von Mises amplitude over (1 - sigma_eq,m / Su); NaN when sigma_eq,m >= Su.

    `mean` = "von_mises": sigma_eq,m = sign(sigma_m) sqrt(sigma_m^2 + 3 tau_m^2) (a mean shear
    alone counts as tensile); "hydrostatic": sigma_eq,m = sigma_m (first invariant of the mean
    stress for the axial-torsion tests of the cohort). No correction for sigma_eq,m < 0.
    """
    amp = math.sqrt(sigma_a**2 + 3.0 * tau_a**2)
    if mean == "von_mises":
        sign = -1.0 if sigma_m < 0 else 1.0
        sm = sign * math.sqrt(sigma_m**2 + 3.0 * tau_m**2)
    elif mean == "hydrostatic":
        sm = sigma_m
    else:
        raise ValueError(f"unknown mean measure {mean!r}")
    if sm <= 0.0:
        return amp
    if sm >= su:
        return float("nan")
    return amp / (1.0 - sm / su)


# --------------------------------------------------------------------------- per-test data
def _life_metric_errors(results: Path, material: str, ids: set[str]) -> pd.DataFrame:
    """Life errors ln(N_exp / N_pred): Error_ln, else ln 10 * Error_log10_native."""
    rows = []
    for path in sorted(results.glob(f"*_{material}.csv")):
        frame = pd.read_csv(path)
        if frame.empty or "Observation_id" not in frame or "Error_ln" not in frame:
            continue
        method = str(frame["Method"].iloc[0])
        if method.endswith("_ext") or str(frame["Material"].iloc[0]) != material:
            continue
        sub = frame[frame["Observation_id"].isin(ids) & (frame["Flag"] == 1)]
        e = pd.to_numeric(sub["Error_ln"], errors="coerce").to_numpy(float)
        if "Error_log10_native" in sub:
            native = pd.to_numeric(sub["Error_log10_native"], errors="coerce").to_numpy(float)
            e = np.where(np.isnan(e), math.log(10.0) * native, e)
        rows.extend((method, oid, float(v)) for oid, v in zip(sub["Observation_id"], e))
    return pd.DataFrame(rows, columns=["Method", "Observation_id", "e"])


def material_data(results: Path, cohort: FrozenCohort, ceiling: pd.DataFrame) -> dict:
    """Per material: components of the ceiling tests, reference strengths, all-method errors."""
    out = {}
    for mc in cohort.materials:
        if mc.material not in set(ceiling["Material"]):
            continue
        is_life = mc.assessment == "fatigue_life"
        block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
        index = {v["Observation_id"]: (k, c) for (k, c), v in observation_index(block).items()}
        rows = ceiling[ceiling["Material"] == mc.material]
        comps = {}
        for oid in rows["Observation_id"]:
            kind, cid = index[oid]
            case = (block["cases"] if kind == "case" else block["runouts"])[cid]
            comps[oid] = (harmonic_components(case), case["meta"]["Nf_cycles"])
        axial = [
            r.observation_id
            for r in mc.excluded_observations
            if r.loading_role == "reference_axial"
        ]
        torsion = [
            r.observation_id
            for r in mc.excluded_observations
            if r.loading_role == "reference_torsion"
        ]
        A = b = float("nan")
        Na = sa = Nt = ta = np.empty(0)
        if is_life:
            Na, sa = _reference_points(block, index, axial, "sigma_a")
            Nt, ta = _reference_points(block, index, torsion, "tau_a")
            A, b = axial_fit(Na, sa)
        ids = set(rows["Observation_id"])
        if is_life:
            err = _life_errors(results, mc.material, ids)
            life = _life_metric_errors(results, mc.material, ids)
        else:
            err = _limit_errors(
                results, mc.material, [r.observation_id for r in mc.assessed_observations]
            )
            life = pd.DataFrame(columns=["Method", "Observation_id", "e"])
        mat = block["material"]
        out[mc.material] = dict(
            assessment=mc.assessment,
            comps=comps,
            A=A,
            b=b,
            axial_N=Na,
            axial_sigma=sa,
            torsion_N=Nt,
            torsion_tau=ta,
            su=float(mat.get("Tensile_strength_MPa") or float("nan")),
            sigm1=float(mat.get("Tensile_fatigue_limit_MPa") or float("nan")),
            wide=err.pivot_table(index="Observation_id", columns="Method", values="e"),
            wide_life=(
                life.pivot_table(index="Observation_id", columns="Method", values="e")
                if len(life)
                else pd.DataFrame()
            ),
        )
    return out


def _reference_points(block, index, ids, component: str) -> tuple[np.ndarray, np.ndarray]:
    """Lives and amplitudes of the harmonic reference failures `ids` (as in the ceiling run)."""
    pts = []
    for oid in ids:
        kind, cid = index[oid]
        comp = harmonic_components(block["cases"][cid]) if kind == "case" else None
        if comp is not None:
            pts.append((block["cases"][cid]["meta"]["Nf_cycles"], comp[component]))
    return np.array([p[0] for p in pts], float), np.array([p[1] for p in pts], float)


def reference_strength(d: dict, n_exp: float) -> float:
    return d["A"] * n_exp ** d["b"] if d["assessment"] == "fatigue_life" else d["sigm1"]


# --------------------------------------------------------------------------- by-class helper
def by_class_table(tests: pd.DataFrame, estimators, diffs, rng) -> pd.DataFrame:
    """RMS with interval per estimator, and paired differences, per assessment and class."""
    rows = []
    for (kind, cls), g in tests.groupby(["Assessment", "Class"], sort=True):
        strata = g["Material"].to_numpy()
        for est in estimators:
            e = g[est].to_numpy(float)
            ok = np.isfinite(e)
            if ok.sum() < 3:
                continue
            boot = stratified_boot_rms(e[ok], strata[ok], rng)
            rows.append(
                dict(
                    Assessment=kind,
                    Class=cls,
                    Estimator=est,
                    n=int(ok.sum()),
                    n_nonfinite=int((~ok).sum()),
                    n_materials=int(np.unique(strata[ok]).size),
                    rms=rms(e[ok]),
                    lo=float(np.quantile(boot, 0.025)),
                    hi=float(np.quantile(boot, 0.975)),
                    bias=float(np.mean(e[ok])),
                )
            )
        for a, b in diffs:
            ea, eb = g[a].to_numpy(float), g[b].to_numpy(float)
            ok = np.isfinite(ea) & np.isfinite(eb)
            if ok.sum() < 3:
                continue
            boot = stratified_boot_diff(ea[ok], eb[ok], strata[ok], rng)
            rows.append(
                dict(
                    Assessment=kind,
                    Class=cls,
                    Estimator=f"{a}-{b}",
                    n=int(ok.sum()),
                    n_nonfinite=int((~ok).sum()),
                    n_materials=int(np.unique(strata[ok]).size),
                    rms=rms(ea[ok]) - rms(eb[ok]),
                    lo=float(np.quantile(boot, 0.025)),
                    hi=float(np.quantile(boot, 0.975)),
                )
            )
            rows[-1]["reading"] = reading(rows[-1]["lo"], rows[-1]["hi"])
    return pd.DataFrame(rows)


def reading(lo: float, hi: float) -> str:
    """Reading rule of the primary protocol on a difference a - b: 'lower' or 'higher' only if
    the 95 % interval excludes 0, else 'includes 0'."""
    if hi < 0.0:
        return "lower"
    if lo > 0.0:
        return "higher"
    return "includes 0"


# --------------------------------------------------------------------------- S1
def s1_mean_stress(tests: pd.DataFrame, data: dict) -> pd.DataFrame:
    gm_a, gm_b = [], []
    for r in tests.itertuples():
        d = data[r.Material]
        comp, n_exp = d["comps"][r.Observation_id]
        ref = reference_strength(d, n_exp)
        args = (comp["sigma_a"], comp["tau_a"], comp["sigma_m"], comp["tau_m"], d["su"])
        gm_a.append(math.log(goodman_amplitude(*args, mean="von_mises") / ref))
        gm_b.append(math.log(goodman_amplitude(*args, mean="hydrostatic") / ref))
    t = tests.assign(GM_VM=gm_a, GM_H=gm_b)
    rng = np.random.default_rng(SEED)
    return by_class_table(
        t,
        ("VM", "GM_VM", "GM_H", "LODO"),
        (("LODO", "GM_VM"), ("LODO", "GM_H"), ("GM_VM", "VM"), ("GM_H", "VM")),
        rng,
    )


# --------------------------------------------------------------------------- S2
def _eligible(grp: pd.DataFrame, held: str) -> tuple[pd.DataFrame, int]:
    mats = sorted(grp["Material"].unique())
    others = grp[grp["Material"] != held]
    on_held = set(grp.loc[grp["Material"] == held, "Method"])
    cov = others.groupby("Method")["Material"].nunique()
    ok = cov[cov >= LODO_MIN_COVERAGE * (len(mats) - 1)].index
    return others[others["Method"].isin(ok) & others["Method"].isin(on_held)], len(mats)


def lodo_scores(cells, *, drop_cells=frozenset(), exclude=frozenset()) -> dict[str, pd.Series]:
    """Mean z of every candidate per held-out material, ascending, under the primary LODO rule
    without the cells `drop_cells` as evidence and the (method, held-out material) pairs
    `exclude` as candidates."""
    keep = ~cells.apply(lambda r: (r["Method"], r["Material"]) in drop_cells, axis=1)
    cells = cells[keep]
    out = {}
    for _, grp in cells.groupby("Assessment"):
        for held in sorted(grp["Material"].unique()):
            cand, _ = _eligible(grp, held)
            cand = cand[~cand["Method"].apply(lambda m: (m, held) in exclude)]
            out[held] = cand.groupby("Method")["z"].mean().sort_values(kind="mergesort")
    return out


def lodo_variant(cells, *, drop_cells=frozenset(), exclude=frozenset()) -> dict[str, str]:
    """Primary LODO pick per held-out material under the variant of `lodo_scores`."""
    scores = lodo_scores(cells, drop_cells=drop_cells, exclude=exclude)
    return {held: sc.idxmin() for held, sc in scores.items()}


def median_rank_selection(cells: pd.DataFrame) -> dict[str, str]:
    """Per held-out material, the eligible method with the lowest median RMS rank elsewhere."""
    cells = cells.copy()
    cells["rank"] = cells.groupby("Material")["rms"].rank(method="average")
    out = {}
    for _, grp in cells.groupby("Assessment"):
        for held in sorted(grp["Material"].unique()):
            cand, _ = _eligible(grp, held)
            med = cand.groupby("Method")["rank"].median()
            out[held] = med.sort_values(kind="mergesort").index[0]
    return out


def family_selection(cells: pd.DataFrame, families: dict[str, str]) -> dict[str, tuple]:
    """Per held-out material, (family, its eligible methods) with the lowest mean z elsewhere."""
    out = {}
    for _, grp in cells.groupby("Assessment"):
        for held in sorted(grp["Material"].unique()):
            cand, _ = _eligible(grp, held)
            cand = cand.assign(Family=cand["Method"].map(families))
            per_method = cand.groupby(["Family", "Method"])["z"].mean().reset_index()
            fam = per_method.groupby("Family")["z"].mean().idxmin()
            out[held] = (fam, sorted(per_method.loc[per_method["Family"] == fam, "Method"]))
    return out


def s2_selection(tests: pd.DataFrame, data: dict, cells: pd.DataFrame, panels: dict):
    families = pd.read_csv(COHORT_DIR / "ranking_all.csv").set_index("Method")["Family"].to_dict()
    variants = {
        "LODO": {},
        "LODO_NOLEAK_SELECTION": dict(drop_cells=frozenset(SOURCE_PAPER_CELLS)),
        "LODO_NOLEAK_SCORING": dict(exclude=frozenset(SOURCE_PAPER_CELLS)),
        "LODO_NOLEAK_BOTH": dict(
            drop_cells=frozenset(SOURCE_PAPER_CELLS), exclude=frozenset(SOURCE_PAPER_CELLS)
        ),
        "LODO_NO_BP": dict(
            exclude=frozenset(
                (FATLIM_METHOD, m)
                for m in cells.loc[cells["Assessment"] == "fatigue_limit", "Material"].unique()
            )
        ),
    }
    scores = {rule: lodo_scores(cells, **kw) for rule, kw in variants.items()}
    rules = {rule: {h: sc.idxmin() for h, sc in sel.items()} for rule, sel in scores.items()}
    rules = {"LODO": rules["LODO"], "MEDIAN_RANK": median_rank_selection(cells)} | {
        k: v for k, v in rules.items() if k != "LODO"
    }
    fam = family_selection(cells, families)
    picks = []
    for rule, sel in rules.items():
        for mat, m in sel.items():
            row = dict(Rule=rule, Material=mat, Pick=m, Members=m)
            if rule in scores:
                sc = scores[rule][mat]
                row.update(
                    z_pick=float(sc.iloc[0]),
                    runner_up=sc.index[1] if len(sc) > 1 else "",
                    margin_z=float(sc.iloc[1] - sc.iloc[0]) if len(sc) > 1 else float("nan"),
                )
            picks.append(row)
    for mat, (f, members) in fam.items():
        picks.append(dict(Rule="FAMILY", Material=mat, Pick=f, Members=";".join(members)))
    for mat in data:
        kind = data[mat]["assessment"]
        picks.append(
            dict(Rule="PANEL_MEDIAN", Material=mat, Pick="panel", Members=";".join(panels[kind]))
        )
    cols = {}
    for rule, sel in rules.items():
        cols[rule] = [
            _value(data[r.Material]["wide"], r.Observation_id, [sel[r.Material]])
            for r in tests.itertuples()
        ]
    cols["FAMILY"] = [
        _value(data[r.Material]["wide"], r.Observation_id, fam[r.Material][1])
        for r in tests.itertuples()
    ]
    cols["PANEL_MEDIAN"] = [
        _value(data[r.Material]["wide"], r.Observation_id, panels[data[r.Material]["assessment"]])
        for r in tests.itertuples()
    ]
    t = tests.rename(columns={"LODO": "LODO_ceiling"}).assign(**cols)
    mismatch = np.nanmax(np.abs(t["LODO"] - t["LODO_ceiling"]))
    if mismatch > 1e-5:
        raise SystemExit(f"S2: LODO does not reproduce the ceiling run ({mismatch:.2e})")
    names = list(cols)
    rng = np.random.default_rng(SEED)
    table = by_class_table(t, ["VM", *names], [(n, "VM") for n in names], rng)
    return table, pd.DataFrame(picks)


def _value(wide: pd.DataFrame, oid: str, methods: list[str]) -> float:
    """Error of one method, or the median over several, on one test (NaN if absent)."""
    cols = [m for m in methods if m in wide.columns]
    if oid not in wide.index or not cols:
        return float("nan")
    vals = wide.loc[oid, cols].to_numpy(float)
    vals = vals[np.isfinite(vals)]
    if not vals.size:
        return float("nan")
    return float(vals[0]) if len(methods) == 1 else float(np.median(vals))


# --------------------------------------------------------------------------- S3
CEILING_BY_CLASS = CEILING_DIR / "ceiling_by_class.csv"


def with_primary_reading(by_class: pd.DataFrame) -> pd.DataFrame:
    """Append the primary interval of d_vs_vm, its reading and whether the reading agrees."""
    prim = pd.read_csv(CEILING_BY_CLASS)[
        ["Assessment", "Class", "Estimator", "n", "d_vs_vm_lo", "d_vs_vm_hi"]
    ].rename(columns={"n": "primary_n", "d_vs_vm_lo": "primary_d_lo", "d_vs_vm_hi": "primary_d_hi"})
    out = by_class.merge(prim, on=["Assessment", "Class", "Estimator"], how="left")
    now, before, same = [], [], []
    for r in out.itertuples():
        a = reading(r.d_vs_vm_lo, r.d_vs_vm_hi)
        b = reading(r.primary_d_lo, r.primary_d_hi) if np.isfinite(r.primary_d_lo) else None
        vm = r.Estimator == "VM"
        now.append(None if vm else a)
        before.append(None if vm else b)
        same.append(None if vm or b is None else a == b)
    out["reading"] = pd.Series(now, index=out.index, dtype=object)
    out["primary_reading"] = pd.Series(before, index=out.index, dtype=object)
    out["same_reading"] = pd.Series(same, index=out.index, dtype=object)
    return out


def s3_min_tests3(results: Path, cohort_dir: Path) -> pd.DataFrame:
    cohort = FrozenCohort.from_json(cohort_dir / "cohort_manifest.json")
    cells = pd.read_csv(cohort_dir / "cell_stats_all.csv")
    panels = fixed_panels(cohort_dir)
    panels["lodo"] = lodo_selection(cells)
    d = collect(results, cohort, cells, panels)
    by_class, _ = summarise(d["tests"], d["floors"])
    picks = (
        d["tests"].groupby("Material")["LODO_method"].first().rename("LODO_method").reset_index()
    )
    by_class["materials"] = by_class.apply(
        lambda r: ";".join(
            sorted(
                d["tests"]
                .loc[
                    (d["tests"]["Assessment"] == r["Assessment"])
                    & (d["tests"]["Class"] == r["Class"]),
                    "Material",
                ]
                .unique()
            )
        ),
        axis=1,
    )
    primary = lodo_selection(pd.read_csv(COHORT_DIR / "cell_stats_all.csv"))
    by_class["lodo_picks_changed"] = ";".join(
        f"{a}:{primary.get(a, '-')}->{b}" for a, b in picks.to_numpy() if primary.get(a) != b
    )
    return with_primary_reading(by_class)


def s3_life_metric(tests: pd.DataFrame, data: dict, panels: dict) -> pd.DataFrame:
    life = tests[tests["Assessment"] == "fatigue_life"].copy()
    load = life[["VM", "TRESCA", "LODO", "ORACLE"]].copy()
    k = life["Material"].map({m: -1.0 / d["b"] for m, d in data.items()})
    life["VM"] = k * life["VM"]
    life["TRESCA"] = k * life["TRESCA"]
    lodo, oracle, panel_cols = [], [], {f"P:{m}": [] for m in panels["fatigue_life"]}
    for r in life.itertuples():
        w = data[r.Material]["wide_life"]
        lodo.append(_value(w, r.Observation_id, [r.LODO_method]))
        oracle.append(_value(w, r.Observation_id, [r.ORACLE_method]))
        for m in panels["fatigue_life"]:
            panel_cols[f"P:{m}"].append(_value(w, r.Observation_id, [m]))
    life = life.assign(LODO=lodo, ORACLE=oracle, **panel_cols)
    est = ["VM", "TRESCA", "LODO", "ORACLE", *panel_cols]
    nonfinite = {
        (cls, c): int((~np.isfinite(g[c].to_numpy(float))).sum())
        for cls, g in life.groupby("Class")
        for c in est
    }
    for c in est:
        life[c] = life[c].where(np.isfinite(life[c].to_numpy(float)))
    by_class, _ = summarise(life, pd.DataFrame())
    by_class["n_nonfinite_estimator"] = [
        nonfinite.get((r.Class, r.Estimator), np.nan) for r in by_class.itertuples()
    ]
    by_class["n_panel_nonfinite_tests"] = [
        sum(nonfinite[(r.Class, c)] for c in panel_cols) for r in by_class.itertuples()
    ]
    # the same difference in load, on the tests that keep a finite life error: separates the
    # change of metric from the change of the tests scored
    rng = np.random.default_rng(SEED)
    same = {}
    for cls, g in life.groupby("Class", sort=True):
        strata = g["Material"].to_numpy()
        for est in ("TRESCA", "LODO", "ORACLE"):
            ok = np.isfinite(g[est].to_numpy(float))
            if ok.sum() < 3:
                continue
            e = load.loc[g.index, est].to_numpy(float)[ok]
            vm = load.loc[g.index, "VM"].to_numpy(float)[ok]
            boot = stratified_boot_diff(e, vm, strata[ok], rng)
            same[(cls, est)] = (
                rms(e) - rms(vm),
                float(np.quantile(boot, 0.025)),
                float(np.quantile(boot, 0.975)),
            )
    for j, col in enumerate(("d_vs_vm_load_same", "d_vs_vm_load_same_lo", "d_vs_vm_load_same_hi")):
        by_class[col] = [
            same.get((r.Class, r.Estimator), (np.nan,) * 3)[j] for r in by_class.itertuples()
        ]
    return with_primary_reading(by_class)


# --------------------------------------------------------------------------- S4
def s4_oracle_floor(tests: pd.DataFrame, data: dict) -> pd.DataFrame:
    by_mat = pd.read_csv(CEILING_BY_MAT)
    by_mat = by_mat[by_mat["Assessment"] == "fatigue_life"].set_index("Material")
    rng = np.random.default_rng(SEED)
    rows = []
    for mat in by_mat.index:
        d = data[mat]
        ids = tests.loc[
            (tests["Material"] == mat) & (tests["Role"] == "assessed"), "Observation_id"
        ]
        w = d["wide"].reindex(list(ids))
        w = w.loc[:, np.isfinite(w.to_numpy(float)).all(axis=0)]
        e = w.to_numpy(float)
        n = e.shape[0]
        in_half, out_half = [], []
        for _ in range(N_SPLITS):
            perm = rng.permutation(n)
            a, b = perm[: n // 2], perm[n // 2 :]
            r_a = np.sqrt(np.mean(e[a] ** 2, axis=0))
            j = int(np.argmin(r_a))
            in_half.append(r_a[j])
            out_half.append(rms(e[b, j]))
        loo = loo_residuals(d["axial_N"], d["axial_sigma"])
        if not math.isclose(rms(loo), by_mat.loc[mat, "floor_loo"], rel_tol=1e-5):
            raise SystemExit(f"S4: floor of {mat} does not reproduce the ceiling run")
        loo_t = (
            loo_residuals(d["torsion_N"], d["torsion_tau"])
            if d["torsion_N"].size >= MIN_TORSION_FLOOR
            else np.empty(0)
        )
        boot = np.array(
            [rms(loo[rng.integers(0, loo.size, loo.size)]) for _ in range(N_BOOT)], float
        )
        row = by_mat.loc[mat]
        rows.append(
            dict(
                Material=mat,
                n_assessed=n,
                n_methods_complete=e.shape[1],
                oracle_method=row["ORACLE_method"],
                rms_oracle=row["rms_ORACLE"],
                n_design=int(row["n_design"]),
                floor_loo=row["floor_loo"],
                floor_loo_lo=float(np.quantile(boot, 0.025)),
                floor_loo_hi=float(np.quantile(boot, 0.975)),
                floor_in_sample=row["floor_in_sample"],
                oracle_below_floor=bool(row["rms_ORACLE"] < row["floor_loo"]),
                split_in_half_min=float(np.mean(in_half)),
                split_out_of_half=float(np.mean(out_half)),
                split_out_of_half_q25=float(np.quantile(out_half, 0.25)),
                split_out_of_half_q75=float(np.quantile(out_half, 0.75)),
                selection_optimism=float(np.mean(out_half) - np.mean(in_half)),
                out_of_half_below_floor_ci=bool(np.mean(out_half) < np.quantile(boot, 0.025)),
                n_torsion_ref=int(d["torsion_N"].size),
                floor_torsion_loo=rms(loo_t) if loo_t.size else float("nan"),
                assessed_classes=";".join(
                    f"{c}:{n}"
                    for c, n in tests.loc[
                        (tests["Material"] == mat) & (tests["Role"] == "assessed"), "Class"
                    ]
                    .value_counts()
                    .sort_index()
                    .items()
                ),
            )
        )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- manifest
def write_manifest(out_dir: Path, cohort: FrozenCohort, extra: dict) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        post_hoc=True,
        cohort_id=cohort.cohort_id,
        cohort_manifest_sha256=_sha256(COHORT_DIR / "cohort_manifest.json"),
        ceiling_tests_sha256=_sha256(CEILING_TESTS),
        ceiling_by_material_sha256=_sha256(CEILING_BY_MAT),
        git_commit=_git_head(),
        implementation_revision=IMPLEMENTATION_REVISION,
        n_boot=N_BOOT,
        n_splits=N_SPLITS,
        seed=SEED,
        **extra,
        outputs={name: _sha256(out_dir / name) for name in OUTPUTS},
    )
    path = out_dir / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def check(out_dir: Path = OUT_DIR) -> list[str]:
    """Problems between the committed outputs and their manifest (empty list: intact)."""
    path = out_dir / "manifest.json"
    if not path.is_file():
        return [f"missing {path}"]
    manifest = json.loads(path.read_text(encoding="utf-8"))
    problems = [
        f"{name}: hash differs from manifest"
        for name, sha in manifest["outputs"].items()
        if not (out_dir / name).is_file() or _sha256(out_dir / name) != sha
    ]
    for key, file in (
        ("cohort_manifest_sha256", COHORT_DIR / "cohort_manifest.json"),
        ("ceiling_tests_sha256", CEILING_TESTS),
        ("ceiling_by_material_sha256", CEILING_BY_MAT),
    ):
        if _sha256(file) != manifest[key]:
            problems.append(f"{file.name} changed since the run")
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--cohort3-dir", type=Path, help="cohort frozen with --min-tests 3")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"sensitivity outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None or args.cohort3_dir is None:
        parser.error("results_dir and --cohort3-dir are required unless --check is passed")

    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    cells = pd.read_csv(COHORT_DIR / "cell_stats_all.csv")
    panels = fixed_panels(COHORT_DIR)
    tests = pd.read_csv(CEILING_TESTS)
    data = material_data(args.results_dir, cohort, tests)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    s1 = s1_mean_stress(tests, data)
    s1.to_csv(out / "s1_mean_stress_control.csv", **fmt)
    s2, picks = s2_selection(tests, data, cells, panels)
    s2.to_csv(out / "s2_selection_by_class.csv", **fmt)
    picks.to_csv(out / "s2_selection_picks.csv", index=False, float_format="%.6g")
    s3a = s3_min_tests3(args.results_dir, args.cohort3_dir)
    s3a.to_csv(out / "s3_min_tests3_by_class.csv", **fmt)
    s3b = s3_life_metric(tests, data, panels)
    s3b.to_csv(out / "s3_life_metric_by_class.csv", **fmt)
    s4 = s4_oracle_floor(tests, data)
    s4.to_csv(out / "s4_oracle_floor.csv", **fmt)
    cohort3 = args.cohort3_dir / "cohort_manifest.json"
    write_manifest(
        out,
        cohort,
        dict(
            cohort3_command=(
                "uv run python examples/freeze_v15_cohort.py <pipeline_results_dir> "
                "--cohort-id v15b_min3 --min-tests 3 --out-dir <scratch>"
            ),
            cohort3_manifest_sha256=_sha256(cohort3),
            cohort3_materials=[
                m.material
                for m in FrozenCohort.from_json(cohort3).materials
                if m.cohort_status == "included"
            ],
        ),
    )
    with pd.option_context("display.width", 200, "display.max_rows", 500):
        for name, t in (("S1", s1), ("S2", s2), ("S4", s4)):
            print(name)
            print(t.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()

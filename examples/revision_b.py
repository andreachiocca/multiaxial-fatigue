"""Revision analyses B of the accuracy-ceiling article (post hoc, d163).

Implements `docs/research/revision-b-protocol.md`, registered after the review of 22 December
2026 and before this script was run. Every analysis is post hoc; no primary output is changed.

Usage:
    uv run python examples/revision_b.py <pipeline_results_dir>
    uv run python examples/revision_b.py --check

- B1: error budget with the Goodman rung in its primary form S1a, next to S1b;
- B2: robustness of the budget: pooled sets, hindsight-free rules, residual above the floor,
  batch scale;
- B3: zero-mean classes, the quadratic L2 probe as a rung between von Mises and LODO;
- B4: common mode of the best method against the von Mises control;
- B5: cross-batch transfer by design -> target pair;
- B6: dataset inclusion audit.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    COHORT_DIR,
    axial_fit,
    fixed_panels,
    harmonic_components,
    lodo_selection,
)
from examples.accuracy_ceiling_sensitivity import (  # noqa: E402
    family_selection,
    goodman_amplitude,
    material_data,
    median_rank_selection,
)
from examples.error_budget import CLASSES, N_BOOT, SEED  # noqa: E402
from examples.error_budget_goodman import load_budget_tests  # noqa: E402
from examples.homepage_data import RANKING_MATERIALS  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

DATA = REPO_ROOT / "examples" / "data"
OUT_DIR = DATA / "revision_b"
PROTOCOL = REPO_ROOT / "docs" / "research" / "revision-b-protocol.md"
CEILING_DIR = DATA / "accuracy_ceiling"
SENS_DIR = DATA / "accuracy_ceiling_sensitivity"
VOI_DIR = DATA / "value_of_information"
BATCH_DIR = DATA / "batch_comparison" / "42CrMo4"
COHORT_MANIFEST = COHORT_DIR / "cohort_manifest.json"
INPUTS = {
    "ceiling_tests.csv": CEILING_DIR / "ceiling_tests.csv",
    "ceiling_by_material.csv": CEILING_DIR / "ceiling_by_material.csv",
    "ceiling_log.csv": CEILING_DIR / "ceiling_log.csv",
    "ceiling_manifest.json": CEILING_DIR / "manifest.json",
    "common_mode_tests.csv": CEILING_DIR / "common_mode_tests.csv",
    "common_mode_summary.csv": CEILING_DIR / "common_mode_summary.csv",
    "cv_oracle_tests.csv": DATA / "error_budget" / "cv_oracle_tests.csv",
    "s1_mean_stress_control.csv": SENS_DIR / "s1_mean_stress_control.csv",
    "s2_selection_by_class.csv": SENS_DIR / "s2_selection_by_class.csv",
    "voi_tests.csv": VOI_DIR / "voi_tests.csv",
    "voi_by_class.csv": VOI_DIR / "voi_by_class.csv",
    "voi_cross_batch.csv": VOI_DIR / "voi_cross_batch.csv",
    "voi_cross_batch_summary.csv": VOI_DIR / "voi_cross_batch_summary.csv",
    "own_offsets.csv": BATCH_DIR / "own_offsets.csv",
    "reference_series.csv": BATCH_DIR / "reference_series.csv",
    "cohort_manifest.json": COHORT_MANIFEST,
    "cohort_coverage.csv": COHORT_DIR / "cohort_coverage.csv",
    "cell_stats_all.csv": COHORT_DIR / "cell_stats_all.csv",
    "ranking_all.csv": COHORT_DIR / "ranking_all.csv",
}
OUTPUTS = (
    "b1_goodman_s1a_by_class.csv",
    "b2_pooled_sets.csv",
    "b2_rules_by_set.csv",
    "b2_floor_by_set.csv",
    "b2_batch_scale.csv",
    "b2_batch_variant_by_set.csv",
    "b3_torsion_probe_by_set.csv",
    "b4_common_mode_vs_vm.csv",
    "b5_cross_batch_pairs.csv",
    "b5_cross_batch_pooled.csv",
    "b6_dataset_flow.csv",
    "b6_lodo_without_unscored.csv",
)
POOLED_SETS = (
    ("all_life", CLASSES),
    ("no_Umean", ("Tmean", "IP", "OP", "IPm", "OPm")),
    ("zero_mean", ("IP", "OP")),
    ("mean_multiaxial", ("Tmean", "IPm", "OPm")),
)
SETS = tuple((c, (c,)) for c in CLASSES) + POOLED_SETS
ZERO_MEAN_SETS = (("IP", ("IP",)), ("OP", ("OP",)), ("zero_mean", ("IP", "OP")))
RULES = ("LODO", "PANEL_MEDIAN", "MEDIAN_RANK", "FAMILY")
AL7075 = ("Al7075_T6", "Al7075_T651_Wang", "Al7075_T651_Karolczuk")
BEST = "MSWT"  # best method of the top-half common-mode panel (common_mode_targets.csv)

# Reasons of B6 that are recorded in prose only (source in brackets).
WORKBOOK_NOTES = {
    "En3B": "only notched observations in the revised file; outside the plain-specimen scope "
    "(docs/audit-checkpoint.md, scientific limitations)",
    "GJS600": "only notched observations in the revised file; outside the plain-specimen scope "
    "(docs/audit-checkpoint.md, scientific limitations)",
    "GGG60": "under review: axial amplitudes about twice the Summary limit "
    "(cohort_manifest.json under_review_materials; d110, issue #24)",
    "AISI316L_Braun": "Braun et al. 2024 rows split from 8_AISI316L (d160): plain R = 0 tests, "
    "no R = -1 limits, no Su/Sy, no E/nu; not in the ranking set",
    "AISI316L": "listed as included in cohort_manifest.json, but no method scored it: the axial "
    "R = -1 master curve is not identifiable (slope not distinct from 0; run report), so the "
    "coverage table excludes it (fewer than 2 methods scored) and it has no cell statistics",
    "25CrMo4": "all 11 limit states carry a radial (hoop) stress: class 'other' in the ceiling "
    "run, none scored; the dataset still enters the LODO evidence (cell_stats_all.csv)",
    "34Cr4_FKM105": "11 of 15 limit states carry a radial stress (class 'other'); 4 scored, "
    "below the 5-test rule applied at the cohort freeze",
    "Al6082_T6_Susmel": "the 8 torsion tests are design rows of every method (d156: Taum1 is "
    "fitted on them), so they give no calibration residual (ceiling_log dropped_missing = 8)",
}


# --------------------------------------------------------------------------- small helpers
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def _value(wide: pd.DataFrame, oid: str, methods: list[str]) -> float:
    """Error of one method, or the median over several, on one test (NaN if absent).

    Same rule as `_value` of `examples/accuracy_ceiling_sensitivity.py` (S2), repeated here so
    that no private symbol is imported across modules (tests/test_fatpy.py).
    """
    cols = [m for m in methods if m in wide.columns]
    if oid not in wide.index or not cols:
        return float("nan")
    vals = wide.loc[oid, cols].to_numpy(float)
    vals = vals[np.isfinite(vals)]
    if not vals.size:
        return float("nan")
    return float(vals[0]) if len(methods) == 1 else float(np.median(vals))


def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x))) if x.size else float("nan")


def six(x: float) -> float:
    """A number rounded to the 6 significant digits of the committed CSV files."""
    return float(f"{x:.6g}")


def stratified_indices(strata: np.ndarray, rng) -> np.ndarray:
    """One bootstrap draw: resample tests within each stratum (material)."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    return np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])


def excludes_zero(lo: float, hi: float) -> bool:
    return bool((lo > 0 and hi > 0) or (lo < 0 and hi < 0))


# --------------------------------------------------------------------------- ladders
def mean_levels(sq: dict[str, np.ndarray]) -> dict[str, float]:
    """M_k = mean over the tests of the squared error (or squared scale) column k."""
    return {f"M_{k}": float(np.mean(v)) for k, v in sq.items()}


def base_shares(m: dict, sel: str = "LODO") -> dict[str, float]:
    """Shares of the primary ladder (with selection rule `sel`), of A1 and of the floor ladder.

    P + H + R + B + F = 1, P + H_cv + R_cv + B + F = 1, P + H + R_F + F = 1, with
    R_F = R + B the residual of the oracle above the floor.
    """
    v, x = m["M_VM"], m[f"M_{sel}"]
    return dict(
        P=(v - x) / v,
        H=(x - m["M_OR"]) / v,
        H_cv=(x - m["M_ORcv"]) / v,
        R=(m["M_OR"] - m["M_B"]) / v,
        R_cv=(m["M_ORcv"] - m["M_B"]) / v,
        B=(m["M_B"] - m["M_F"]) / v,
        F=m["M_F"] / v,
        R_F=(m["M_OR"] - m["M_F"]) / v,
        R_F_cv=(m["M_ORcv"] - m["M_F"]) / v,
    )


def rung_shares(m: dict, rung: str) -> dict[str, float]:
    """A2 ladder with a mean-stress rung: M (correction) + P' (criteria beyond it) = P."""
    v = m["M_VM"]
    return base_shares(m) | dict(
        M=(v - m[f"M_{rung}"]) / v, P_prime=(m[f"M_{rung}"] - m["M_LODO"]) / v
    )


def probe_shares(m: dict) -> dict[str, float]:
    """B3 ladder VM -> L2 -> LODO -> ORACLE -> F: T + C = P."""
    v = m["M_VM"]
    return base_shares(m) | dict(
        T=(v - m["M_L2"]) / v,
        C=(m["M_L2"] - m["M_LODO"]) / v,
        G_L2=(m["M_L2"] - m["M_OR"]) / v,
        C_panel=(m["M_L2"] - m["M_PANEL_MEDIAN"]) / v,
        P_panel=(v - m["M_PANEL_MEDIAN"]) / v,
    )


def squared(g: pd.DataFrame, errors: tuple[str, ...]) -> dict[str, np.ndarray]:
    """Squared per-test columns of a set: errors, q (already squared), floor and batch scale."""
    out = {k: np.square(g[k].to_numpy(float)) for k in errors}
    out["OR"] = np.square(g["ORACLE"].to_numpy(float))
    out["ORcv"] = g["q"].to_numpy(float)
    out["F"] = g["floor2"].to_numpy(float)
    out["B"] = g["batch2"].to_numpy(float)
    return out


def budget_rows(life, sets, errors, shares_fn, rng, extra=None) -> list[dict]:
    """Point shares and 95 % stratified-bootstrap intervals of `shares_fn` on each set."""
    rows = []
    for name, classes in sets:
        g = life[life["Class"].isin(classes)]
        sq = squared(g, errors)
        point = mean_levels(sq)
        shares = shares_fn(point)
        strata = g["Material"].to_numpy()
        draws = []
        for _ in range(N_BOOT):
            idx = stratified_indices(strata, rng)
            draws.append(shares_fn(mean_levels({k: v[idx] for k, v in sq.items()})))
        bt = pd.DataFrame(draws)
        row = dict(Set=name, n=len(g), n_materials=g["Material"].nunique(), **(extra or {}))
        row |= {f"rms_{k[2:]}": math.sqrt(v) for k, v in point.items()}
        for k, v in shares.items():
            row[k] = v
            row[f"{k}_lo"] = float(bt[k].quantile(0.025))
            row[f"{k}_hi"] = float(bt[k].quantile(0.975))
        rows.append(row)
    return rows


# --------------------------------------------------------------------------- inputs
def goodman_errors(life: pd.DataFrame, cohort: FrozenCohort, mean: str) -> pd.Series:
    """Per-test ln(sigma_GM / sigma_fit(N_exp)) of a Goodman control (as in S1 and A2)."""
    out = pd.Series(np.nan, index=life.index)
    for mc in cohort.materials:
        rows = life[life["Material"] == mc.material]
        if rows.empty:
            continue
        block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
        index = {v["Observation_id"]: (k, c) for (k, c), v in observation_index(block).items()}
        pts = []
        for r in mc.excluded_observations:
            if r.loading_role != "reference_axial":
                continue
            kind, cid = index[r.observation_id]
            comp = harmonic_components(block["cases"][cid]) if kind == "case" else None
            if comp is not None:
                pts.append((block["cases"][cid]["meta"]["Nf_cycles"], comp["sigma_a"]))
        A, b = axial_fit(np.array([p[0] for p in pts], float), np.array([p[1] for p in pts]))
        su = float(block["material"].get("Tensile_strength_MPa") or float("nan"))
        for i, oid in zip(rows.index, rows["Observation_id"]):
            kind, cid = index[oid]
            case = (block["cases"] if kind == "case" else block["runouts"])[cid]
            comp = harmonic_components(case)
            amp = goodman_amplitude(
                comp["sigma_a"], comp["tau_a"], comp["sigma_m"], comp["tau_m"], su, mean=mean
            )
            out[i] = math.log(amp / (A * case["meta"]["Nf_cycles"] ** b))
    return out


def rule_errors(
    results: Path, life: pd.DataFrame, cohort: FrozenCohort
) -> tuple[pd.DataFrame, dict]:
    """Per-test errors of the hindsight-free rules of S2.1 on the budget tests."""
    cells = pd.read_csv(COHORT_DIR / "cell_stats_all.csv")
    families = pd.read_csv(COHORT_DIR / "ranking_all.csv").set_index("Method")["Family"].to_dict()
    panels = fixed_panels(COHORT_DIR)
    ceiling = pd.read_csv(CEILING_DIR / "ceiling_tests.csv")
    data = material_data(results, cohort, ceiling)
    med = median_rank_selection(cells)
    fam = family_selection(cells, families)
    out = pd.DataFrame(index=life.index)
    out["LODO_recomputed"] = [
        _value(data[r.Material]["wide"], r.Observation_id, [r.LODO_method])
        for r in life.itertuples()
    ]
    out["PANEL_MEDIAN"] = [
        _value(data[r.Material]["wide"], r.Observation_id, panels["fatigue_life"])
        for r in life.itertuples()
    ]
    out["MEDIAN_RANK"] = [
        _value(data[r.Material]["wide"], r.Observation_id, [med[r.Material]])
        for r in life.itertuples()
    ]
    out["FAMILY"] = [
        _value(data[r.Material]["wide"], r.Observation_id, fam[r.Material][1])
        for r in life.itertuples()
    ]
    return out, data


# --------------------------------------------------------------------------- B1
def b1_goodman(life: pd.DataFrame, rng) -> tuple[pd.DataFrame, dict]:
    defined = life[np.isfinite(life["S1a"])]
    rows = []
    for rung, tests, label in (
        ("S1a", defined, "S1a_defined"),
        ("S1b", defined, "S1a_defined"),
        ("S1b", life, "all"),
    ):
        n_undef = {
            name: int((~np.isfinite(life.loc[life["Class"].isin(cl), "S1a"])).sum())
            for name, cl in SETS
        }
        part = budget_rows(
            tests,
            SETS,
            ("VM", rung, "LODO"),
            lambda m, r=rung: rung_shares(m, r),
            rng,
            extra=dict(Rung=rung, Tests=label),
        )
        for row in part:
            row["n_undefined_S1a"] = n_undef[row["Set"]] if label == "S1a_defined" else 0
            row["rms_rung"] = row.pop(f"rms_{rung}")
            row["reading"] = a2_reading(row)
        rows += part
    table = pd.DataFrame(rows)
    # acceptance: class RMS against the sensitivity run (6 printed digits, same n)
    s1 = pd.read_csv(SENS_DIR / "s1_mean_stress_control.csv")
    s1 = s1[s1["Assessment"] == "fatigue_life"].set_index(["Class", "Estimator"])
    checks = {}
    for cls in CLASSES:
        for rung, est, label in (("S1a", "GM_VM", "S1a_defined"), ("S1b", "GM_H", "all")):
            r = table[(table["Set"] == cls) & (table["Rung"] == rung) & (table["Tests"] == label)]
            got, n = float(r["rms_rung"].iloc[0]), int(r["n"].iloc[0])
            ref = s1.loc[(cls, est)]
            checks[f"{rung}:{cls}"] = dict(
                rms=got, reference=float(ref["rms"]), n=n, n_reference=int(ref["n"]),
                ok=bool(six(got) == float(ref["rms"]) and n == int(ref["n"])),
            )  # fmt: skip
    return table, checks


def a2_reading(row: dict) -> str:
    if excludes_zero(row["P_prime_lo"], row["P_prime_hi"]) and row["P_prime"] > 0:
        return "multiaxial physics beyond the correction"
    if (
        not excludes_zero(row["P_prime_lo"], row["P_prime_hi"])
        and excludes_zero(row["M_lo"], row["M_hi"])
        and row["M"] > 0
    ):
        return "physics share is a mean-stress correction"
    return "neither"


# --------------------------------------------------------------------------- B2
def b2_pooled(life: pd.DataFrame, rng) -> pd.DataFrame:
    rows = budget_rows(life, SETS, ("VM", "S1b", "LODO"), lambda m: rung_shares(m, "S1b"), rng)
    return pd.DataFrame(rows)


def b2_rules(life: pd.DataFrame, rng) -> tuple[pd.DataFrame, dict]:
    rows = []
    for rule in RULES:
        rows += budget_rows(
            life,
            SETS,
            ("VM", rule),
            lambda m, r=rule: base_shares(m, r),
            rng,
            extra=dict(Rule=rule),
        )
    table = pd.DataFrame(rows)
    table = table.rename(columns={f"rms_{r}": f"rms_rule_{r}" for r in RULES})
    table["rms_rule"] = [r[f"rms_rule_{r['Rule']}"] for _, r in table.iterrows()]
    table = table.drop(columns=[f"rms_rule_{r}" for r in RULES])
    s2 = pd.read_csv(SENS_DIR / "s2_selection_by_class.csv")
    s2 = s2[s2["Assessment"] == "fatigue_life"].set_index(["Class", "Estimator"])
    checks = {}
    for rule in RULES:
        for cls in CLASSES:
            got = float(
                table.loc[(table["Rule"] == rule) & (table["Set"] == cls), "rms_rule"].iloc[0]
            )
            ref = float(s2.loc[(cls, rule), "rms"])
            checks[f"{rule}:{cls}"] = dict(rms=got, reference=ref, ok=bool(six(got) == ref))
    return table, checks


def b2_floor(life: pd.DataFrame, rng) -> pd.DataFrame:
    rows = budget_rows(life, SETS, ("VM", "LODO"), base_shares, rng)
    keep = ["Set", "n", "n_materials", "rms_VM", "rms_LODO", "rms_OR", "rms_ORcv", "rms_F", "rms_B"]
    shares = ("P", "H", "H_cv", "R_F", "R_F_cv", "F", "B", "R", "R_cv")
    cols = keep + [f"{s}{x}" for s in shares for x in ("", "_lo", "_hi")]
    return pd.DataFrame(rows)[cols]


def two_way_offsets(data: dict, tests: pd.DataFrame, batches, panel) -> pd.DataFrame:
    """Batch offsets of the additive model on cell means (method x batch), per shared class."""
    rows = []
    assessed = tests[(tests["Role"] == "assessed") & tests["Material"].isin(batches)]
    for cls, g in assessed.groupby("Class", sort=True):
        present = sorted(g["Material"].unique())
        if len(present) < 2:
            continue
        cells = {}
        for b in present:
            ids = list(g.loc[g["Material"] == b, "Observation_id"])
            wide = data[b]["wide"].reindex(ids)
            cells[b] = wide
        methods = [
            m
            for m in panel
            if all(
                m in w.columns and np.isfinite(w[m].to_numpy(float)).all() for w in cells.values()
            )
        ]
        means = np.array([[cells[b][m].mean() for m in methods] for b in present])  # batch x m
        batch_mean = means.mean(axis=1)
        offsets = batch_mean - batch_mean.mean()
        for b, off in zip(present, offsets):
            rows.append(
                dict(
                    kind="offset", estimate="Al7075 two-way", family="Al7075", Path=cls,
                    batches="+".join(present), Batch=b, n=int((g["Material"] == b).sum()),
                    n_methods=len(methods), offset=float(off),
                )
            )  # fmt: skip
    return pd.DataFrame(rows)


def b2_batch_scale(data: dict, primary_scale: float) -> pd.DataFrame:
    own = pd.read_csv(BATCH_DIR / "own_offsets.csv")
    tests = pd.read_csv(CEILING_DIR / "ceiling_tests.csv")
    panel = fixed_panels(COHORT_DIR)["fatigue_life"]
    al = two_way_offsets(data, tests, AL7075, panel)
    est = [
        ("42CrMo4 primary (22 rows, paths A, T, AT-IP, AT-NP)", "42CrMo4", own),
        (
            "42CrMo4 multiaxial paths only (AT-IP, AT-NP)",
            "42CrMo4",
            own[own["Path"].isin(["AT-IP", "AT-NP"])],
        ),
        (
            "42CrMo4 three-batch rows only (A, T)",
            "42CrMo4",
            own[own["batches"].str.count(r"\+") == 2],
        ),
        ("Al7075 two-way (T6 with T651 batches)", "Al7075", al),
    ]
    rows = [
        dict(kind="estimate", estimate=name, family=fam, n_rows=len(t), s_B=rms(t["offset"]))
        for name, fam, t in est
    ]
    rows.append(
        dict(
            kind="estimate", estimate="Ti6Al4V: no second batch with assessed tests",
            family="Ti6Al4V", n_rows=0, s_B=float("nan"),
        )
    )  # fmt: skip
    table = pd.concat([pd.DataFrame(rows), al], ignore_index=True)
    if not math.isclose(rows[0]["s_B"], primary_scale, rel_tol=1e-9):
        raise SystemExit("B2(iv): the primary batch scale is not reproduced")
    return table


def b2_batch_variant(life: pd.DataFrame, scales: pd.DataFrame, rng) -> pd.DataFrame:
    est = scales[scales["kind"] == "estimate"].set_index("estimate")["s_B"]
    s_steel = float(est.iloc[0])
    s_al = float(est["Al7075 two-way (T6 with T651 batches)"])
    variant = life.assign(
        batch2=np.where(life["Material"].isin(AL7075), s_al**2, s_steel**2).astype(float)
    )
    rows = budget_rows(variant, SETS, ("VM", "LODO"), base_shares, rng)
    keep = ["Set", "n", "rms_B"] + [
        f"{s}{x}" for s in ("R", "B", "R_F") for x in ("", "_lo", "_hi")
    ]
    return pd.DataFrame(rows)[keep]


# --------------------------------------------------------------------------- B3
def b3_probe(life: pd.DataFrame, rng) -> tuple[pd.DataFrame, dict]:
    voi = pd.read_csv(VOI_DIR / "voi_tests.csv")[["Material", "Observation_id", "L2"]]
    z = life[life["Class"].isin(["IP", "OP"])].merge(
        voi, on=["Material", "Observation_id"], how="left", validate="one_to_one"
    )
    if z["L2"].isna().any():
        raise SystemExit("B3: a zero-mean budget test has no L2 error")
    rows = budget_rows(z, ZERO_MEAN_SETS, ("VM", "L2", "LODO", "PANEL_MEDIAN"), probe_shares, rng)
    for row in rows:
        row["reading_C"] = (
            "criteria add beyond the torsion data"
            if row["C_lo"] > 0
            else "gain of the criteria reproduced by the torsion data"
        )
        row["probe_reaches_oracle"] = not excludes_zero(row["G_L2_lo"], row["G_L2_hi"])
    table = pd.DataFrame(rows)
    vb = pd.read_csv(VOI_DIR / "voi_by_class.csv")
    vb = vb[vb["Comparison"] == "L2-L1_VM"].set_index("Class")
    checks = {}
    for cls in ("IP", "OP"):
        got = float(table.loc[table["Set"] == cls, "rms_L2"].iloc[0])
        ref = float(vb.at[cls, "rms_a"])
        checks[cls] = dict(rms=got, reference=ref, ok=bool(six(got) == ref))
    return table, checks


# --------------------------------------------------------------------------- B4
def _centre(x: np.ndarray, groups: np.ndarray) -> np.ndarray:
    out = np.array(x, float, copy=True)
    for g in np.unique(groups):
        out[groups == g] -= out[groups == g].mean()
    return out


def r2(y: np.ndarray, *xs: np.ndarray) -> float:
    """R^2 of the least-squares regression of y on xs with an intercept."""
    X = np.column_stack([np.ones_like(y), *xs])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    return float(1.0 - np.sum(res**2) / np.sum((y - y.mean()) ** 2))


def cm_stats(y, v, c, call) -> dict[str, float]:
    r_v, r_c, r_vc = r2(y, v), r2(y, c), r2(y, v, c)
    return dict(
        r2_best_on_vm=r_v,
        r2_best_on_cm=r_c,
        r2_best_on_vm_and_cm=r_vc,
        partial_r2_cm_given_vm=(r_vc - r_v) / (1.0 - r_v),
        partial_r2_vm_given_cm=(r_vc - r_c) / (1.0 - r_c),
        r2_cm_on_vm=r2(c, v),
        r2_vm_on_panel_mean=r2(v, call),
    )


def b4_common_mode(rng) -> tuple[pd.DataFrame, dict]:
    t = pd.read_csv(CEILING_DIR / "common_mode_tests.csv")
    groups = t["Material"].to_numpy()
    cols = [t[k].to_numpy(float) for k in (BEST, "VM", "common_mode_without_best")]
    cols.append(t["common_mode_all"].to_numpy(float))
    rows = []
    for scope in ("pooled", "within"):
        arr = cols if scope == "pooled" else [_centre(x, groups) for x in cols]
        point = cm_stats(*arr)
        draws = []
        for _ in range(N_BOOT):
            idx = stratified_indices(groups, rng)
            a = [x[idx] for x in cols]
            if scope == "within":
                a = [_centre(x, groups[idx]) for x in a]
            draws.append(cm_stats(*a))
        bt = pd.DataFrame(draws)
        for k, v in point.items():
            rows.append(
                dict(
                    scope=scope, Class="all", statistic=k, value=v, n=len(t),
                    lo=float(bt[k].quantile(0.025)), hi=float(bt[k].quantile(0.975)),
                )
            )  # fmt: skip
    for cls in CLASSES:
        m = (t["Class"] == cls).to_numpy()
        for k, v in cm_stats(*(x[m] for x in cols)).items():
            rows.append(dict(scope="pooled", Class=cls, statistic=k, value=v, n=int(m.sum())))
    table = pd.DataFrame(rows)
    ref = pd.read_csv(CEILING_DIR / "common_mode_summary.csv")
    ref = ref[ref["panel"] == "top_half"].set_index("statistic")["value"]
    got = table[(table["scope"] == "pooled") & (table["Class"] == "all")].set_index("statistic")
    checks = {
        "r2_best_pooled": dict(
            value=float(got.at["r2_best_on_cm", "value"]),
            reference=float(ref["r2_best_pooled"]),
        ),
        "r2_vm_pooled": dict(
            value=float(got.at["r2_vm_on_panel_mean", "value"]),
            reference=float(ref["r2_vm_pooled"]),
        ),
    }
    for v in checks.values():
        v["ok"] = bool(six(v["value"]) == v["reference"])
    return table, checks


# --------------------------------------------------------------------------- B5
def _panel_point(cb: pd.DataFrame, panel: list[str]) -> dict:
    """RMS own / transfer / transfer + Su per method on the rows of `cb`, and panel medians."""
    per = {}
    for m, g in cb.groupby("Method"):
        ok = np.isfinite(g["e_own"]) & np.isfinite(g["e_transfer"])
        per[m] = {s: rms(g.loc[ok, f"e_{s}"]) for s in ("own", "transfer", "transfer_su")}
    pm = [m for m in panel if m in per]
    med = {s: float(np.median([per[m][s] for m in pm])) for s in ("own", "transfer", "transfer_su")}
    d_tr = float(np.median([per[m]["transfer"] - per[m]["own"] for m in pm]))
    d_su = float(np.median([per[m]["transfer_su"] - per[m]["transfer"] for m in pm]))
    frac = [
        (per[m]["transfer"] - per[m]["transfer_su"]) / (per[m]["transfer"] - per[m]["own"])
        for m in pm
    ]
    # the per-test median criterion of the panel
    wide = {
        s: cb[cb["Method"].isin(pm)].pivot_table(
            index=["Design", "Observation_id"], columns="Method", values=f"e_{s}"
        )
        for s in ("own", "transfer", "transfer_su")
    }
    mc = {s: rms(np.median(w.to_numpy(float), axis=1)) for s, w in wide.items()}
    out = dict(
        n_predictions=int(len(cb[cb["Method"] == pm[0]])),
        n_unique_tests=int(cb["Observation_id"].nunique()),
        n_methods=len(pm),
        rms_own=med["own"],
        rms_transfer=med["transfer"],
        rms_transfer_su=med["transfer_su"],
        penalty=d_tr,
        su_change=d_su,
        ratio_of_medians=-d_su / d_tr if d_tr else float("nan"),
        median_of_ratios=float(np.median(frac)),
        median_criterion_rms_own=mc["own"],
        median_criterion_rms_transfer=mc["transfer"],
        median_criterion_rms_transfer_su=mc["transfer_su"],
        median_criterion_penalty=mc["transfer"] - mc["own"],
        median_criterion_su_change=mc["transfer_su"] - mc["transfer"],
    )
    if "VM" in per:
        vm = per["VM"]
        out |= dict(
            vm_rms_own=vm["own"],
            vm_rms_transfer=vm["transfer"],
            vm_rms_transfer_su=vm["transfer_su"],
            vm_penalty=vm["transfer"] - vm["own"],
            vm_su_change=vm["transfer_su"] - vm["transfer"],
        )
    return out


def b5_cross_batch(rng) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    cb = pd.read_csv(VOI_DIR / "voi_cross_batch.csv")
    panel = sorted(m for m in cb["Method"].unique() if m != "VM")
    ref = pd.read_csv(BATCH_DIR / "reference_series.csv")
    sa = ref[(ref["Path"] == "A") & (ref["Series"] == "all")].set_index("Batch")["S_ref"]
    pairs = list(cb.groupby(["Design", "Target"]).groups)
    rows = []
    for d, t in pairs:
        g = cb[(cb["Design"] == d) & (cb["Target"] == t)]
        row = dict(Design=d, Target=t, Su_design=float(g["Su_design"].iloc[0]))
        row["Su_target"] = float(g["Su_target"].iloc[0])
        row["ln_Su_ratio"] = math.log(row["Su_target"] / row["Su_design"])
        row["SA_1e5_design"] = float(sa[d])
        row["SA_1e5_target"] = float(sa[t])
        row["ln_SA_ratio"] = math.log(sa[t] / sa[d])
        row |= _panel_point(g, panel)
        cube = {
            k: g.pivot(index="Observation_id", columns="Method", values=f"e_{k}")[panel].to_numpy(
                float
            )
            ** 2
            for k in ("own", "transfer", "transfer_su")
        }
        pen, su = [], []
        for _ in range(N_BOOT):
            idx = rng.integers(0, cube["own"].shape[0], cube["own"].shape[0])
            r = {k: np.sqrt(np.nanmean(v[idx], axis=0)) for k, v in cube.items()}
            pen.append(float(np.median(r["transfer"] - r["own"])))
            su.append(float(np.median(r["transfer_su"] - r["transfer"])))
        row |= dict(
            penalty_lo=float(np.quantile(pen, 0.025)),
            penalty_hi=float(np.quantile(pen, 0.975)),
            su_change_lo=float(np.quantile(su, 0.025)),
            su_change_hi=float(np.quantile(su, 0.975)),
        )
        rows.append(row)
    pair_table = pd.DataFrame(rows)

    pooled = []
    subsets = [("all pairs", pairs)]
    subsets += [(f"without {d} -> {t}", [p for p in pairs if p != (d, t)]) for d, t in pairs]
    for b in sorted({d for d, _ in pairs}):
        subsets.append((f"design {b}", [p for p in pairs if p[0] == b]))
    for b in sorted({t for _, t in pairs}):
        subsets.append((f"target {b}", [p for p in pairs if p[1] == b]))
    for label, ps in subsets:
        mask = pd.Series(False, index=cb.index)
        for d, t in ps:
            mask |= (cb["Design"] == d) & (cb["Target"] == t)
        pooled.append(dict(subset=label, n_pairs=len(ps), **_panel_point(cb[mask], panel)))
    pooled_table = pd.DataFrame(pooled)
    base = pooled_table.iloc[0]
    pooled_table["delta_ratio_vs_all"] = pooled_table["ratio_of_medians"] - base["ratio_of_medians"]
    pooled_table["drives_pooled_recovery"] = [
        s.startswith("without") and abs(d) > 0.10
        for s, d in zip(pooled_table["subset"], pooled_table["delta_ratio_vs_all"])
    ]
    summ = pd.read_csv(VOI_DIR / "voi_cross_batch_summary.csv").set_index("Method")
    pm = summ.loc["PANEL_MEDIAN"]
    checks = {
        k: dict(
            value=float(base[a]),
            reference=float(pm[b]),
            ok=math.isclose(float(base[a]), float(pm[b]), rel_tol=1e-5),
        )
        for k, a, b in (
            ("rms_own", "rms_own", "rms_own"),
            ("rms_transfer", "rms_transfer", "rms_transfer"),
            ("rms_transfer_su", "rms_transfer_su", "rms_transfer_su"),
            ("penalty", "penalty", "d_transfer_own"),
            ("su_change", "su_change", "d_su_transfer"),
            ("median_of_ratios", "median_of_ratios", "fraction_recovered"),
        )
    }
    return pair_table, pooled_table, checks


# --------------------------------------------------------------------------- B6
def material_of(stem: str) -> str:
    return re.sub(r"^\d+_", "", stem)


def b6_flow(results: Path, data: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    manifest = json.loads(COHORT_MANIFEST.read_text(encoding="utf-8"))
    cohort = {m["material"]: m for m in manifest["materials"]}
    coverage = pd.read_csv(COHORT_DIR / "cohort_coverage.csv").set_index("Material")
    cells = pd.read_csv(COHORT_DIR / "cell_stats_all.csv")
    tests = pd.read_csv(CEILING_DIR / "ceiling_tests.csv")
    log = pd.read_csv(CEILING_DIR / "ceiling_log.csv").set_index("Material")
    rows = []
    for wb in sorted((REPO_ROOT / "Experimental_Data").glob("*.xlsx")):
        mat = material_of(wb.stem)
        c = cohort.get(mat)
        cov = coverage.loc[mat] if mat in coverage.index else None
        t = tests[tests["Material"] == mat]
        report = results / f"{mat}_run_report.tsv"
        n_ok = (
            int((pd.read_csv(report, sep="\t")["status"] != "skipped").sum())
            if report.is_file()
            else None
        )
        scored = int((t["Role"] == "assessed").sum())
        rows.append(
            dict(
                workbook=wb.name,
                Material=mat,
                in_ranking_set=mat in RANKING_MATERIALS,
                assessment=c["assessment"] if c else "",
                manifest_status=c["cohort_status"] if c else "",
                coverage_status=cov["Cohort_status"] if cov is not None else "",
                coverage_reason=(
                    cov["Exclusion_reason"]
                    if cov is not None and isinstance(cov["Exclusion_reason"], str)
                    else ""
                ),
                n_total=c["n_total"] if c else np.nan,
                n_reference_axial=c["n_reference_axial"] if c else np.nan,
                n_reference_torsion=c["n_reference_torsion"] if c else np.nan,
                n_runouts=c["n_runouts"] if c else np.nan,
                n_assessed_cohort=c["n_assessed"] if c else np.nan,
                n_methods_run_ok=n_ok,
                n_methods_scored_cohort=cov["n_methods_scored"] if cov is not None else np.nan,
                in_lodo_evidence=mat in set(cells["Material"]),
                n_scored_ceiling=scored,
                n_torsion_residual_ceiling=int((t["Role"] == "calibration_residual").sum()),
                dropped_polygon=int(log.at[mat, "dropped_polygon"]) if mat in log.index else 0,
                dropped_other=int(log.at[mat, "dropped_other"]) if mat in log.index else 0,
                dropped_missing=int(log.at[mat, "dropped_missing"]) if mat in log.index else 0,
                below_5_after_class_exclusion=bool(
                    mat in set(cells["Material"]) and scored < manifest["min_tests"]
                ),
                classes_scored=";".join(
                    f"{k}:{v}"
                    for k, v in t[t["Role"] == "assessed"]["Class"]
                    .value_counts()
                    .sort_index()
                    .items()
                ),
                note=WORKBOOK_NOTES.get(mat, ""),
            )
        )
    flow = pd.DataFrame(rows)

    # LODO picks of the limit datasets without the unscored datasets in the evidence
    primary = lodo_selection(cells)
    lim = tests[(tests["Assessment"] == "fatigue_limit") & (tests["Role"] == "assessed")]
    out = []
    for label, drop in (
        ("without 25CrMo4", {"25CrMo4"}),
        ("without 25CrMo4 and 34Cr4_FKM105", {"25CrMo4", "34Cr4_FKM105"}),
    ):
        picks = lodo_selection(cells[~cells["Material"].isin(drop)])
        for mat in sorted(set(lim["Material"]) - drop):
            out.append(
                dict(
                    kind="pick", variant=label, Material=mat, pick_primary=primary[mat],
                    pick_variant=picks[mat], changed=primary[mat] != picks[mat],
                )
            )  # fmt: skip
        g = lim[~lim["Material"].isin(drop)].copy()
        g["LODO_variant"] = [
            _value(data[r.Material]["wide"], r.Observation_id, [picks[r.Material]])
            for r in g.itertuples()
        ]
        for cls, gg in g.groupby("Class", sort=True):
            out.append(
                dict(
                    kind="class_rms", variant=label, Class=cls, n=len(gg),
                    rms_primary=rms(gg["LODO"]), rms_variant=rms(gg["LODO_variant"]),
                )
            )  # fmt: skip
    return flow, pd.DataFrame(out)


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
        print("\n".join(problems) or f"revision B outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")

    cohort = FrozenCohort.from_json(COHORT_MANIFEST)
    life, batch2 = load_budget_tests()
    life["batch2"] = batch2
    life["S1a"] = goodman_errors(life, cohort, "von_mises")
    life["S1b"] = goodman_errors(life, cohort, "hydrostatic")
    rules, data = rule_errors(args.results_dir, life, cohort)
    mismatch = float(np.nanmax(np.abs(rules["LODO_recomputed"] - life["LODO"])))
    if mismatch > 1e-5:
        raise SystemExit(f"LODO is not reproduced from the run ({mismatch:.2e})")
    life = life.join(rules.drop(columns="LODO_recomputed"))

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    checks = {}

    b1, checks["B1_goodman_rms"] = b1_goodman(life, np.random.default_rng(SEED))
    b1.to_csv(out / "b1_goodman_s1a_by_class.csv", **fmt)
    b2_pooled(life, np.random.default_rng(SEED)).to_csv(out / "b2_pooled_sets.csv", **fmt)
    b2r, checks["B2_rule_rms"] = b2_rules(life, np.random.default_rng(SEED))
    b2r.to_csv(out / "b2_rules_by_set.csv", **fmt)
    b2_floor(life, np.random.default_rng(SEED)).to_csv(out / "b2_floor_by_set.csv", **fmt)
    scales = b2_batch_scale(data, math.sqrt(batch2))
    scales.to_csv(out / "b2_batch_scale.csv", **fmt)
    b2_batch_variant(life, scales, np.random.default_rng(SEED)).to_csv(
        out / "b2_batch_variant_by_set.csv", **fmt
    )
    b3, checks["B3_L2_rms"] = b3_probe(life, np.random.default_rng(SEED))
    b3.to_csv(out / "b3_torsion_probe_by_set.csv", **fmt)
    b4, checks["B4_reproduction"] = b4_common_mode(np.random.default_rng(SEED))
    b4.to_csv(out / "b4_common_mode_vs_vm.csv", **fmt)
    pairs, pooled, checks["B5_pooled"] = b5_cross_batch(np.random.default_rng(SEED))
    pairs.to_csv(out / "b5_cross_batch_pairs.csv", **fmt)
    pooled.to_csv(out / "b5_cross_batch_pooled.csv", **fmt)
    flow, lodo6 = b6_flow(args.results_dir, data)
    flow.to_csv(out / "b6_dataset_flow.csv", **fmt)
    lodo6.to_csv(out / "b6_lodo_without_unscored.csv", **fmt)
    write_manifest(out, args.results_dir, checks)
    bad = {k: [n for n, v in part.items() if not v["ok"]] for k, part in checks.items()}
    print(json.dumps({k: v for k, v in bad.items() if v}, indent=1) or "all accepted")


if __name__ == "__main__":
    main()

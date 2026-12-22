"""Common-mode error of the criteria: do the better methods fail on the same tests?

Implements the pre-registered addendum `docs/research/accuracy-ceiling-common-mode-protocol.md`
(d163) on the frozen v15b cohort and the full pipeline run it was frozen from.

Usage:
    uv run python examples/accuracy_ceiling_common_mode.py <pipeline_results_dir>
    uv run python examples/accuracy_ceiling_common_mode.py --check

Panel: the top half (ranks 1-12 by Z) of the fixed full-coverage life panel of
`ranking_life.csv` (23 methods with K = 11); sensitivity: the whole fixed panel. Shared tests:
the assessed observations of `ceiling_tests.csv` (life, Role == assessed) on which every panel
method has a finite Error_load. Statistics: pairwise Pearson and Spearman correlation (pooled and
within material), the common mode c_{t,-m} (mean of the other panel methods) and the R^2 of the
regression of the best method's errors on it; percentile bootstrap within material.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    COHORT_DIR,
    _git_head,
    _life_errors,
    _sha256,
)
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402

OUT_DIR = REPO_ROOT / "examples" / "data" / "accuracy_ceiling"
CEILING_TESTS = OUT_DIR / "ceiling_tests.csv"
PROTOCOL = REPO_ROOT / "docs" / "research" / "accuracy-ceiling-common-mode-protocol.md"
N_BOOT = 2000
SEED = 0
MIN_CLASS_TESTS = 10
PREFIX = "common_mode_"
OUTPUTS = (
    "common_mode_corr_pearson.csv",
    "common_mode_corr_spearman.csv",
    "common_mode_corr_within.csv",
    "common_mode_tests.csv",
    "common_mode_summary.csv",
    "common_mode_targets.csv",
)


# --------------------------------------------------------------------------- panel
def fixed_life_panel(cohort_dir: Path = COHORT_DIR) -> list[str]:
    """Methods with full coverage in the v15b life ranking, ordered by Z (best first)."""
    r = pd.read_csv(cohort_dir / "ranking_life.csv")
    full = r[r["K"] == r["K"].max()].sort_values("Z", kind="mergesort")
    return list(full["Method"])


def top_half(panel: list[str]) -> list[str]:
    """The methods at or above the median rank: ranks 1..ceil(n/2) of an ordered panel."""
    return panel[: math.ceil(len(panel) / 2)]


# --------------------------------------------------------------------------- statistics
def centre_within(values: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """Subtract from each column its mean within each group (material)."""
    out = np.array(values, dtype=float, copy=True)
    for g in np.unique(groups):
        rows = groups == g
        out[rows] -= out[rows].mean(axis=0)
    return out


def corr_matrix(errors: np.ndarray, *, spearman: bool = False) -> np.ndarray:
    """Pearson (or Spearman) correlation between the columns of a tests x methods matrix."""
    x = np.apply_along_axis(rankdata, 0, errors) if spearman else np.asarray(errors, float)
    return np.corrcoef(x, rowvar=False)


def off_diagonal(matrix: np.ndarray) -> np.ndarray:
    return matrix[~np.eye(matrix.shape[0], dtype=bool)]


def r_squared(y: np.ndarray, x: np.ndarray) -> float:
    """R^2 of the least-squares regression of y on x with an intercept."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan")
    r = np.corrcoef(x, y)[0, 1]
    return float(r * r)


def common_mode(errors: np.ndarray, target: int | None = None) -> np.ndarray:
    """Mean over the methods (columns) of each test, leaving out column `target` if given."""
    cols = [j for j in range(errors.shape[1]) if j != target]
    return errors[:, cols].mean(axis=1)


def pc1_scores(errors: np.ndarray) -> np.ndarray:
    """Scores on the first principal component of the column-centred matrix."""
    x = errors - errors.mean(axis=0)
    _, _, vt = np.linalg.svd(x, full_matrices=False)
    return x @ vt[0]


def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x))) if x.size else float("nan")


def core_statistics(errors: np.ndarray, groups: np.ndarray, best: int) -> dict[str, float]:
    """The bootstrapped statistics of the addendum for one tests x methods matrix."""
    within = centre_within(errors, groups)
    others = [j for j in range(errors.shape[1]) if j != best]
    c = common_mode(errors, best)
    c_within = centre_within(c[:, None], groups)[:, 0]
    return dict(
        median_pearson_pooled=float(np.median(off_diagonal(corr_matrix(errors)))),
        median_spearman_pooled=float(np.median(off_diagonal(corr_matrix(errors, spearman=True)))),
        median_pearson_within=float(np.median(off_diagonal(corr_matrix(within)))),
        median_spearman_within=float(np.median(off_diagonal(corr_matrix(within, spearman=True)))),
        r2_best_pooled=r_squared(errors[:, best], c),
        r2_best_within=r_squared(within[:, best], c_within),
        r2_best_pc1=r_squared(errors[:, best], pc1_scores(errors[:, others])),
    )


def stratified_indices(groups: np.ndarray, rng) -> np.ndarray:
    parts = [np.flatnonzero(groups == g) for g in np.unique(groups)]
    return np.concatenate([p[rng.integers(0, p.size, p.size)] for p in parts])


def bootstrap(errors: np.ndarray, groups: np.ndarray, best: int, seed: int = SEED):
    """Percentile bootstrap of `core_statistics`, resampling tests within each group."""
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(N_BOOT):
        idx = stratified_indices(groups, rng)
        draws.append(core_statistics(errors[idx], groups[idx], best))
    return pd.DataFrame(draws)


def descriptive(errors: np.ndarray, groups: np.ndarray, best: int, vm: np.ndarray) -> dict:
    """Point statistics reported without interval."""
    off_p = off_diagonal(corr_matrix(errors))
    off_s = off_diagonal(corr_matrix(errors, spearman=True))
    off_w = off_diagonal(corr_matrix(centre_within(errors, groups)))
    c = common_mode(errors, best)
    c_all = common_mode(errors)
    resid = errors[:, best] - c
    vm_w = centre_within(vm[:, None], groups)[:, 0]
    c_all_w = centre_within(c_all[:, None], groups)[:, 0]
    return dict(
        q1_pearson_pooled=float(np.quantile(off_p, 0.25)),
        q3_pearson_pooled=float(np.quantile(off_p, 0.75)),
        q1_spearman_pooled=float(np.quantile(off_s, 0.25)),
        q3_spearman_pooled=float(np.quantile(off_s, 0.75)),
        q1_pearson_within=float(np.quantile(off_w, 0.25)),
        q3_pearson_within=float(np.quantile(off_w, 0.75)),
        r2_best_self_included=r_squared(errors[:, best], c_all),
        shared_mse_share_best=1.0 - rms(resid) ** 2 / rms(errors[:, best]) ** 2,
        rms_best=rms(errors[:, best]),
        rms_common_mode=rms(c),
        rms_idiosyncratic=rms(resid),
        r2_vm_pooled=r_squared(vm, c_all),
        r2_vm_within=r_squared(vm_w, c_all_w),
    )


def target_table(errors: np.ndarray, groups: np.ndarray, methods: list[str]) -> pd.DataFrame:
    rows = []
    for j, m in enumerate(methods):
        c = common_mode(errors, j)
        e = errors[:, j]
        rows.append(
            dict(
                Method=m,
                rank=j + 1,
                rms=rms(e),
                bias=float(e.mean()),
                r2_pooled=r_squared(e, c),
                r2_within=r_squared(
                    centre_within(e[:, None], groups)[:, 0],
                    centre_within(c[:, None], groups)[:, 0],
                ),
                shared_mse_share=1.0 - rms(e - c) ** 2 / rms(e) ** 2,
                rms_idiosyncratic=rms(e - c),
            )
        )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- data
def shared_tests(results: Path, cohort: FrozenCohort, methods: list[str]) -> pd.DataFrame:
    """Assessed life tests of the ceiling run with the errors of `methods` (complete rows)."""
    ceiling = pd.read_csv(CEILING_TESTS)
    ceiling = ceiling[(ceiling["Assessment"] == "fatigue_life") & (ceiling["Role"] == "assessed")]
    frames = []
    for mc in cohort.materials:
        if mc.assessment != "fatigue_life" or mc.material not in set(ceiling["Material"]):
            continue
        ids = set(ceiling.loc[ceiling["Material"] == mc.material, "Observation_id"])
        err = _life_errors(results, mc.material, ids)
        err = err[err["Method"].isin(methods)]
        wide = err.pivot_table(index="Observation_id", columns="Method", values="e")
        wide = wide.reindex(columns=methods)
        wide["Material"] = mc.material
        frames.append(wide.reset_index())
    wide = pd.concat(frames, ignore_index=True)
    tests = ceiling[["Material", "Observation_id", "Class", "VM"]].merge(
        wide, on=["Material", "Observation_id"], how="left"
    )
    return tests


def complete_rows(tests: pd.DataFrame, methods: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Rows with a finite error for every method, and the per-material count of dropped rows."""
    vals = tests[methods].to_numpy(float)
    ok = np.isfinite(vals).all(axis=1)
    dropped = (
        tests.loc[~ok]
        .groupby("Material")
        .size()
        .reindex(sorted(tests["Material"].unique()), fill_value=0)
    )
    return tests.loc[ok].reset_index(drop=True), dropped


def analyse_panel(tests: pd.DataFrame, methods: list[str], panel_name: str) -> dict:
    """All statistics of one panel on its complete shared rows."""
    shared, dropped = complete_rows(tests, methods)
    errors = shared[methods].to_numpy(float)
    groups = shared["Material"].to_numpy()
    vm = shared["VM"].to_numpy(float)
    best = 0  # panels are ordered by Z, best first
    point = core_statistics(errors, groups, best)
    boot = bootstrap(errors, groups, best)
    rows = []
    for stat, value in point.items():
        rows.append(
            dict(
                panel=panel_name,
                statistic=stat,
                value=value,
                lo=float(np.nanquantile(boot[stat], 0.025)),
                hi=float(np.nanquantile(boot[stat], 0.975)),
                se=float(np.nanstd(boot[stat], ddof=1)),
            )
        )
    for stat, value in descriptive(errors, groups, best, vm).items():
        rows.append(dict(panel=panel_name, statistic=stat, value=value))
    for stat, value in (
        ("n_tests", len(shared)),
        ("n_materials", int(np.unique(groups).size)),
        ("n_methods", len(methods)),
        ("n_dropped_incomplete", int(dropped.sum())),
    ):
        rows.append(dict(panel=panel_name, statistic=stat, value=float(value)))
    for cls, g in shared.groupby("Class"):
        if len(g) < MIN_CLASS_TESTS:
            continue
        e = g[methods].to_numpy(float)
        rows.append(
            dict(
                panel=panel_name,
                statistic=f"median_pearson_pooled[{cls}]",
                value=float(np.median(off_diagonal(corr_matrix(e)))),
            )
        )
        rows.append(
            dict(
                panel=panel_name,
                statistic=f"r2_best_pooled[{cls}]",
                value=r_squared(e[:, best], common_mode(e, best)),
            )
        )
        rows.append(dict(panel=panel_name, statistic=f"n_tests[{cls}]", value=float(len(g))))
    return dict(
        shared=shared,
        errors=errors,
        groups=groups,
        summary=pd.DataFrame(rows),
        targets=target_table(errors, groups, methods).assign(panel=panel_name),
    )


# --------------------------------------------------------------------------- manifest
def write_manifest(out_dir: Path, cohort: FrozenCohort, panels: dict) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        cohort_id=cohort.cohort_id,
        cohort_manifest_sha256=_sha256(COHORT_DIR / "cohort_manifest.json"),
        ceiling_tests_sha256=_sha256(CEILING_TESTS),
        ranking_life_sha256=_sha256(COHORT_DIR / "ranking_life.csv"),
        git_commit=_git_head(),
        implementation_revision=IMPLEMENTATION_REVISION,
        n_boot=N_BOOT,
        seed=SEED,
        panels=panels,
        outputs={name: _sha256(out_dir / name) for name in OUTPUTS},
    )
    path = out_dir / f"{PREFIX}manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def check(out_dir: Path = OUT_DIR) -> list[str]:
    """Problems between the committed outputs and their manifest (empty list: intact)."""
    path = out_dir / f"{PREFIX}manifest.json"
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
        ("ranking_life_sha256", COHORT_DIR / "ranking_life.csv"),
    ):
        if _sha256(file) != manifest[key]:
            problems.append(f"{file.name} changed since the run")
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("addendum changed since the run (record an amendment and rerun)")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"common-mode outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")

    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    full = fixed_life_panel()
    primary = top_half(full)
    tests = shared_tests(args.results_dir, cohort, full)
    res = {
        "top_half": analyse_panel(tests, primary, "top_half"),
        "full_panel": analyse_panel(tests, full, "full_panel"),
    }
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(float_format="%.6g")
    p = res["top_half"]
    for name, matrix in (
        ("common_mode_corr_pearson.csv", corr_matrix(p["errors"])),
        ("common_mode_corr_spearman.csv", corr_matrix(p["errors"], spearman=True)),
        ("common_mode_corr_within.csv", corr_matrix(centre_within(p["errors"], p["groups"]))),
    ):
        pd.DataFrame(matrix, index=primary, columns=primary).rename_axis("Method").to_csv(
            out / name, **fmt
        )
    shared = p["shared"].copy()
    shared["common_mode_all"] = common_mode(p["errors"])
    shared["common_mode_without_best"] = common_mode(p["errors"], 0)
    pc = pc1_scores(p["errors"][:, 1:])
    if np.corrcoef(pc, shared["common_mode_without_best"])[0, 1] < 0:
        pc = -pc  # orient PC1 like the mean
    shared["pc1_without_best"] = pc
    cols = ["Material", "Observation_id", "Class", "VM", *primary]
    cols += ["common_mode_all", "common_mode_without_best", "pc1_without_best"]
    shared[cols].to_csv(out / "common_mode_tests.csv", index=False, **fmt)
    pd.concat([r["summary"] for r in res.values()]).to_csv(
        out / "common_mode_summary.csv", index=False, **fmt
    )
    pd.concat([r["targets"] for r in res.values()]).to_csv(
        out / "common_mode_targets.csv", index=False, **fmt
    )
    write_manifest(out, cohort, {"top_half": primary, "full_panel": full})
    with pd.option_context("display.width", 160):
        for r in res.values():
            print(r["summary"].to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()

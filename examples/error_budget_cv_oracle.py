"""Cross-validated oracle for the error budget (amendment A1, post hoc).

Implements amendment A1 of `docs/research/error-budget-protocol.md`. The primary oracle picks
the best of 34-48 methods on the tests it is scored on. Here the method is picked on one half of
a material's tests and scored on the other half (two-fold, stratified by class, 200 random
splits). The primary budget is not changed.

Usage:
    uv run python examples/error_budget_cv_oracle.py <pipeline_results_dir>
    uv run python examples/error_budget_cv_oracle.py --check

Shares of the control MSE M_VM:
    H_cv = (M_LODO - M_OR,cv) / M_VM    transferable dataset-specific information
    S    = (M_OR,cv - M_OR) / M_VM      selection noise of the primary oracle (S = H - H_cv)
    R_cv = (M_OR,cv - M_B) / M_VM
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import _life_errors  # noqa: E402
from examples.error_budget import (  # noqa: E402
    CEILING_DIR,
    CLASSES,
    INPUTS,
    N_BOOT,
    OUT_DIR,
    POOLED,
    PROTOCOL,
    SEED,
    _git_head,
    _sha256,
    load_inputs,
    stratified_indices,
)

COHORT_CELLS = REPO_ROOT / "examples" / "data" / "v15b_cohort" / "cell_stats_all.csv"
N_SPLITS = 200
OUTPUTS_CV = ("cv_oracle_by_class.csv", "cv_oracle_by_material.csv", "cv_oracle_tests.csv")


# --------------------------------------------------------------------------- selection
def two_fold_halves(classes: np.ndarray, rng) -> np.ndarray:
    """Half (0 or 1) of each test: within each class, shuffle and deal in turn from a random half."""
    half = np.empty(classes.size, int)
    for c in sorted(set(classes)):
        idx = np.flatnonzero(classes == c)
        idx = idx[rng.permutation(idx.size)]
        start = int(rng.integers(0, 2))
        half[idx] = (start + np.arange(idx.size)) % 2
    return half


def out_of_fold(errors: np.ndarray, half: np.ndarray) -> tuple[np.ndarray, list[int]]:
    """Out-of-fold error of each test, the method being chosen on the other half.

    Parameters
    ----------
    errors : ndarray, shape (n_tests, n_methods)
        Load errors of the candidate methods, columns in a fixed (alphabetical) order.
    half : ndarray of int
        Half of each test.

    Returns
    -------
    oof : ndarray
        Error of each test under the method selected on the other half.
    picks : list of int
        Column selected on half 0 and on half 1.
    """
    oof = np.empty(errors.shape[0])
    picks = []
    for h in (0, 1):
        train, test = half == h, half != h
        if not train.any() or not test.any():
            raise ValueError("a half is empty")
        j = int(np.argmin(np.mean(errors[train] ** 2, axis=0)))  # ties: first column
        oof[test] = errors[test, j]
        picks.append(j)
    return oof, picks


# --------------------------------------------------------------------------- data
def method_errors(results: Path, life: pd.DataFrame) -> tuple[dict, list[dict], list[Path]]:
    """Per material, the error matrix of its candidate pool on the budget tests."""
    cells = pd.read_csv(COHORT_CELLS)
    mats, checks, files = {}, [], []
    for mat, g in life.groupby("Material", sort=True):
        files += sorted(results.glob(f"*_{mat}.csv"))
        err = _life_errors(results, mat, set(g["Observation_id"]))
        wide = err.pivot_table(index="Observation_id", columns="Method", values="e")
        wide = wide.reindex(g["Observation_id"])
        pool = set(cells.loc[cells["Material"] == mat, "Method"])
        cand = sorted(m for m in wide.columns if m in pool and wide[m].notna().all())
        E = wide[cand].to_numpy(float)
        best = cand[int(np.argmin(np.mean(E**2, axis=0)))]
        oracle = g["ORACLE_method"].iloc[0]
        checks.append(
            dict(
                Material=mat,
                n=len(g),
                n_candidates=len(cand),
                n_pool=len(pool),
                ORACLE_method=oracle,
                oracle_reproduced=bool(best == oracle),
            )
        )
        mats[mat] = dict(rows=g.index.to_numpy(), E=E, methods=cand)
    return mats, checks, files


def run_splits(life: pd.DataFrame, mats: dict) -> tuple[np.ndarray, dict]:
    """Out-of-fold errors, shape (N_SPLITS, n_tests), and the picks per material."""
    rng = np.random.default_rng(SEED)
    oof = np.empty((N_SPLITS, len(life)))
    classes = life["Class"].to_numpy()
    picks = {m: [] for m in mats}
    for s in range(N_SPLITS):
        for mat in sorted(mats):
            d = mats[mat]
            half = two_fold_halves(classes[d["rows"]], rng)
            e, p = out_of_fold(d["E"], half)
            oof[s, d["rows"]] = e
            picks[mat] += [d["methods"][j] for j in p]
    return oof, picks


# --------------------------------------------------------------------------- budget
def cv_levels(vm, lodo, oracle, q, floor2, batch2: float) -> dict[str, float]:
    """Levels and the secondary shares (fractions of M_VM)."""
    m = dict(
        M_VM=float(np.mean(np.square(vm))),
        M_LODO=float(np.mean(np.square(lodo))),
        M_OR=float(np.mean(np.square(oracle))),
        M_ORcv=float(np.mean(q)),
        M_B=float(batch2),
        M_F=float(np.mean(floor2)),
    )
    v = m["M_VM"]
    m.update(
        P=(v - m["M_LODO"]) / v,
        H=(m["M_LODO"] - m["M_OR"]) / v,
        H_cv=(m["M_LODO"] - m["M_ORcv"]) / v,
        S=(m["M_ORcv"] - m["M_OR"]) / v,
        R=(m["M_OR"] - m["M_B"]) / v,
        R_cv=(m["M_ORcv"] - m["M_B"]) / v,
        B=(m["M_B"] - m["M_F"]) / v,
        F=m["M_F"] / v,
    )
    return m


BOOT_KEYS = ("M_ORcv", "P", "H", "H_cv", "S", "R", "R_cv")
SPLIT_KEYS = ("M_ORcv", "H_cv", "S", "R_cv")


def summarise(life: pd.DataFrame, oof: np.ndarray, batch2: float) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    q = np.mean(oof**2, axis=0)
    sets = [(c, (life["Class"] == c).to_numpy()) for c in CLASSES]
    sets.append((POOLED, np.ones(len(life), bool)))
    rows = []
    for name, mask in sets:
        g = life[mask]
        cols = [g[c].to_numpy(float) for c in ("VM", "LODO", "ORACLE")]
        f2 = g["floor2"].to_numpy(float)
        qs = q[mask]
        point = cv_levels(*cols, qs, f2, batch2)
        row = dict(Class=name, n=int(mask.sum()), n_materials=g["Material"].nunique(), **point)
        # split spread: every split scored on all tests of the set
        per_split = [cv_levels(*cols, oof[s, mask] ** 2, f2, batch2) for s in range(N_SPLITS)]
        ps = pd.DataFrame(per_split)
        for k in SPLIT_KEYS:
            row[f"{k}_split_lo"] = float(ps[k].quantile(0.025))
            row[f"{k}_split_hi"] = float(ps[k].quantile(0.975))
        # test sampling: stratified bootstrap, conditional on the splits
        strata = g["Material"].to_numpy()
        boot = []
        for _ in range(N_BOOT):
            idx = stratified_indices(strata, rng)
            boot.append(cv_levels(*(c[idx] for c in cols), qs[idx], f2[idx], batch2))
        bt = pd.DataFrame(boot)
        for k in BOOT_KEYS:
            row[f"{k}_lo"] = float(bt[k].quantile(0.025))
            row[f"{k}_hi"] = float(bt[k].quantile(0.975))
        row["rms_OR"] = float(np.sqrt(point["M_OR"]))
        row["rms_ORcv"] = float(np.sqrt(point["M_ORcv"]))
        row["information_limited_survives"] = bool(
            row["H_cv_lo"] > 0 and point["H_cv"] >= point["R_cv"]
        )
        row["R_cv_real"] = bool(row["R_cv_lo"] > 0)
        rows.append(row)
    return pd.DataFrame(rows)


def by_material(life, mats, checks, oof, picks) -> pd.DataFrame:
    q = np.mean(oof**2, axis=0)
    out = []
    for chk in checks:
        mat = chk["Material"]
        rows = mats[mat]["rows"]
        counts = pd.Series(picks[mat]).value_counts()
        out.append(
            dict(
                **chk,
                rms_OR=float(np.sqrt(np.mean(life.loc[rows, "ORACLE"] ** 2))),
                rms_ORcv=float(np.sqrt(np.mean(q[rows]))),
                rms_LODO=float(np.sqrt(np.mean(life.loc[rows, "LODO"] ** 2))),
                modal_pick=str(counts.index[0]),
                modal_pick_share=float(counts.iloc[0] / counts.sum()),
                oracle_pick_share=float(counts.get(chk["ORACLE_method"], 0) / counts.sum()),
                n_distinct_picks=int(counts.size),
            )
        )
    return pd.DataFrame(out)


# --------------------------------------------------------------------------- manifest
def _combined_sha(files: list[Path]) -> str:
    h = hashlib.sha256()
    for f in sorted(files, key=lambda p: p.name):
        h.update(f"{f.name}:{_sha256(f)}\n".encode())
    return h.hexdigest()


def write_manifest(out_dir: Path, files: list[Path], all_reproduced: bool) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_section="Amendments / A1",
        protocol_sha256=_sha256(PROTOCOL),
        git_commit=_git_head(),
        n_splits=N_SPLITS,
        n_boot=N_BOOT,
        seed=SEED,
        oracle_reproduced_all_materials=all_reproduced,
        run_files=len(files),
        run_files_sha256=_combined_sha(files),
        inputs={name: _sha256(CEILING_DIR / name) for name in INPUTS}
        | {"cell_stats_all.csv": _sha256(COHORT_CELLS)},
        outputs={name: _sha256(out_dir / name) for name in OUTPUTS_CV},
    )
    path = out_dir / "manifest_cv.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def check(out_dir: Path = OUT_DIR) -> list[str]:
    """Problems between the committed outputs, their inputs and the manifest (empty: intact)."""
    path = out_dir / "manifest_cv.json"
    if not path.is_file():
        return [f"missing {path}"]
    manifest = json.loads(path.read_text(encoding="utf-8"))
    problems = [
        f"{name}: hash differs from manifest"
        for name, sha in manifest["outputs"].items()
        if not (out_dir / name).is_file() or _sha256(out_dir / name) != sha
    ]
    for name, sha in manifest["inputs"].items():
        src = COHORT_CELLS if name == "cell_stats_all.csv" else CEILING_DIR / name
        if _sha256(src) != sha:
            problems.append(f"input {name} changed since the run")
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    if not manifest["oracle_reproduced_all_materials"]:
        problems.append("the run did not reproduce the primary oracle")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"cv-oracle outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")
    life, batch2 = load_inputs()
    mats, checks, files = method_errors(args.results_dir, life)
    bad = [c["Material"] for c in checks if not c["oracle_reproduced"]]
    if bad:
        raise SystemExit(f"the run does not reproduce the primary oracle on {bad}")
    oof, picks = run_splits(life, mats)
    by_class = summarise(life, oof, batch2)
    by_mat = by_material(life, mats, checks, oof, picks)
    tests = life[["Material", "Observation_id", "Class"]].assign(
        q=np.mean(oof**2, axis=0), e_oof_mean=np.mean(oof, axis=0)
    )
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    by_class.to_csv(out / "cv_oracle_by_class.csv", index=False, float_format="%.6g")
    by_mat.to_csv(out / "cv_oracle_by_material.csv", index=False, float_format="%.6g")
    tests.to_csv(out / "cv_oracle_tests.csv", index=False, float_format="%.6g")
    write_manifest(out, files, all_reproduced=not bad)
    show = ["Class", "n", "rms_OR", "rms_ORcv"]
    for k in ("H", "H_cv", "S", "R", "R_cv"):
        show += [k] + ([f"{k}_lo", f"{k}_hi"] if k in BOOT_KEYS else [])
    show += ["information_limited_survives", "R_cv_real"]
    print(by_class[show].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(by_mat.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()

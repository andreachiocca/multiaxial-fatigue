"""Error budget with a mean-stress rung (amendment A2, post hoc).

Implements amendment A2 of `docs/research/error-budget-protocol.md`. A von Mises control with a
Goodman correction that uses only the tensile strength S_u and the axial mean (S1b of the
sensitivity analysis) is put between the von Mises control and LODO. The physics share P of the
primary budget splits into a mean-stress correction M and multiaxial physics beyond it P'.
The primary budget and A1 are not changed.

Usage:
    uv run python examples/error_budget_goodman.py
    uv run python examples/error_budget_goodman.py --check

Shares of the control MSE M_VM:
    M  = (M_VM  - M_S1b)  / M_VM     mean-stress correction with static properties only
    P' = (M_S1b - M_LODO) / M_VM     multiaxial physics beyond it (M + P' = P)
    H, R, B, F as in the primary budget; H_cv, R_cv as in amendment A1.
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

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    COHORT_DIR,
    axial_fit,
    harmonic_components,
)
from examples.error_budget import (  # noqa: E402
    CEILING_DIR,
    CLASSES,
    INPUTS,
    N_BOOT,
    OUT_DIR,
    POOLED,
    PROTOCOL,
    SEED,
    load_inputs,
    stratified_indices,
)
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

COHORT_MANIFEST = COHORT_DIR / "cohort_manifest.json"
CV_TESTS = OUT_DIR / "cv_oracle_tests.csv"
OUTPUTS_GM = (
    "budget_goodman_by_class.csv",
    "budget_goodman_by_material.csv",
    "budget_goodman_tests.csv",
)
SHARES_GM = ("M", "P_prime", "H", "R", "B", "F")
SHARES_GM_CV = ("M", "P_prime", "H_cv", "R_cv", "B", "F")
BOOT_KEYS = ("M_S1b", "P", "M", "P_prime", "H", "H_cv", "R", "R_cv")

# Class RMS of S1b (estimator GM_H, fatigue life) in examples/data/accuracy_ceiling_sensitivity/
# s1_mean_stress_control.csv, branch feat/p1-sensitivity, commit ce4389d (6 printed digits).
S1B_SENSITIVITY_RMS = {
    "Umean": 0.268761,
    "Tmean": 0.259176,
    "IP": 0.111717,
    "OP": 0.152129,
    "IPm": 0.101594,
    "OPm": 0.09091,
}
S1B_SENSITIVITY_SOURCE = (
    "feat/p1-sensitivity@ce4389d:examples/data/accuracy_ceiling_sensitivity/"
    "s1_mean_stress_control.csv (Estimator GM_H, Assessment fatigue_life)"
)


# --------------------------------------------------------------------------- S1b control
def goodman_amplitude(sigma_a, tau_a, sigma_m, tau_m, su, *, mean: str = "von_mises") -> float:
    """von Mises amplitude over (1 - sigma_eq,m / Su); NaN when sigma_eq,m >= Su.

    Replicated verbatim from `examples/accuracy_ceiling_sensitivity.py` (branch
    feat/p1-sensitivity), so that the A2 rung is exactly the S1b control of the sensitivity run.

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


def s1b_errors(life: pd.DataFrame, cohort: FrozenCohort) -> pd.Series:
    """Per-test load error ln(sigma_S1b / sigma_fit(N_exp)) of the budget tests, as in S1."""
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
            ref = A * case["meta"]["Nf_cycles"] ** b
            amp = goodman_amplitude(
                comp["sigma_a"],
                comp["tau_a"],
                comp["sigma_m"],
                comp["tau_m"],
                su,
                mean="hydrostatic",
            )
            out[i] = math.log(amp / ref)
    return out


# --------------------------------------------------------------------------- budget
def goodman_levels(vm, s1b, lodo, oracle, q, floor2, batch2: float) -> dict[str, float]:
    """Levels and the A2 shares (fractions of M_VM) of one set of tests."""
    m = dict(
        M_VM=float(np.mean(np.square(vm))),
        M_S1b=float(np.mean(np.square(s1b))),
        M_LODO=float(np.mean(np.square(lodo))),
        M_OR=float(np.mean(np.square(oracle))),
        M_ORcv=float(np.mean(q)),
        M_B=float(batch2),
        M_F=float(np.mean(floor2)),
    )
    v = m["M_VM"]
    m.update(
        P=(v - m["M_LODO"]) / v,
        M=(v - m["M_S1b"]) / v,
        P_prime=(m["M_S1b"] - m["M_LODO"]) / v,
        H=(m["M_LODO"] - m["M_OR"]) / v,
        H_cv=(m["M_LODO"] - m["M_ORcv"]) / v,
        R=(m["M_OR"] - m["M_B"]) / v,
        R_cv=(m["M_ORcv"] - m["M_B"]) / v,
        B=(m["M_B"] - m["M_F"]) / v,
        F=m["M_F"] / v,
    )
    return m


def reading(row: dict) -> str:
    """Reading rule of A2 on one class."""
    if row["P_prime_lo"] > 0 and row["P_prime"] > 0:
        return "multiaxial physics beyond mean-stress correction"
    if row["M_lo"] > 0 and row["M"] > 0:
        return "physics share is a mean-stress correction"
    return "neither excludes zero"


def summarise(life: pd.DataFrame, batch2: float) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    sets = [(c, life[life["Class"] == c]) for c in CLASSES] + [(POOLED, life)]
    names = ("VM", "S1b", "LODO", "ORACLE", "q", "floor2")
    rows = []
    for name, g in sets:
        n_undefined = int((~np.isfinite(g["S1b"])).sum())
        g = g[np.isfinite(g["S1b"])]
        cols = [g[c].to_numpy(float) for c in names]
        point = goodman_levels(*cols, batch2)
        row = dict(
            Class=name,
            n=len(g),
            n_materials=g["Material"].nunique(),
            n_s1b_undefined=n_undefined,
            **point,
        )
        strata = g["Material"].to_numpy()
        boot = []
        for _ in range(N_BOOT):
            idx = stratified_indices(strata, rng)
            boot.append(goodman_levels(*(c[idx] for c in cols), batch2))
        bt = pd.DataFrame(boot)
        for k in BOOT_KEYS + ("B", "F"):
            row[f"{k}_lo"] = float(bt[k].quantile(0.025))
            row[f"{k}_hi"] = float(bt[k].quantile(0.975))
        for k in ("VM", "S1b", "LODO", "OR", "ORcv"):
            row[f"rms_{k}"] = float(np.sqrt(point[f"M_{k}"]))
        row["reading"] = reading(row)
        rows.append(row)
    return pd.DataFrame(rows)


def by_material(life: pd.DataFrame, batch2: float) -> pd.DataFrame:
    rows = []
    for mat, g in life.groupby("Material"):
        g = g[np.isfinite(g["S1b"])]
        cols = [g[c].to_numpy(float) for c in ("VM", "S1b", "LODO", "ORACLE", "q", "floor2")]
        row = dict(
            Material=mat,
            n=len(g),
            classes="+".join(c for c in CLASSES if (g["Class"] == c).any()),
            **goodman_levels(*cols, batch2),
        )
        rows.append(row)
    return pd.DataFrame(rows)


def reproduction_check(by_class: pd.DataFrame) -> dict[str, dict]:
    """Class RMS of S1b against the sensitivity output, to its 6 printed digits."""
    out = {}
    for cls, ref in S1B_SENSITIVITY_RMS.items():
        got = float(by_class.loc[by_class["Class"] == cls, "rms_S1b"].squeeze())
        out[cls] = dict(rms=got, sensitivity=ref, ok=bool(float(f"{got:.6g}") == ref))
    return out


def load_budget_tests() -> tuple[pd.DataFrame, float]:
    """Budget tests of the primary run with q_i of A1 attached; squared batch scale."""
    life, batch2 = load_inputs()
    cv = pd.read_csv(CV_TESTS)[["Material", "Observation_id", "q"]]
    life = life.merge(cv, on=["Material", "Observation_id"], how="left", validate="one_to_one")
    if life["q"].isna().any():
        raise ValueError("a budget test has no cross-validated oracle error")
    return life, batch2


# --------------------------------------------------------------------------- manifest
def _sha256(path: Path) -> str:
    """SHA-256 of a text file with LF line endings (as in `examples/error_budget.py`)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def write_manifest(out_dir: Path, repro: dict, n_undefined: int) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_section="Amendments / A2",
        protocol_sha256=_sha256(PROTOCOL),
        git_commit=_git_head(),
        n_boot=N_BOOT,
        seed=SEED,
        s1b_undefined_tests=n_undefined,
        s1b_reproduction_source=S1B_SENSITIVITY_SOURCE,
        s1b_reproduced_all_classes=all(v["ok"] for v in repro.values()),
        s1b_reproduction=repro,
        inputs={name: _sha256(CEILING_DIR / name) for name in INPUTS}
        | {
            "cv_oracle_tests.csv": _sha256(CV_TESTS),
            "cohort_manifest.json": _sha256(COHORT_MANIFEST),
        },
        outputs={name: _sha256(out_dir / name) for name in OUTPUTS_GM},
    )
    path = out_dir / "manifest_goodman.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def _input_path(name: str) -> Path:
    if name == "cv_oracle_tests.csv":
        return CV_TESTS
    if name == "cohort_manifest.json":
        return COHORT_MANIFEST
    return CEILING_DIR / name


def check(out_dir: Path = OUT_DIR) -> list[str]:
    """Problems between the committed outputs, their inputs and the manifest (empty: intact)."""
    path = out_dir / "manifest_goodman.json"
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
        if _sha256(_input_path(name)) != sha
    ]
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    if not manifest["s1b_reproduced_all_classes"]:
        problems.append("the run did not reproduce the S1b class RMS of the sensitivity run")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"A2 outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    life, batch2 = load_budget_tests()
    life["S1b"] = s1b_errors(life, FrozenCohort.from_json(COHORT_MANIFEST))
    by_class = summarise(life, batch2)
    repro = reproduction_check(by_class)
    bad = [c for c, v in repro.items() if not v["ok"]]
    if bad:
        raise SystemExit(f"S1b does not reproduce the sensitivity class RMS on {bad}: {repro}")
    by_mat = by_material(life, batch2)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    by_class.to_csv(out / "budget_goodman_by_class.csv", index=False, float_format="%.6g")
    by_mat.to_csv(out / "budget_goodman_by_material.csv", index=False, float_format="%.6g")
    life[["Material", "Observation_id", "Class", "VM", "S1b", "LODO"]].to_csv(
        out / "budget_goodman_tests.csv", index=False, float_format="%.6g"
    )
    write_manifest(out, repro, int((~np.isfinite(life["S1b"])).sum()))
    show = ["Class", "n", "rms_VM", "rms_S1b", "rms_LODO"]
    for k in ("P", "M", "P_prime", "H", "H_cv", "R", "R_cv", "B", "F"):
        show += [k, f"{k}_lo", f"{k}_hi"]
    with pd.option_context("display.width", 250):
        print(by_class[show + ["reading"]].to_string(index=False, float_format="{:.3f}".format))
        print(by_mat.to_string(index=False, float_format="{:.3f}".format))


if __name__ == "__main__":
    main()

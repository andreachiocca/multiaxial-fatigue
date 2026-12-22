"""Error budget of the accuracy ceiling: where the error of the von Mises control goes.

Implements the pre-registered protocol `docs/research/error-budget-protocol.md` (d163, goal 3
addendum) on the committed per-test errors of the accuracy-ceiling run. No error is recomputed.

Usage:
    uv run python examples/error_budget.py
    uv run python examples/error_budget.py --check

Ladder of reference levels, in mean squared load error over the same tests:

    M_VM >= M_LODO >= M_OR >= M_B >= M_F   (expected, not enforced)

with M_B the square of the 42CrMo4 batch scale and M_F the mean over the tests of the squared
leave-one-out floor of their material. Shares of M_VM: P (physics without hindsight), H
(selection in hindsight), R (residual above the batch scale), B (batch band), F (floor); they
sum to one. Negative increments keep their sign.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
CEILING_DIR = REPO_ROOT / "examples" / "data" / "accuracy_ceiling"
OUT_DIR = REPO_ROOT / "examples" / "data" / "error_budget"
PROTOCOL = REPO_ROOT / "docs" / "research" / "error-budget-protocol.md"
INPUTS = ("ceiling_tests.csv", "ceiling_by_material.csv", "manifest.json")
OUTPUTS = ("budget_by_class.csv", "budget_by_material.csv")

N_BOOT = 2000
SEED = 0
CLASSES = ("Umean", "Tmean", "IP", "OP", "IPm", "OPm")
POOLED = "all_life"
SHARES = ("P", "H", "R", "B", "F")
SHARE_LABELS = {
    "P": "physics without hindsight",
    "H": "selection in hindsight (information-limited)",
    "R": "residual above batch scale (beyond the panel)",
    "B": "batch band (scatter)",
    "F": "floor (scatter)",
}


# --------------------------------------------------------------------------- budget
def budget_levels(vm, lodo, oracle, floor2, batch2: float) -> dict[str, float]:
    """Levels, signed increments and shares of one set of tests.

    Parameters
    ----------
    vm, lodo, oracle : array_like
        Per-test load errors e_L of the three estimators, on the same tests.
    floor2 : array_like
        Per-test squared leave-one-out floor of the material of the test.
    batch2 : float
        Square of the batch scale.

    Returns
    -------
    dict
        ``M_VM, M_LODO, M_OR, M_B, M_F``, the increments ``d_P .. d_F`` (absolute MSE) and the
        shares ``P .. F`` (fractions of ``M_VM``, summing to one).
    """
    levels = dict(
        M_VM=float(np.mean(np.square(vm))),
        M_LODO=float(np.mean(np.square(lodo))),
        M_OR=float(np.mean(np.square(oracle))),
        M_B=float(batch2),
        M_F=float(np.mean(floor2)),
    )
    ladder = [levels[k] for k in ("M_VM", "M_LODO", "M_OR", "M_B", "M_F")] + [0.0]
    out = dict(levels)
    for i, s in enumerate(SHARES):
        d = ladder[i] - ladder[i + 1]
        out[f"d_{s}"] = d
        out[s] = d / levels["M_VM"]
    return out


def stratified_indices(strata: np.ndarray, rng) -> np.ndarray:
    """One bootstrap draw: resample tests within each stratum (material)."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    return np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])


def boot_budget(g: pd.DataFrame, batch2: float, rng) -> pd.DataFrame:
    """Budget of each of N_BOOT stratified draws of the tests in ``g``."""
    strata = g["Material"].to_numpy()
    cols = {c: g[c].to_numpy(float) for c in ("VM", "LODO", "ORACLE", "floor2")}
    rows = []
    for _ in range(N_BOOT):
        idx = stratified_indices(strata, rng)
        rows.append(
            budget_levels(
                cols["VM"][idx], cols["LODO"][idx], cols["ORACLE"][idx], cols["floor2"][idx], batch2
            )
        )
    return pd.DataFrame(rows)


def largest_shares(point: dict, lo: dict, hi: dict) -> str:
    """Largest share, and the second when their 95 % intervals overlap (protocol rule)."""
    order = sorted(SHARES, key=lambda s: point[s], reverse=True)
    first, second = order[0], order[1]
    if hi[second] >= lo[first]:
        return f"{first}+{second}"
    return first


# --------------------------------------------------------------------------- data
def load_inputs(ceiling_dir: Path = CEILING_DIR) -> tuple[pd.DataFrame, float]:
    """Assessed life tests with VM, LODO, ORACLE and the squared floor; squared batch scale."""
    tests = pd.read_csv(ceiling_dir / "ceiling_tests.csv")
    mats = pd.read_csv(ceiling_dir / "ceiling_by_material.csv")
    manifest = json.loads((ceiling_dir / "manifest.json").read_text(encoding="utf-8"))
    life = tests[
        (tests["Assessment"] == "fatigue_life")
        & (tests["Role"] == "assessed")
        & tests["Class"].isin(CLASSES)
    ]
    life = life[np.isfinite(life[["VM", "LODO", "ORACLE"]].to_numpy(float)).all(axis=1)]
    floors = mats[mats["Assessment"] == "fatigue_life"].set_index("Material")["floor_loo"]
    life = life.assign(floor2=life["Material"].map(floors) ** 2)
    if life["floor2"].isna().any():
        raise ValueError("a life material has no leave-one-out floor")
    return life.reset_index(drop=True), float(manifest["floor"]["batch"]) ** 2


def summarise(life: pd.DataFrame, batch2: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(SEED)
    sets = [(cls, life[life["Class"] == cls]) for cls in CLASSES] + [(POOLED, life)]
    rows = []
    for name, g in sets:
        point = budget_levels(g["VM"], g["LODO"], g["ORACLE"], g["floor2"], batch2)
        boot = boot_budget(g, batch2, rng)
        lo = boot.quantile(0.025).to_dict()
        hi = boot.quantile(0.975).to_dict()
        row = dict(Class=name, n=len(g), n_materials=g["Material"].nunique())
        for k, v in point.items():
            row[k] = v
            if k not in ("M_B", "M_F"):  # fixed in the stratified bootstrap
                row[f"{k}_lo"], row[f"{k}_hi"] = lo[k], hi[k]
        for k in ("M_VM", "M_LODO", "M_OR", "M_B", "M_F"):
            row[f"rms_{k[2:]}"] = float(np.sqrt(point[k]))
        row["largest"] = largest_shares(point, lo, hi)
        rows.append(row)
    by_class = pd.DataFrame(rows)

    mat_rows = []
    for mat, g in life.groupby("Material"):
        point = budget_levels(g["VM"], g["LODO"], g["ORACLE"], g["floor2"], batch2)
        row = dict(
            Material=mat,
            n=len(g),
            classes="+".join(c for c in CLASSES if (g["Class"] == c).any()),
            **point,
        )
        row["oracle_below_floor"] = bool(point["M_OR"] < point["M_F"])
        mat_rows.append(row)
    return by_class, pd.DataFrame(mat_rows)


# --------------------------------------------------------------------------- manifest
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def write_manifest(out_dir: Path, ceiling_dir: Path, batch2: float) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        git_commit=_git_head(),
        n_boot=N_BOOT,
        seed=SEED,
        batch_scale=float(np.sqrt(batch2)),
        inputs={name: _sha256(ceiling_dir / name) for name in INPUTS},
        outputs={name: _sha256(out_dir / name) for name in OUTPUTS},
    )
    path = out_dir / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return path


def check(out_dir: Path = OUT_DIR, ceiling_dir: Path = CEILING_DIR) -> list[str]:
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
        if _sha256(ceiling_dir / name) != sha
    ]
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"error budget outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    life, batch2 = load_inputs()
    by_class, by_mat = summarise(life, batch2)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    by_class.to_csv(out / "budget_by_class.csv", index=False, float_format="%.6g")
    by_mat.to_csv(out / "budget_by_material.csv", index=False, float_format="%.6g")
    write_manifest(out, CEILING_DIR, batch2)
    show = ["Class", "n", "n_materials", "rms_VM", "rms_LODO", "rms_OR", "rms_F"]
    for s in SHARES:
        show += [s, f"{s}_lo", f"{s}_hi"]
    print(by_class[show + ["largest"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(by_mat.to_string(index=False, float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()

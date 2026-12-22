"""Accuracy ceiling of the criteria: controls, selection without hindsight and a scatter floor.

Implements the pre-registered protocol `docs/research/accuracy-ceiling-protocol.md` (d163,
goal 3) on the frozen v15b cohort and the full pipeline run it was frozen from.

Usage:
    uv run python examples/accuracy_ceiling.py <pipeline_results_dir>
    uv run python examples/accuracy_ceiling.py --check

Estimators, all scored on the pinned shared observation ids of the cohort:

- controls VM and TRESCA (no multiaxial physics): e_L = ln(sigma_eq,a / sigma_fit(N_exp)), with
  sigma_eq,a = sqrt(sigma_a^2 + 3 tau_a^2) or sqrt(sigma_a^2 + 4 tau_a^2) of the harmonic
  amplitudes (phase and means ignored) and sigma_fit the power law of the R = -1 axial design
  tests; for limit states e = ln(sigma_eq,a / sigma_-1);
- PANEL: the methods with full coverage (min / median / max of their RMS);
- LODO: per material, the method with the lowest mean relative error z on the other materials;
- ORACLE: the per-material best method (optimistic bound).

Floor (life only): leave-one-out residual of the axial design fit, read in load; bands: the
in-sample residual and the RMS of the 42CrMo4 batch offsets common to all methods.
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

from multifat.eval.fitting import fit_power_law_with_survival_std  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

COHORT_DIR = REPO_ROOT / "examples" / "data" / "v15b_cohort"
OUT_DIR = REPO_ROOT / "examples" / "data" / "accuracy_ceiling"
FIGURE = REPO_ROOT / "docs" / "images" / "accuracy_ceiling.png"
BATCH_OFFSETS = REPO_ROOT / "examples" / "data" / "batch_comparison" / "42CrMo4" / "own_offsets.csv"
PROTOCOL = REPO_ROOT / "docs" / "research" / "accuracy-ceiling-protocol.md"

N_BOOT = 2000
SEED = 0
LODO_MIN_COVERAGE = 0.75
AMP_TOL = 1e-6  # MPa: amplitudes below are zero
MEAN_TOL = 1.0  # MPa: means below are zero
PHASE_TOL = 1.0  # deg: phase differences below are in phase
CLASSES = ("Umean", "T", "Tmean", "IP", "OP", "IPm", "OPm")
ESTIMATORS = ("VM", "TRESCA", "PANEL_MIN", "PANEL_MED", "PANEL_MAX", "LODO", "ORACLE")


# --------------------------------------------------------------------------- loading classes
def harmonic_components(case: dict) -> dict | None:
    """Axial and shear amplitudes, means and phase of a harmonic case; None for a polygon."""
    h = case.get("harmonics")
    if not isinstance(h, dict):
        return None
    ax = complex(h["S_cos"][1, 1], h["S_sin"][1, 1])
    sh = complex(h["S_cos"][0, 1], h["S_sin"][0, 1])
    radial = math.hypot(h["S_cos"][0, 0], h["S_sin"][0, 0]) + abs(h["S_mean"][0, 0])
    phase = 0.0
    if abs(ax) > AMP_TOL and abs(sh) > AMP_TOL:
        phase = abs((math.degrees(np.angle(sh) - np.angle(ax)) + 180.0) % 360.0 - 180.0)
    return dict(
        sigma_a=abs(ax),
        tau_a=abs(sh),
        sigma_m=float(h["S_mean"][1, 1]),
        tau_m=float(h["S_mean"][0, 1]),
        radial=radial,
        phase=phase,
    )


def loading_class(comp: dict | None) -> str:
    """Class of the protocol: U, Umean, T, Tmean, IP, OP, IPm, OPm; 'polygon' or 'other'."""
    if comp is None:
        return "polygon"
    if comp["radial"] > AMP_TOL:
        return "other"
    has_ax, has_sh = comp["sigma_a"] > AMP_TOL, comp["tau_a"] > AMP_TOL
    has_mean = abs(comp["sigma_m"]) > MEAN_TOL or abs(comp["tau_m"]) > MEAN_TOL
    if has_ax and not has_sh:
        return "Umean" if has_mean else "U"
    if has_sh and not has_ax:
        return "Tmean" if has_mean else "T"
    if not (has_ax or has_sh):
        return "other"
    base = "OP" if comp["phase"] > PHASE_TOL else "IP"
    return base + ("m" if has_mean else "")


def equivalent_amplitudes(comp: dict) -> tuple[float, float]:
    """von Mises and Tresca equivalent amplitudes of the harmonic amplitudes."""
    s, t = comp["sigma_a"], comp["tau_a"]
    return math.sqrt(s * s + 3 * t * t), math.sqrt(s * s + 4 * t * t)


# --------------------------------------------------------------------------- floor
def axial_fit(N: np.ndarray, sigma_a: np.ndarray) -> tuple[float, float]:
    """Power law sigma_a = A N^b of the repository's master-curve fit."""
    fit = fit_power_law_with_survival_std(N, sigma_a)
    return float(fit["A"]), float(fit["b"])


def loo_residuals(N: np.ndarray, sigma_a: np.ndarray) -> np.ndarray:
    """Leave-one-out residuals ln(sigma_a / sigma_fit,-i(N)) of the axial design fit."""
    N, sigma_a = np.asarray(N, float), np.asarray(sigma_a, float)
    out = np.empty(N.size)
    for i in range(N.size):
        keep = np.arange(N.size) != i
        A, b = axial_fit(N[keep], sigma_a[keep])
        out[i] = math.log(sigma_a[i] / (A * N[i] ** b))
    return out


def in_sample_residuals(N: np.ndarray, sigma_a: np.ndarray) -> np.ndarray:
    A, b = axial_fit(N, sigma_a)
    return np.log(np.asarray(sigma_a, float) / (A * np.asarray(N, float) ** b))


# --------------------------------------------------------------------------- statistics
def rms(x) -> float:
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x))) if x.size else float("nan")


def noncons_q95(x) -> float:
    x = np.asarray(x, float)
    return float(np.quantile(np.maximum(0.0, -x), 0.95)) if x.size else float("nan")


def stratified_boot_rms(errors: np.ndarray, strata: np.ndarray, rng) -> np.ndarray:
    """Bootstrap RMS, resampling within each stratum (material)."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    out = np.empty(N_BOOT)
    for k in range(N_BOOT):
        idx = np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])
        out[k] = rms(errors[idx])
    return out


def stratified_boot_diff(a: np.ndarray, b: np.ndarray, strata: np.ndarray, rng) -> np.ndarray:
    """Bootstrap of RMS(a) - RMS(b) on the same resampled tests."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    out = np.empty(N_BOOT)
    for k in range(N_BOOT):
        idx = np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])
        out[k] = rms(a[idx]) - rms(b[idx])
    return out


# --------------------------------------------------------------------------- per-test errors
def _life_errors(results: Path, material: str, ids: set[str]) -> pd.DataFrame:
    rows = []
    for path in sorted(results.glob(f"*_{material}.csv")):
        frame = pd.read_csv(path)
        if frame.empty or "Observation_id" not in frame or "Error_load" not in frame:
            continue
        method = str(frame["Method"].iloc[0])
        if method.endswith("_ext") or str(frame["Material"].iloc[0]) != material:
            continue
        sub = frame[frame["Observation_id"].isin(ids) & (frame["Flag"] == 1)]
        for oid, err in zip(sub["Observation_id"], pd.to_numeric(sub["Error_load"], "coerce")):
            rows.append((method, oid, float(err)))
    return pd.DataFrame(rows, columns=["Method", "Observation_id", "e"])


def _limit_errors(results: Path, material: str, ordered_ids: list[str]) -> pd.DataFrame:
    rows = []
    for path in sorted((results / "FatigueLimit").glob(f"*_{material}_FI.csv")):
        frame = pd.read_csv(path)
        if frame.empty or str(frame["Material"].iloc[0]) != material:
            continue
        method = str(frame["Method"].iloc[0])
        if method.endswith("_ext"):
            continue
        sub = frame[frame["Validation_level"] == "within_batch"]
        if len(sub) != len(ordered_ids):
            continue
        fi = pd.to_numeric(sub["FI_load"], errors="coerce").to_numpy(float)
        with np.errstate(invalid="ignore"):
            errs = np.log1p(fi)
        rows.extend((method, oid, float(e)) for oid, e in zip(ordered_ids, errs))
    return pd.DataFrame(rows, columns=["Method", "Observation_id", "e"])


def collect(results: Path, cohort: FrozenCohort, cells: pd.DataFrame, panels: dict) -> dict:
    """Per-test errors of every estimator, the floor of each life material, and the log."""
    tests, floors, log = [], [], []
    for mc in cohort.materials:
        if mc.cohort_status != "included" or mc.material not in set(cells["Material"]):
            continue
        is_life = mc.assessment == "fatigue_life"
        block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
        kinds = (("case", block["cases"]),) if is_life else (("runout", block["runouts"]),)
        index = {
            v["Observation_id"]: (kind, cid) for (kind, cid), v in observation_index(block).items()
        }
        comp_of = {}
        for kind, cases in kinds:
            for oid, (k, cid) in index.items():
                if k == kind:
                    comp_of[oid] = (
                        harmonic_components(cases[cid]),
                        cases[cid]["meta"]["Nf_cycles"],
                    )
        assessed = [r.observation_id for r in mc.assessed_observations]
        torsion = [
            r.observation_id
            for r in mc.excluded_observations
            if r.loading_role == "reference_torsion"
        ]
        axial = [
            r.observation_id
            for r in mc.excluded_observations
            if r.loading_role == "reference_axial"
        ]

        # axial design fit and floor (life)
        A = b = float("nan")
        if is_life:
            pts = [comp_of[o] for o in axial if o in comp_of and comp_of[o][0] is not None]
            N = np.array([n for _, n in pts], float)
            sa = np.array([c["sigma_a"] for c, _ in pts], float)
            A, b = axial_fit(N, sa)
            loo, ins = loo_residuals(N, sa), in_sample_residuals(N, sa)
            floors.append(
                dict(
                    Material=mc.material,
                    n_design=N.size,
                    b=b,
                    k=-1.0 / b,
                    floor_loo=rms(loo),
                    floor_in_sample=rms(ins),
                )
            )
            err = _life_errors(results, mc.material, set(assessed) | set(torsion))
        else:
            err = _limit_errors(results, mc.material, assessed)
        sigm1 = (
            float(block["material"].get("Tensile_fatigue_limit_MPa") or float("nan"))
            if not is_life
            else float("nan")
        )

        mat_cells = cells[cells["Material"] == mc.material]
        oracle = mat_cells.loc[mat_cells["rms"].idxmin(), "Method"]
        lodo = panels["lodo"][mc.material]
        panel = [m for m in panels[mc.assessment] if m in set(err["Method"])]
        wide = err.pivot_table(index="Observation_id", columns="Method", values="e")
        n_drop = {"polygon": 0, "other": 0, "missing": 0}
        for oid in assessed + (torsion if is_life else []):
            comp, n_exp = comp_of.get(oid, (None, None))
            cls = loading_class(comp)
            if cls in ("polygon", "other"):
                n_drop[cls] += 1
                continue
            if oid not in wide.index:
                n_drop["missing"] += 1
                continue
            vm, tr = equivalent_amplitudes(comp)
            ref = A * n_exp**b if is_life else sigm1
            row = dict(
                Material=mc.material,
                Assessment=mc.assessment,
                Observation_id=oid,
                Class=cls,
                Role="calibration_residual" if oid in torsion else "assessed",
                VM=math.log(vm / ref),
                TRESCA=math.log(tr / ref),
                LODO=wide.at[oid, lodo] if lodo in wide.columns else np.nan,
                ORACLE=wide.at[oid, oracle] if oracle in wide.columns else np.nan,
                LODO_method=lodo,
                ORACLE_method=oracle,
            )
            for m in panel:
                row[f"P:{m}"] = wide.at[oid, m]
            tests.append(row)
        log.append(dict(Material=mc.material, **{f"dropped_{k}": v for k, v in n_drop.items()}))
    return dict(tests=pd.DataFrame(tests), floors=pd.DataFrame(floors), log=pd.DataFrame(log))


# --------------------------------------------------------------------------- selection
def lodo_selection(cells: pd.DataFrame) -> dict[str, str]:
    """Per material, the method with the lowest mean z on the other materials of its kind."""
    out = {}
    for kind, grp in cells.groupby("Assessment"):
        mats = sorted(grp["Material"].unique())
        for held in mats:
            others = grp[grp["Material"] != held]
            on_held = set(grp.loc[grp["Material"] == held, "Method"])
            cov = others.groupby("Method")["Material"].nunique()
            ok = cov[cov >= LODO_MIN_COVERAGE * (len(mats) - 1)].index
            cand = others[others["Method"].isin(ok) & others["Method"].isin(on_held)]
            out[held] = cand.groupby("Method")["z"].mean().idxmin()
    return out


def fixed_panels(cohort_dir: Path) -> dict[str, list[str]]:
    """Methods with full coverage in the frozen life and limit rankings."""
    out = {}
    for kind, name in (("fatigue_life", "life"), ("fatigue_limit", "limit")):
        r = pd.read_csv(cohort_dir / f"ranking_{name}.csv")
        out[kind] = sorted(r.loc[r["K"] == r["K"].max(), "Method"])
    return out


# --------------------------------------------------------------------------- summaries
def summarise(tests: pd.DataFrame, floors: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(SEED)
    panel_cols = [c for c in tests.columns if c.startswith("P:")]
    by_class = []
    for (kind, cls), g in tests.groupby(["Assessment", "Class"], sort=True):
        strata = g["Material"].to_numpy()
        vm = g["VM"].to_numpy(float)
        panel_rms = {c: rms(g[c].dropna()) for c in panel_cols if g[c].notna().all()}
        vals = sorted(panel_rms.values())
        for est in ESTIMATORS:
            if est.startswith("PANEL"):
                if not vals:
                    continue
                pick = {
                    "PANEL_MIN": vals[0],
                    "PANEL_MED": float(np.median(vals)),
                    "PANEL_MAX": vals[-1],
                }[est]
                col = min(panel_rms, key=lambda c: abs(panel_rms[c] - pick))
                e = g[col].to_numpy(float)
            else:
                e = g[est].to_numpy(float)
            ok = np.isfinite(e)
            if ok.sum() < 3:
                continue
            boot = stratified_boot_rms(e[ok], strata[ok], rng)
            diff = stratified_boot_diff(e[ok], vm[ok], strata[ok], rng)
            by_class.append(
                dict(
                    Assessment=kind,
                    Class=cls,
                    Estimator=est,
                    n=int(ok.sum()),
                    n_materials=int(np.unique(strata[ok]).size),
                    rms=rms(e[ok]),
                    rms_lo=float(np.quantile(boot, 0.025)),
                    rms_hi=float(np.quantile(boot, 0.975)),
                    bias=float(np.mean(e[ok])),
                    noncons_q95=noncons_q95(e[ok]),
                    d_vs_vm=rms(e[ok]) - rms(vm[ok]),
                    d_vs_vm_lo=float(np.quantile(diff, 0.025)),
                    d_vs_vm_hi=float(np.quantile(diff, 0.975)),
                )
            )
    by_mat = []
    for (kind, mat), g in tests[tests["Role"] == "assessed"].groupby(["Assessment", "Material"]):
        row = dict(
            Assessment=kind,
            Material=mat,
            n=len(g),
            LODO_method=g["LODO_method"].iloc[0],
            ORACLE_method=g["ORACLE_method"].iloc[0],
        )
        for est in ("VM", "TRESCA", "LODO", "ORACLE"):
            row[f"rms_{est}"] = rms(g[est].dropna())
        panel = [rms(g[c]) for c in panel_cols if g[c].notna().all()]
        row["rms_PANEL_MED"] = float(np.median(panel)) if panel else float("nan")
        by_mat.append(row)
    by_mat = pd.DataFrame(by_mat)
    if not floors.empty:
        by_mat = by_mat.merge(floors, on="Material", how="left")
    return pd.DataFrame(by_class), by_mat


def batch_band() -> float:
    """RMS of the 42CrMo4 batch offsets common to all methods."""
    off = pd.read_csv(BATCH_OFFSETS)
    return rms(off["offset"].to_numpy(float))


def plot(by_class: pd.DataFrame, floor: dict, path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    life = by_class[by_class["Assessment"] == "fatigue_life"]
    classes = [c for c in CLASSES if c in set(life["Class"])]
    fig, ax = plt.subplots(figsize=(8.0, 4.2), dpi=150)
    x = np.arange(len(classes))
    series = (
        ("VM", "von Mises (control)", "#9a9a9a"),
        ("TRESCA", "Tresca (control)", "#c9c9c9"),
        ("LODO", "selected without the dataset", "#1f5fa8"),
        ("ORACLE", "best in hindsight", "#8fb8e8"),
    )
    width = 0.2
    for j, (est, label, color) in enumerate(series):
        y = [
            (
                life[(life["Class"] == c) & (life["Estimator"] == est)]["rms"].squeeze()
                if not life[(life["Class"] == c) & (life["Estimator"] == est)].empty
                else np.nan
            )
            for c in classes
        ]
        ax.bar(x + (j - 1.5) * width, y, width, label=label, color=color)
    lo = [
        life[(life["Class"] == c) & (life["Estimator"] == "PANEL_MIN")]["rms"].squeeze()
        for c in classes
    ]
    hi = [
        life[(life["Class"] == c) & (life["Estimator"] == "PANEL_MAX")]["rms"].squeeze()
        for c in classes
    ]
    for xi, a, b in zip(x, lo, hi):
        ax.plot([xi + 0.42, xi + 0.42], [a, b], color="k", lw=1.2)
    ax.plot([], [], color="k", lw=1.2, label="full-coverage panel (min-max)")
    ax.axhspan(
        floor["in_sample"],
        floor["loo"],
        color="#e8c547",
        alpha=0.35,
        label="scatter floor (in-sample to LOO)",
    )
    ax.axhline(floor["batch"], color="#b5651d", ls="--", lw=1, label="42CrMo4 batch offsets (RMS)")
    n_vm = [
        int(life[(life["Class"] == c) & (life["Estimator"] == "VM")]["n"].squeeze())
        for c in classes
    ]
    labels = [f"{c}{'*' if c == 'T' else ''}\nn={n}" for c, n in zip(classes, n_vm)]
    ax.set_xticks(x, labels)
    ax.text(
        0.0,
        -0.2,
        "* calibration residual: torsion tests also fix the constants; "
        "methods designed on torsion do not score them",
        transform=ax.transAxes,
        fontsize=6.5,
    )
    ax.set_ylabel(r"RMS of $e_L = \ln(1/s^*)$")
    ax.set_title("Fatigue-life datasets: error by loading class")
    ax.legend(fontsize=7, ncol=2, frameon=False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


# --------------------------------------------------------------------------- manifest
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


OUTPUTS = (
    "ceiling_by_class.csv",
    "ceiling_by_material.csv",
    "ceiling_tests.csv",
    "ceiling_log.csv",
)


def write_manifest(out_dir: Path, cohort: FrozenCohort, floor: dict) -> Path:
    manifest = dict(
        protocol=str(PROTOCOL.relative_to(REPO_ROOT).as_posix()),
        protocol_sha256=_sha256(PROTOCOL),
        cohort_id=cohort.cohort_id,
        cohort_manifest_sha256=_sha256(COHORT_DIR / "cohort_manifest.json"),
        git_commit=_git_head(),
        implementation_revision=IMPLEMENTATION_REVISION,
        n_boot=N_BOOT,
        seed=SEED,
        floor=floor,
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
    if _sha256(COHORT_DIR / "cohort_manifest.json") != manifest["cohort_manifest_sha256"]:
        problems.append("cohort manifest changed since the run")
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"accuracy ceiling outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")

    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    cells = pd.read_csv(COHORT_DIR / "cell_stats_all.csv")
    panels = fixed_panels(COHORT_DIR)
    panels["lodo"] = lodo_selection(cells)
    data = collect(args.results_dir, cohort, cells, panels)
    by_class, by_mat = summarise(data["tests"], data["floors"])
    fl = data["floors"]
    floor = dict(
        loo=float(fl["floor_loo"].median()),
        in_sample=float(fl["floor_in_sample"].median()),
        batch=batch_band(),
        k_median=float(fl["k"].median()),
    )
    by_class["life_factor"] = np.where(
        by_class["Assessment"] == "fatigue_life",
        np.exp(floor["k_median"] * by_class["rms"]),
        np.nan,
    )
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    by_class.to_csv(out / "ceiling_by_class.csv", index=False, float_format="%.6g")
    by_mat.to_csv(out / "ceiling_by_material.csv", index=False, float_format="%.6g")
    keep = [c for c in data["tests"].columns if not c.startswith("P:")]
    data["tests"][keep].to_csv(out / "ceiling_tests.csv", index=False, float_format="%.6g")
    data["log"].to_csv(out / "ceiling_log.csv", index=False)
    plot(by_class, floor, FIGURE)
    write_manifest(out, cohort, floor)
    print(f"floor: {floor}")
    print(by_class.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()

"""Value of calibration information: axial S-N (L1) against axial plus torsion S-N (L2).

Implements the pre-registered protocol `docs/research/value-of-information-protocol.md` (d163,
goal 4, minimal) on the frozen v15b cohort.

Usage:
    uv run python examples/value_of_information.py               # L1 vs L2 (workbooks only)
    uv run python examples/value_of_information.py <pipeline_results_dir> \
        --transfer-dir <transfer_results_dir>                    # + Su-normalised cross batch
    uv run python examples/value_of_information.py --check

L1 vs L2, physics held fixed: the quadratic interaction of the harmonic amplitudes,
e_L = ln sqrt((sigma_a / sigma_fit(N))^2 + (tau_a / tau_fit(N))^2), with sigma_fit the axial
design curve of the R = -1 axial reference tests and tau_fit = sigma_fit / sqrt(3) (L1, von
Mises; Tresca: / 2) or the power law of the R = -1 torsion reference tests (L2). Held-out tests:
the assessed observations of the v15b life cohort; paired bootstrap within material.

Cross batch (42CrMo4): each batch predicted from another one (`multifat-pipeline
--design-material`), with and without the allowable load scaled by Su_target / Su_design.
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
    _git_head,
    _life_errors,
    _sha256,
    axial_fit,
    fixed_panels,
    harmonic_components,
    rms,
)
from multifat.eval.fitting import fit_power_law_with_survival_std  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

OUT_DIR = REPO_ROOT / "examples" / "data" / "value_of_information"
CEILING_TESTS = REPO_ROOT / "examples" / "data" / "accuracy_ceiling" / "ceiling_tests.csv"
FAMILIES = REPO_ROOT / "examples" / "data" / "material_families.json"
PROTOCOL = REPO_ROOT / "docs" / "research" / "value-of-information-protocol.md"
N_BOOT = 2000
SEED = 0
N_REF = 1e5  # cycles: life of the reported torsion / axial strength ratio
VON_MISES = 1.0 / math.sqrt(3.0)
TRESCA = 0.5
CLASSES = ("Umean", "Tmean", "IP", "OP", "IPm", "OPm")
SHEAR_CLASSES = ("Tmean", "IP", "OP", "IPm", "OPm")
COMPARISONS = (  # (name, a, b): Delta = RMS(a) - RMS(b)
    ("L2-L1_VM", "L2", "L1_VM"),
    ("L2-L1_TRESCA", "L2", "L1_TRESCA"),
    ("L2-LODO", "L2", "LODO"),
    ("L2-ORACLE", "L2", "ORACLE"),
)
OUTPUTS = (
    "voi_tests.csv",
    "voi_by_class.csv",
    "voi_by_material.csv",
    "voi_figure_levels.csv",
    "voi_figure_delta.csv",
)
# estimator ids of the figure tables (figures/tikz/fig_value_information.tex of the article)
FIGURE_IDS = {"LODO": 0, "ORACLE": 1, "PROBE": 2}
CROSS_OUTPUTS = ("voi_cross_batch.csv", "voi_cross_batch_summary.csv")


# --------------------------------------------------------------------------- predictor
def quadratic_load_error(sigma_a, tau_a, sigma_fit, tau_fit):
    """e_L = ln sqrt((sigma_a / sigma_fit)^2 + (tau_a / tau_fit)^2) at the life of the test."""
    sigma_a, tau_a = np.asarray(sigma_a, float), np.asarray(tau_a, float)
    return 0.5 * np.log((sigma_a / sigma_fit) ** 2 + (tau_a / tau_fit) ** 2)


def su_shift(errors, su_target: float, su_design: float):
    """Load errors after scaling the allowable load by r = Su_target / Su_design."""
    return np.asarray(errors, float) - math.log(su_target / su_design)


# --------------------------------------------------------------------------- statistics
def strata_indices(strata: np.ndarray) -> list[np.ndarray]:
    return [np.flatnonzero(strata == s) for s in np.unique(strata)]


def paired_bootstrap(a: np.ndarray, b: np.ndarray, strata: np.ndarray, rng) -> np.ndarray:
    """Bootstrap of RMS(a) - RMS(b) on the same tests resampled within each stratum."""
    groups = strata_indices(strata)
    out = np.empty(N_BOOT)
    for k in range(N_BOOT):
        idx = np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])
        out[k] = rms(a[idx]) - rms(b[idx])
    return out


# --------------------------------------------------------------------------- data
def _reference_points(block: dict, index: dict, ids: list[str], component: str):
    """(N, amplitude) of the R = -1 reference tests `ids` (harmonic cases only)."""
    N, amp = [], []
    for oid in ids:
        kind, cid = index.get(oid, (None, None))
        if kind != "case":
            continue
        comp = harmonic_components(block["cases"][cid])
        if comp is None:
            continue
        N.append(block["cases"][cid]["meta"]["Nf_cycles"])
        amp.append(comp[component])
    return np.asarray(N, float), np.asarray(amp, float)


def material_inputs(mc) -> dict:
    """Workbook block, observation index and the axial and torsion reference fits."""
    block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
    index = {v["Observation_id"]: (k, c) for (k, c), v in observation_index(block).items()}
    axial = [
        r.observation_id for r in mc.excluded_observations if r.loading_role == "reference_axial"
    ]
    torsion = [
        r.observation_id for r in mc.excluded_observations if r.loading_role == "reference_torsion"
    ]
    Na, sa = _reference_points(block, index, axial, "sigma_a")
    Nt, ta = _reference_points(block, index, torsion, "tau_a")
    A, b = axial_fit(Na, sa)
    tfit = fit_power_law_with_survival_std(Nt, ta) if Nt.size else None
    return dict(
        block=block,
        index=index,
        A=A,
        b=b,
        torsion_fit=tfit,
        torsion_range=(float(Nt.min()), float(Nt.max())) if Nt.size else (np.nan, np.nan),
        n_axial=int(Na.size),
        n_torsion=int(Nt.size),
        su=float(block["material"].get("Tensile_strength_MPa") or np.nan),
    )


def collect(cohort: FrozenCohort, ceiling: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-test errors at L1 and L2, and the per-material torsion fits."""
    assessed = ceiling[(ceiling["Assessment"] == "fatigue_life") & (ceiling["Role"] == "assessed")]
    tests, mats = [], []
    for mc in cohort.materials:
        if mc.material not in set(assessed["Material"]):
            continue
        inp = material_inputs(mc)
        tf = inp["torsion_fit"]
        ok = tf is not None and bool(tf["identifiable"])
        At, bt = (tf["A"], tf["b"]) if ok else (np.nan, np.nan)
        mats.append(
            dict(
                Material=mc.material,
                n_axial=inp["n_axial"],
                n_torsion=inp["n_torsion"],
                torsion_identifiable=ok,
                torsion_reason=(tf or {}).get("reason", "no torsion reference tests"),
                b_axial=inp["b"],
                b_torsion=bt,
                ratio_at_1e5=(At * N_REF**bt) / (inp["A"] * N_REF ** inp["b"]) if ok else np.nan,
            )
        )
        if not ok:
            continue
        lo, hi = inp["torsion_range"]
        for row in assessed[assessed["Material"] == mc.material].itertuples():
            kind, cid = inp["index"][row.Observation_id]
            case = inp["block"]["cases"][cid]
            comp = harmonic_components(case)
            n_exp = case["meta"]["Nf_cycles"]
            s_fit = inp["A"] * n_exp ** inp["b"]
            t_fit = At * n_exp**bt
            tests.append(
                dict(
                    Material=mc.material,
                    Observation_id=row.Observation_id,
                    Class=row.Class,
                    N_exp=n_exp,
                    L1_VM=float(
                        quadratic_load_error(
                            comp["sigma_a"], comp["tau_a"], s_fit, s_fit * VON_MISES
                        )
                    ),
                    L1_TRESCA=float(
                        quadratic_load_error(comp["sigma_a"], comp["tau_a"], s_fit, s_fit * TRESCA)
                    ),
                    L2=float(quadratic_load_error(comp["sigma_a"], comp["tau_a"], s_fit, t_fit)),
                    torsion_extrapolated=bool(n_exp < lo or n_exp > hi),
                    VM_ceiling=row.VM,
                    LODO=row.LODO,
                    ORACLE=row.ORACLE,
                    LODO_method=row.LODO_method,
                    ORACLE_method=row.ORACLE_method,
                )
            )
    return pd.DataFrame(tests), pd.DataFrame(mats)


def by_class(tests: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    rows = []
    groups = [(c, tests[tests["Class"] == c]) for c in CLASSES if c in set(tests["Class"])]
    groups.append(("shear_pooled", tests[tests["Class"].isin(SHEAR_CLASSES)]))
    for cls, g in groups:
        for name, a, b in COMPARISONS:
            ea, eb = g[a].to_numpy(float), g[b].to_numpy(float)
            ok = np.isfinite(ea) & np.isfinite(eb)
            if ok.sum() < 3:
                continue
            strata = g["Material"].to_numpy()[ok]
            boot = paired_bootstrap(ea[ok], eb[ok], strata, rng)
            rows.append(
                dict(
                    Class=cls,
                    Comparison=name,
                    n=int(ok.sum()),
                    n_materials=int(np.unique(strata).size),
                    rms_a=rms(ea[ok]),
                    rms_b=rms(eb[ok]),
                    bias_a=float(ea[ok].mean()),
                    bias_b=float(eb[ok].mean()),
                    delta_rms=rms(ea[ok]) - rms(eb[ok]),
                    lo=float(np.quantile(boot, 0.025)),
                    hi=float(np.quantile(boot, 0.975)),
                    se=float(np.std(boot, ddof=1)),
                    n_torsion_extrapolated=int(g["torsion_extrapolated"].to_numpy()[ok].sum()),
                )
            )
    return pd.DataFrame(rows)


def by_material(tests: pd.DataFrame, mats: pd.DataFrame) -> pd.DataFrame:
    shear = tests[tests["Class"].isin(SHEAR_CLASSES)]
    rows = []
    for mat, g in shear.groupby("Material"):
        rows.append(
            dict(
                Material=mat,
                n_shear=len(g),
                rms_L1_VM=rms(g["L1_VM"]),
                rms_L1_TRESCA=rms(g["L1_TRESCA"]),
                rms_L2=rms(g["L2"]),
                rms_LODO=rms(g["LODO"].dropna()),
            )
        )
    return mats.merge(pd.DataFrame(rows), on="Material", how="left")


def figure_tables(tests: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Tables for the article figure, pooled over the classes with shear.

    Levels: the fixed-physics probe (PROBE) at L1 (von Mises substitute) and L2, and the
    criteria of the ceiling run (LODO, ORACLE), which use the full calibration information of
    the pipeline and are placed at L2; all on the same tests (finite for every estimator).
    Delta: per material, RMS(L2) - RMS(L1) of the probe with the standard error of a bootstrap
    of its tests (2000 draws, seed 0).
    """
    shear = tests[tests["Class"].isin(SHEAR_CLASSES)]
    shear = shear[np.isfinite(shear[["L1_VM", "L2", "LODO", "ORACLE"]].to_numpy(float)).all(1)]
    strata = shear["Material"].to_numpy()
    groups = strata_indices(strata)
    rng = np.random.default_rng(SEED)
    rows = []
    for est, level, col in (
        ("LODO", 2, "LODO"),
        ("ORACLE", 2, "ORACLE"),
        ("PROBE", 1, "L1_VM"),
        ("PROBE", 2, "L2"),
    ):
        e = shear[col].to_numpy(float)
        boot = np.array(
            [
                rms(e[np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])])
                for _ in range(N_BOOT)
            ]
        )
        rows.append(
            dict(
                estimator=est,
                estimator_id=FIGURE_IDS[est],
                level=level,
                label=f"L{level}",
                rms=rms(e),
                rms_lo=float(np.quantile(boot, 0.025)),
                rms_hi=float(np.quantile(boot, 0.975)),
                n_tests=int(e.size),
                n_materials=int(np.unique(strata).size),
            )
        )
    levels = pd.DataFrame(rows)
    deltas = []
    mats = sorted(shear["Material"].unique())
    for y, mat in enumerate(mats, start=1):
        g = shear[shear["Material"] == mat]
        a, b = g["L2"].to_numpy(float), g["L1_VM"].to_numpy(float)
        boot = paired_bootstrap(a, b, np.zeros(a.size), rng)
        deltas.append(
            dict(
                y=y,
                label=mat.replace("_", r"\_"),
                material=mat,
                step_id=1,
                step="L2 - L1",
                delta=rms(a) - rms(b),
                se=float(np.std(boot, ddof=1)),
                n_tests=int(a.size),
            )
        )
    return levels, pd.DataFrame(deltas)


# --------------------------------------------------------------------------- cross batch
def cross_batch(
    results: Path, transfer: Path, cohort: FrozenCohort, panel: list[str], ceiling: pd.DataFrame
) -> pd.DataFrame:
    """Per test, method and design -> target pair: own, transfer and Su-scaled transfer errors."""
    batches = json.loads(FAMILIES.read_text(encoding="utf-8"))["42CrMo4"]["batches"]
    mcs = {mc.material: mc for mc in cohort.materials if mc.material in batches}
    inputs = {b: material_inputs(mcs[b]) for b in batches}
    rows = []
    for target in batches:
        ids = [r.observation_id for r in mcs[target].assessed_observations]
        own = _life_errors(results, target, set(ids))
        own = own[own["Method"].isin(panel)]
        vm_own = ceiling[(ceiling["Material"] == target) & ceiling["Observation_id"].isin(ids)]
        own = pd.concat(
            [
                own,
                pd.DataFrame(
                    dict(Method="VM", Observation_id=vm_own["Observation_id"], e=vm_own["VM"])
                ),
            ]
        )
        for design in (b for b in batches if b != target):
            label = f"{target}_from_{design}"
            tr = _life_errors(transfer, label, set(ids))
            tr = tr[tr["Method"].isin(panel)]
            # von Mises control on the axial curve of the design batch
            inp_t, inp_d = inputs[target], inputs[design]
            vm_rows = []
            for oid in ids:
                kind, cid = inp_t["index"][oid]
                case = inp_t["block"]["cases"][cid]
                comp = harmonic_components(case)
                if comp is None:
                    continue
                s_fit = inp_d["A"] * case["meta"]["Nf_cycles"] ** inp_d["b"]
                e = quadratic_load_error(comp["sigma_a"], comp["tau_a"], s_fit, s_fit * VON_MISES)
                vm_rows.append(("VM", oid, float(e)))
            tr = pd.concat([tr, pd.DataFrame(vm_rows, columns=["Method", "Observation_id", "e"])])
            j = tr.merge(own, on=["Method", "Observation_id"], suffixes=("_transfer", "_own"))
            j = j[np.isfinite(j["e_transfer"]) & np.isfinite(j["e_own"])]
            j = j[
                j["Observation_id"].isin(
                    set(ceiling.loc[ceiling["Material"] == target, "Observation_id"])
                )
            ]
            j["e_transfer_su"] = su_shift(j["e_transfer"], inp_t["su"], inp_d["su"])
            j["Target"], j["Design"] = target, design
            j["Su_target"], j["Su_design"] = inp_t["su"], inp_d["su"]
            rows.append(j)
    out = pd.concat(rows, ignore_index=True)
    cols = ["Method", "Design", "Target", "Observation_id", "Su_design", "Su_target"]
    return out[cols + ["e_own", "e_transfer", "e_transfer_su"]]


def cross_batch_summary(cb: pd.DataFrame, panel: list[str]) -> pd.DataFrame:
    """Per method (pooled over pairs) and the panel median, with the paired bootstrap."""
    rng = np.random.default_rng(SEED)
    targets = sorted(cb["Target"].unique())
    test_ids = {t: sorted(cb.loc[cb["Target"] == t, "Observation_id"].unique()) for t in targets}
    methods = [m for m in [*panel, "VM"] if m in set(cb["Method"])]
    # errors[(method, target)] = DataFrame indexed by Observation_id, one column per design pair
    cube = {}
    for (m, t), g in cb.groupby(["Method", "Target"]):
        cube[(m, t)] = {
            state: g.pivot(index="Observation_id", columns="Design", values=f"e_{state}")
            for state in ("own", "transfer", "transfer_su")
        }

    def pooled(m, sample):
        vals = {s: [] for s in ("own", "transfer", "transfer_su")}
        for t in targets:
            if (m, t) not in cube:
                continue
            for s in vals:
                tab = cube[(m, t)][s].reindex(sample[t])
                vals[s].append(tab.to_numpy(float).ravel())
        vals = {s: np.concatenate(v) for s, v in vals.items()}
        ok = np.isfinite(vals["own"]) & np.isfinite(vals["transfer"])
        return {s: rms(v[ok]) for s, v in vals.items()} | {"n": int(ok.sum())}

    base = {t: np.asarray(test_ids[t]) for t in targets}
    point = {m: pooled(m, base) for m in methods}
    boots = {m: [] for m in methods}
    for _ in range(N_BOOT):
        sample = {t: ids[rng.integers(0, ids.size, ids.size)] for t, ids in base.items()}
        for m in methods:
            boots[m].append(pooled(m, sample))
    rows = []
    for m in methods:
        p, b = point[m], pd.DataFrame(boots[m])
        d_su = b["transfer_su"] - b["transfer"]
        d_tr = b["transfer"] - b["own"]
        rows.append(
            dict(
                Method=m,
                n=p["n"],
                rms_own=p["own"],
                rms_transfer=p["transfer"],
                rms_transfer_su=p["transfer_su"],
                d_transfer_own=p["transfer"] - p["own"],
                d_transfer_own_lo=float(np.quantile(d_tr, 0.025)),
                d_transfer_own_hi=float(np.quantile(d_tr, 0.975)),
                d_su_transfer=p["transfer_su"] - p["transfer"],
                d_su_transfer_lo=float(np.quantile(d_su, 0.025)),
                d_su_transfer_hi=float(np.quantile(d_su, 0.975)),
                d_su_transfer_se=float(np.std(d_su, ddof=1)),
                fraction_recovered=(p["transfer"] - p["transfer_su"]) / (p["transfer"] - p["own"]),
            )
        )
    table = pd.DataFrame(rows)
    pm = [m for m in panel if m in point]
    med = {
        s: float(np.median([point[m][s] for m in pm])) for s in ("own", "transfer", "transfer_su")
    }
    draws = {
        k: np.array(
            [np.median([boots[m][i][a] - boots[m][i][b] for m in pm]) for i in range(N_BOOT)]
        )
        for k, a, b in (("su", "transfer_su", "transfer"), ("tr", "transfer", "own"))
    }
    d_su = float(np.median([point[m]["transfer_su"] - point[m]["transfer"] for m in pm]))
    d_tr = float(np.median([point[m]["transfer"] - point[m]["own"] for m in pm]))
    frac = [
        (point[m]["transfer"] - point[m]["transfer_su"]) / (point[m]["transfer"] - point[m]["own"])
        for m in pm
    ]
    summary = dict(
        Method="PANEL_MEDIAN",
        n=int(np.median([point[m]["n"] for m in pm])),
        rms_own=med["own"],
        rms_transfer=med["transfer"],
        rms_transfer_su=med["transfer_su"],
        d_transfer_own=d_tr,
        d_transfer_own_lo=float(np.quantile(draws["tr"], 0.025)),
        d_transfer_own_hi=float(np.quantile(draws["tr"], 0.975)),
        d_su_transfer=d_su,
        d_su_transfer_lo=float(np.quantile(draws["su"], 0.025)),
        d_su_transfer_hi=float(np.quantile(draws["su"], 0.975)),
        d_su_transfer_se=float(np.std(draws["su"], ddof=1)),
        fraction_recovered=float(np.median(frac)),
    )
    return pd.concat([pd.DataFrame([summary]), table], ignore_index=True)


# --------------------------------------------------------------------------- manifest
def write_manifest(out_dir: Path, cohort: FrozenCohort, names, extra: dict) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        cohort_id=cohort.cohort_id,
        cohort_manifest_sha256=_sha256(COHORT_DIR / "cohort_manifest.json"),
        ceiling_tests_sha256=_sha256(CEILING_TESTS),
        git_commit=_git_head(),
        implementation_revision=IMPLEMENTATION_REVISION,
        n_boot=N_BOOT,
        seed=SEED,
        **extra,
        outputs={name: _sha256(out_dir / name) for name in names},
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
    if _sha256(CEILING_TESTS) != manifest["ceiling_tests_sha256"]:
        problems.append("ceiling_tests.csv changed since the run")
    if _sha256(PROTOCOL) != manifest["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "results_dir", type=Path, nargs="?", help="full pipeline output dir (own-batch errors)"
    )
    parser.add_argument("--transfer-dir", type=Path, help="42CrMo4 cross-batch transfer runs")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"value-of-information outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.transfer_dir is not None and args.results_dir is None:
        parser.error("--transfer-dir needs the pipeline results_dir for the own-batch errors")

    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    ceiling = pd.read_csv(CEILING_TESTS)
    tests, mats = collect(cohort, ceiling)
    max_dev = float(np.max(np.abs(tests["L1_VM"] - tests["VM_ceiling"])))
    if max_dev > 1e-5:  # CSV precision of ceiling_tests.csv (6 significant digits)
        raise SystemExit(f"L1 (von Mises) departs from the ceiling control by {max_dev:.2e}")
    classes = by_class(tests)
    materials = by_material(tests, mats)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    tests.drop(columns=["VM_ceiling"]).to_csv(out / "voi_tests.csv", **fmt)
    classes.to_csv(out / "voi_by_class.csv", **fmt)
    materials.to_csv(out / "voi_by_material.csv", **fmt)
    levels, deltas = figure_tables(tests)
    levels.to_csv(out / "voi_figure_levels.csv", **fmt)
    deltas.to_csv(out / "voi_figure_delta.csv", **fmt)
    names = list(OUTPUTS)
    extra = dict(l1_vs_ceiling_vm_max_abs=max_dev)
    if args.transfer_dir is not None:
        panel = fixed_panels(COHORT_DIR)["fatigue_life"]
        cb = cross_batch(args.results_dir, args.transfer_dir, cohort, panel, ceiling)
        cb.to_csv(out / "voi_cross_batch.csv", **fmt)
        cross_batch_summary(cb, panel).to_csv(out / "voi_cross_batch_summary.csv", **fmt)
        names += list(CROSS_OUTPUTS)
        extra["cross_batch_panel"] = panel
    write_manifest(out, cohort, names, extra)
    with pd.option_context("display.width", 200):
        print(materials.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        print(classes.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        if args.transfer_dir is not None:
            print(
                pd.read_csv(out / "voi_cross_batch_summary.csv").to_string(
                    index=False, float_format=lambda v: f"{v:.3f}"
                )
            )


if __name__ == "__main__":
    main()

"""Per-test predicted and experimental lives for the classic figures of the accuracy-ceiling article (P1).

Descriptive export, no new statistics and no protocol: the estimators, tests and exclusions are
those of the round-3 design analyses (`examples/round3_design.py`, branch feat/p1-r2-design),
re-expressed as lives so that the results can be drawn as the usual predicted-versus-experimental
life diagram and as an S-N chart. Note: `docs/research/round3-classic-export.md`.

Usage:
    uv run python examples/round3_classic_export.py <pipeline_results_dir> \
        --design-numbers <d3_design_numbers.csv>
    uv run python examples/round3_classic_export.py --check

Tests: the 339 assessed fatigue-life tests of the v15b cohort in the classes Um, Tm, IP, OP, IPm,
OPm (11 datasets; `examples.error_budget_goodman.load_budget_tests`).

Predicted lives N_pred (load errors e as in the earlier scripts; k = -1/b of the axial fit):

- VM control and Goodman (axial mean): inverse of the axial power law sigma = A N^b at the
  equivalent amplitude, i.e. exactly N_exp exp(-k e);
- GP rule (Gough-Pollard ellipse on the axial and torsion reference curves of the dataset): the
  root N of (sigma_a / sigma_fit(N))^2 + (tau_a / tau_fit(N))^2 = 1, its own life; on tests
  without shear the rule is the VM control (as in round3_design.load_tests);
- simple rule: GP rule on IP and OP, Goodman (axial mean) on Um, Tm, IPm, OPm;
- LODO and oracle: `Nf_expected` of the selected method in the pipeline run; when the run gives
  no life (master curve too flat, `Metric_mode` DP_DIFF), N_exp exp(-k e) with the dataset k,
  flagged `life_from_load_error`.

Check: the shares within a life factor of 2 and 3 computed from the exported pairs are compared
with `d3_design_numbers.csv` (which uses |k e|); tolerance 0.05 on the pooled sets, declared
before the run. Cells outside it are recorded in the manifest, not hidden; `--check` fails only
if the drawn set (all 339 tests) is outside it or an output changed.

Second export (42CrMo4_FABEST, tube): axial and torsion reference tests, their power-law fits,
and the multiaxial tests as equivalent amplitudes of the VM control and of the GP rule.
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
from scipy import optimize

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    COHORT_DIR,
    equivalent_amplitudes,
    harmonic_components,
)
from examples.error_budget_goodman import goodman_amplitude, load_budget_tests  # noqa: E402
from examples.value_of_information import (  # noqa: E402
    VON_MISES,
    material_inputs,
    quadratic_load_error,
)
from multifat.report.cohort import FrozenCohort  # noqa: E402

DATA = REPO_ROOT / "examples" / "data"
OUT_DIR = DATA / "round3_classic"
NOTE = REPO_ROOT / "docs" / "research" / "round3-classic-export.md"
COHORT_MANIFEST = COHORT_DIR / "cohort_manifest.json"
CEILING_DIR = DATA / "accuracy_ceiling"
INPUTS = {
    "ceiling_tests.csv": CEILING_DIR / "ceiling_tests.csv",
    "ceiling_by_material.csv": CEILING_DIR / "ceiling_by_material.csv",
    "voi_tests.csv": DATA / "value_of_information" / "voi_tests.csv",
    "cv_oracle_tests.csv": DATA / "error_budget" / "cv_oracle_tests.csv",
    "cohort_manifest.json": COHORT_MANIFEST,
}
OUTPUTS = (
    "classic_life_pairs.csv",
    "classic_life_check.csv",
    "classic_sn_reference_tests.csv",
    "classic_sn_curves.csv",
    "classic_sn_multiaxial.csv",
)
ZERO_MEAN = ("IP", "OP")
CLASSES = ("Umean", "Tmean", "IP", "OP", "IPm", "OPm")
ESTIMATORS = ("VM", "SIMPLE", "LODO", "ORACLE")
SN_MATERIAL = "42CrMo4_FABEST"
LN2, LN3 = math.log(2.0), math.log(3.0)
SHARE_TOL = 0.05  # pooled sets: |share(pairs) - share(d3)|
# pooled sets of d3_design_numbers.csv used by the check, and the classes they hold
CHECK_SETS = (
    ("all_life", CLASSES),
    ("zero_mean", ZERO_MEAN),
    ("mean_stress", ("Tmean", "IPm", "OPm")),
    ("no_Umean", ("Tmean", "IP", "OP", "IPm", "OPm")),
)
# the d3 estimators whose shares make up each exported estimator, per class
D3_SOURCE = {"VM": "VM", "LODO": "LODO", "ORACLE": "ORACLE"}


# --------------------------------------------------------------------------- small helpers
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def power_law_life(amplitude: float, A: float, b: float) -> float:
    """N such that amplitude = A N^b."""
    return float((amplitude / A) ** (1.0 / b))


def gp_life(sigma_a: float, tau_a: float, A: float, b: float, At: float, bt: float) -> float:
    """Root N of (sigma_a / (A N^b))^2 + (tau_a / (At N^bt))^2 = 1 (GP ellipse, own life).

    With b, bt < 0 the left side grows monotonically with N, so the root is unique.
    """

    def g(x: float) -> float:
        n = 10.0**x
        return math.log((sigma_a / (A * n**b)) ** 2 + (tau_a / (At * n**bt)) ** 2)

    return float(10.0 ** optimize.brentq(g, -30.0, 120.0, xtol=1e-12))


def gp_equivalent_amplitude(sigma_a, tau_a, n, A, b, At, bt) -> float:
    """Axial-equivalent amplitude of the GP rule at life n: sigma_fit(n) exp(e_GP(n))."""
    s_fit, t_fit = A * n**b, At * n**bt
    return float(s_fit * math.exp(quadratic_load_error(sigma_a, tau_a, s_fit, t_fit)))


def life_share(ln_ratio: np.ndarray, factor_ln: float) -> float:
    return float(np.mean(np.abs(ln_ratio) <= factor_ln))


# --------------------------------------------------------------------------- per-test lives
def method_lives(results: Path, method: str, material: str) -> pd.DataFrame:
    frame = pd.read_csv(results / f"{method}_{material}.csv")
    frame = frame[frame["Observation_id"].notna()]
    cols = ["Observation_id", "Nf_exp", "Nf_expected", "Error_load", "Metric_mode", "Test_status"]
    return frame[cols].drop_duplicates("Observation_id").set_index("Observation_id")


def life_pairs(results: Path) -> pd.DataFrame:
    cohort = FrozenCohort.from_json(COHORT_MANIFEST)
    life, _ = load_budget_tests()
    k = pd.read_csv(INPUTS["ceiling_by_material.csv"])
    k = k[k["Assessment"] == "fatigue_life"].set_index("Material")["k"]
    voi = pd.read_csv(INPUTS["voi_tests.csv"]).set_index(["Material", "Observation_id"])
    rows = []
    for mc in cohort.materials:
        g = life[life["Material"] == mc.material]
        if g.empty:
            continue
        inp = material_inputs(mc)
        A, b = inp["A"], inp["b"]
        tf = inp["torsion_fit"]
        has_t = tf is not None and bool(tf["identifiable"])
        At, bt = (float(tf["A"]), float(tf["b"])) if has_t else (math.nan, math.nan)
        kk = float(k[mc.material])
        if abs(kk + 1.0 / b) > 1e-4 * kk:
            raise SystemExit(f"{mc.material}: k of the ceiling run differs from the axial fit")
        runs = {
            m: method_lives(results, m, mc.material)
            for m in set(g["LODO_method"]) | set(g["ORACLE_method"])
        }
        for r in g.itertuples():
            kind, cid = inp["index"][r.Observation_id]
            case = (inp["block"]["cases"] if kind == "case" else inp["block"]["runouts"])[cid]
            comp = harmonic_components(case)
            n_exp = float(case["meta"]["Nf_cycles"])
            vm, _ = equivalent_amplitudes(comp)
            row = dict(
                Material=mc.material, Observation_id=r.Observation_id, Class=r.Class,
                kind=kind, N_exp=n_exp, k=kk, k_fit=-1.0 / b, sigma_a=comp["sigma_a"], tau_a=comp["tau_a"],
                sigma_m=comp["sigma_m"], tau_m=comp["tau_m"], phase_deg=comp["phase"],
            )  # fmt: skip
            # VM control
            row["e_VM"] = r.VM
            row["N_pred_VM"] = power_law_life(vm, A, b)
            # simple rule
            if r.Class in ZERO_MEAN:
                if not has_t or comp["tau_a"] <= 0:
                    raise SystemExit(f"{mc.material}: GP rule undefined on a zero-mean test")
                e_gp = float(voi.at[(mc.material, r.Observation_id), "L2"])
                row["simple_rule"] = "GP"
                row["e_SIMPLE"] = e_gp
                row["N_pred_SIMPLE"] = gp_life(comp["sigma_a"], comp["tau_a"], A, b, At, bt)
            else:
                amp = goodman_amplitude(
                    comp["sigma_a"], comp["tau_a"], comp["sigma_m"], comp["tau_m"],
                    inp["su"], mean="hydrostatic",
                )  # fmt: skip
                row["simple_rule"] = "GM_AX"
                row["e_SIMPLE"] = math.log(amp / (A * n_exp**b))
                row["N_pred_SIMPLE"] = power_law_life(amp, A, b)
            # selection without and with hindsight
            for est, method in (("LODO", r.LODO_method), ("ORACLE", r.ORACLE_method)):
                run = runs[method].loc[r.Observation_id]
                e = float(getattr(r, est))
                if abs(float(run["Error_load"]) - e) > 1e-5:
                    raise SystemExit(f"{est} error of {mc.material} not reproduced from the run")
                if abs(float(run["Nf_exp"]) / n_exp - 1.0) > 1e-9:
                    raise SystemExit(f"N_exp of {mc.material} differs between run and workbook")
                if str(run["Test_status"]) != "failure":
                    raise SystemExit(f"{mc.material}: an assessed life test is not a failure")
                n_pred = float(run["Nf_expected"])
                from_load = not (np.isfinite(n_pred) and n_pred > 0)
                row[f"{est}_method"] = method
                row[f"e_{est}"] = e
                row[f"N_pred_{est}"] = n_exp * math.exp(-kk * e) if from_load else n_pred
                row[f"{est}_life_from_load_error"] = from_load
                row[f"{est}_metric_mode"] = str(run["Metric_mode"])
            rows.append(row)
    out = pd.DataFrame(rows)
    if len(out) != len(life):
        raise SystemExit("not every budget test was exported")
    # VM and Goodman lives are the load error converted with k (errors stored to 6 digits)
    for est in ("VM",):
        want = out["N_exp"] * np.exp(-out["k_fit"] * out[f"e_{est}"])
        if float(np.max(np.abs(np.log(out[f"N_pred_{est}"] / want)))) > 1e-4:
            raise SystemExit(f"{est} life is not the load error converted with k")
    gm = out["simple_rule"] == "GM_AX"
    want = out["N_exp"] * np.exp(-out["k_fit"] * out["e_SIMPLE"])
    if float(np.max(np.abs(np.log(out.loc[gm, "N_pred_SIMPLE"] / want[gm])))) > 1e-4:
        raise SystemExit("Goodman life is not the load error converted with k")
    for est in ESTIMATORS:
        out[f"ln_ratio_{est}"] = np.log(out["N_exp"] / out[f"N_pred_{est}"])
        out[f"ln_ratio_k_{est}"] = out["k"] * out[f"e_{est}"]
    return out


# --------------------------------------------------------------------------- check
def d3_share(d3: pd.DataFrame, est: str, classes, col: str, n_of: dict) -> float:
    """Share of the d3 table on `classes` for an exported estimator (count-weighted classes).

    The simple rule is not a d3 estimator: its share is the GP share on IP, OP and the Goodman
    (axial mean) share on the other classes, weighted by the number of tests of each class.
    """
    total, n = 0.0, 0
    for cls in classes:
        src = D3_SOURCE.get(est) or ("GP" if cls in ZERO_MEAN else "GM_AX")
        row = d3[(d3["Set"] == cls) & (d3["Estimator"] == src)]
        total += float(row[col].iloc[0]) * n_of[cls]
        n += n_of[cls]
    return total / n


def share_check(pairs: pd.DataFrame, d3: pd.DataFrame) -> pd.DataFrame:
    n_of = pairs["Class"].value_counts().to_dict()
    for cls in CLASSES:
        n_d3 = int(d3.loc[(d3["Set"] == cls) & (d3["Estimator"] == "VM"), "n"].iloc[0])
        if n_d3 != n_of[cls]:
            raise SystemExit(f"class {cls}: {n_of[cls]} tests exported, {n_d3} in d3")
    rows = []
    sets = CHECK_SETS + tuple((c, (c,)) for c in CLASSES)
    for name, classes in sets:
        g = pairs[pairs["Class"].isin(classes)]
        for est in ESTIMATORS:
            row = dict(Set=name, Estimator=est, n=len(g))
            for tag, f_ln in (("F2", LN2), ("F3", LN3)):
                got = life_share(g[f"ln_ratio_{est}"].to_numpy(float), f_ln)
                via_k = life_share(g[f"ln_ratio_k_{est}"].to_numpy(float), f_ln)
                want = d3_share(d3, est, classes, f"within_{tag}", n_of)
                row[f"within_{tag}_pairs"] = got
                row[f"within_{tag}_k"] = via_k
                row[f"within_{tag}_d3"] = want
                row[f"diff_{tag}"] = got - want
                row[f"k_reproduces_{tag}"] = bool(abs(via_k - want) < 1e-6)
            pooled = name in dict(CHECK_SETS)
            row["pooled"] = pooled
            row["ok"] = (not pooled) or bool(
                abs(row["diff_F2"]) <= SHARE_TOL and abs(row["diff_F3"]) <= SHARE_TOL
            )
            rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- S-N example
def sn_example(pairs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cohort = FrozenCohort.from_json(COHORT_MANIFEST)
    mc = next(m for m in cohort.materials if m.material == SN_MATERIAL)
    inp = material_inputs(mc)
    A, b = inp["A"], inp["b"]
    tf = inp["torsion_fit"]
    At, bt = float(tf["A"]), float(tf["b"])
    ref = []
    for role, comp_name, loading in (
        ("reference_axial", "sigma_a", "axial"),
        ("reference_torsion", "tau_a", "torsion"),
    ):
        for r in mc.excluded_observations:
            if r.loading_role != role:
                continue
            kind, cid = inp["index"][r.observation_id]
            if kind != "case":
                continue
            comp = harmonic_components(inp["block"]["cases"][cid])
            if comp is None:
                continue
            ref.append(
                dict(
                    Material=SN_MATERIAL, loading=loading, Observation_id=r.observation_id,
                    N=float(inp["block"]["cases"][cid]["meta"]["Nf_cycles"]),
                    amplitude=float(comp[comp_name]),
                )
            )  # fmt: skip
    ref = pd.DataFrame(ref)
    if (ref["loading"] == "axial").sum() != inp["n_axial"]:
        raise SystemExit("axial reference tests differ from the fit")
    if (ref["loading"] == "torsion").sum() != inp["n_torsion"]:
        raise SystemExit("torsion reference tests differ from the fit")
    curves = []
    for name, a_, b_, sub in (
        ("axial", A, b, ref[ref["loading"] == "axial"]),
        ("torsion", At, bt, ref[ref["loading"] == "torsion"]),
        ("torsion_vm_implied", A * VON_MISES, b, ref[ref["loading"] == "axial"]),
    ):
        curves.append(
            dict(
                Material=SN_MATERIAL, curve=name, A=a_, b=b_, k=-1.0 / b_,
                N_min=float(sub["N"].min()), N_max=float(sub["N"].max()), n_tests=len(sub),
                amplitude_at_1e5=a_ * 1e5**b_, amplitude_at_2e6=a_ * 2e6**b_,
            )
        )  # fmt: skip
    curves = pd.DataFrame(curves)
    multi = pairs[pairs["Material"] == SN_MATERIAL].copy()
    multi["sigma_eq_VM"] = np.sqrt(multi["sigma_a"] ** 2 + 3.0 * multi["tau_a"] ** 2)
    multi["sigma_eq_GP"] = [
        gp_equivalent_amplitude(r.sigma_a, r.tau_a, r.N_exp, A, b, At, bt)
        for r in multi.itertuples()
    ]
    multi["N_pred_GP"] = [gp_life(r.sigma_a, r.tau_a, A, b, At, bt) for r in multi.itertuples()]
    multi["sigma_axial_fit"] = A * multi["N_exp"] ** b
    multi["e_VM_run"] = multi["e_VM"]
    for est in ("VM", "GP"):
        multi[f"e_{est}"] = np.log(multi[f"sigma_eq_{est}"] / multi["sigma_axial_fit"])
    if float(np.max(np.abs(multi["e_GP"] - multi["e_SIMPLE"]))) > 1e-5:
        raise SystemExit("GP equivalent amplitude does not reproduce the GP load error")
    if float(np.max(np.abs(multi["e_VM"] - multi["e_VM_run"]))) > 1e-5:
        raise SystemExit("VM equivalent amplitude does not reproduce the VM control")
    cols = [
        "Material", "Observation_id", "Class", "N_exp", "sigma_a", "tau_a", "sigma_m", "tau_m",
        "phase_deg", "sigma_axial_fit", "sigma_eq_VM", "sigma_eq_GP", "e_VM", "e_GP",
        "N_pred_VM", "N_pred_GP",
    ]  # fmt: skip
    return ref, curves, multi[cols]


# --------------------------------------------------------------------------- manifest
def write_manifest(out: Path, results: Path, d3_path: Path, check: pd.DataFrame, pairs) -> Path:
    flags = {est: int(pairs[f"{est}_life_from_load_error"].sum()) for est in ("LODO", "ORACLE")}
    manifest = dict(
        note=NOTE.relative_to(REPO_ROOT).as_posix(),
        kind="descriptive export (no new statistics, no protocol)",
        git_commit=_git_head(),
        pipeline_results=str(results),
        design_numbers=dict(path=str(d3_path), sha256=_sha256(d3_path)),
        n_tests=len(pairs),
        n_datasets=int(pairs["Material"].nunique()),
        n_runouts=int((pairs["kind"] != "case").sum()),
        life_from_load_error=flags,
        life_from_load_error_datasets={
            est: sorted(pairs.loc[pairs[f"{est}_life_from_load_error"], "Material"].unique())
            for est in ("LODO", "ORACLE")
        },
        share_tolerance=SHARE_TOL,
        check_all_ok=bool(check["ok"].all()),
        check_all_life_ok=bool(check.loc[check["Set"] == "all_life", "ok"].all()),
        check_outside_tolerance=[
            f"{r.Set}:{r.Estimator}: F2 {r.diff_F2:+.4f}, F3 {r.diff_F3:+.4f}"
            for r in check[~check["ok"]].itertuples()
        ],
        inputs={name: _sha256(p) for name, p in INPUTS.items()},
        outputs={name: _sha256(out / name) for name in OUTPUTS},
    )
    path = out / "manifest.json"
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
    problems += [
        f"input {name} changed since the export"
        for name, sha in manifest["inputs"].items()
        if _sha256(INPUTS[name]) != sha
    ]
    if not manifest["check_all_life_ok"]:
        problems.append("the shares of the drawn set (all_life) are outside the tolerance")
    return problems


# --------------------------------------------------------------------------- main
def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--design-numbers", type=Path, help="d3_design_numbers.csv (round 3)")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"classic export at {args.out_dir} is intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None or args.design_numbers is None:
        parser.error("results_dir and --design-numbers are required unless --check is passed")

    pairs = life_pairs(args.results_dir)
    table = share_check(pairs, pd.read_csv(args.design_numbers))
    ref, curves, multi = sn_example(pairs)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    pairs.to_csv(out / "classic_life_pairs.csv", **fmt)
    table.to_csv(out / "classic_life_check.csv", **fmt)
    ref.to_csv(out / "classic_sn_reference_tests.csv", **fmt)
    curves.to_csv(out / "classic_sn_curves.csv", **fmt)
    multi.to_csv(out / "classic_sn_multiaxial.csv", **fmt)
    write_manifest(out, args.results_dir, args.design_numbers, table, pairs)
    pooled = table[table["pooled"]]
    print(pooled[["Set", "Estimator", "within_F2_pairs", "within_F2_d3", "within_F3_pairs",
                  "within_F3_d3", "ok"]].to_string(index=False))  # fmt: skip
    bad = table[~table["ok"]]
    print("pooled sets outside the tolerance:", bad[["Set", "Estimator"]].values.tolist() or "none")


if __name__ == "__main__":
    main()

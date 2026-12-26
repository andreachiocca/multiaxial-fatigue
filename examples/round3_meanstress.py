"""Round 3 (P1): GP rule with a fitted mean-stress sensitivity (I3) and an IIW out-of-phase rule.

Implements the post hoc protocol `docs/research/round3-meanstress-protocol.md` (registered
before the first run) on the frozen v15b cohort and the full pipeline run of the ceiling.

Usage:
    uv run python examples/round3_meanstress.py <pipeline_results_dir>
    uv run python examples/round3_meanstress.py --check

Part 1. On datasets with axial mean-stress tests and combined tests with means, the Walker
exponent gamma is fitted on the axial mean-stress tests only (or on the R = 0 fatigue limit
`Sig0` of a fatigue-limit dataset without such tests) and added to the GP rule (quadratic rule
on the axial and torsion S-N curves, or fatigue limits):

    e = ln(rho) + (1 - gamma) ln(1 + sigma_m / (rho sigma_ref)),
    rho = sqrt((sigma_a / sigma_ref)^2 + (tau_a / tau_ref)^2).

The combined tests with means are predicted and compared with the von Mises control, Goodman
(VM mean), Goodman (axial mean), the GP rule, LODO, the panel median and the oracle.

Part 2. The IIW rule for combined normal and shear stress (Hobbacher 2016; IIW-1823-07 Table
4.3-1), transferred from welded joints to plain specimens: e = ln(rho) - ln(CV) / 2, CV = 0.5 for
non-proportional loading of steels and 1.0 otherwise (semi-ductile aluminium footnote), scored
on the OP and OPm tests.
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
from scipy.optimize import minimize_scalar

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    AMP_TOL,
    COHORT_DIR,
    MEAN_TOL,
    PHASE_TOL,
    fixed_panels,
    harmonic_components,
    loading_class,
    rms,
)
from examples.accuracy_ceiling_sensitivity import goodman_amplitude, material_data  # noqa: E402
from examples.value_of_information import material_inputs  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

OUT_DIR = REPO_ROOT / "examples" / "data" / "round3_meanstress"
DATA = REPO_ROOT / "examples" / "data"
CEILING_TESTS = DATA / "accuracy_ceiling" / "ceiling_tests.csv"
VOI_TESTS = DATA / "value_of_information" / "voi_tests.csv"
PROTOCOL = REPO_ROOT / "docs" / "research" / "round3-meanstress-protocol.md"
N_BOOT = 2000
SEED = 0
MIN_MEAN_RATIO = 0.25  # |sigma_m| / sigma_a of at least one calibration point (identifiability)
M_BOUNDS = (-1.0, 3.0)  # search range of the linear Haigh slope (sensitivity S2)
CV_NP_STEEL = 0.5  # IIW Table 4.3-1, constant amplitude, non-proportional
TARGET_CLASSES = ("Tmean", "IPm", "OPm", "Umean")
PRIMARY = ("VM", "GM_VM", "GM_AX", "GP", "LODO", "PANEL_MED", "ORACLE")
SENSITIVITIES = ("GP_MEAN_VMM", "GP_HAIGH", "GP_SU")
IIW_COMPARATORS = ("VM", "GP", "GM_VM", "GM_AX", "LODO", "PANEL_MED", "ORACLE")
OUTPUTS = (
    "ms_datasets.csv",
    "ms_tests.csv",
    "ms_summary.csv",
    "ms_by_dataset.csv",
    "iiw_tests.csv",
    "iiw_summary.csv",
)


# --------------------------------------------------------------------------- predictors
def gp_ratio(sigma_a, tau_a, sigma_ref, tau_ref):
    """GP interaction rho = sqrt((sigma_a / sigma_ref)^2 + (tau_a / tau_ref)^2)."""
    return np.sqrt((np.asarray(sigma_a, float) / sigma_ref) ** 2 + (np.asarray(tau_a, float) / tau_ref) ** 2)  # fmt: skip


def walker_error(rho, sigma_m, sigma_ref, gamma):
    """e = ln rho + (1 - gamma) ln(1 + sigma_m / (rho sigma_ref)); NaN if sigma_max <= 0."""
    rho, sigma_m = np.asarray(rho, float), np.asarray(sigma_m, float)
    q = 1.0 + sigma_m / (rho * sigma_ref)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(q > 0.0, np.log(rho) + (1.0 - gamma) * np.log(q), np.nan)


def fit_walker_gamma(sigma_a, sigma_m, sigma_ref) -> float:
    """Least-squares Walker exponent on axial points: 1 - gamma = -sum(x y) / sum(x^2)."""
    sa, sm, sr = (np.asarray(v, float) for v in (sigma_a, sigma_m, sigma_ref))
    x, y = np.log1p(sm / sa), np.log(sa / sr)
    return float(1.0 + np.sum(x * y) / np.sum(x * x))


def haigh_error(rho, sigma_m, sigma_ref, slope_m):
    """e = ln(rho + M sigma_m / sigma_ref) (linear Haigh line); NaN when not positive."""
    v = np.asarray(rho, float) + slope_m * np.asarray(sigma_m, float) / sigma_ref
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(v > 0.0, np.log(v), np.nan)


def fit_haigh_slope(sigma_a, sigma_m, sigma_ref) -> float:
    """Least-squares slope M of sigma_a + M sigma_m = sigma_ref on axial points (bounded)."""
    sa, sm, sr = (np.asarray(v, float) for v in (sigma_a, sigma_m, sigma_ref))

    def sse(m):
        v = sa + m * sm
        return float(np.sum(np.log(v / sr) ** 2)) if np.all(v > 0) else 1e12

    return float(minimize_scalar(sse, bounds=M_BOUNDS, method="bounded").x)


def su_error(rho, sigma_m, su):
    """GP + Goodman (axial mean) with Su: ln rho - ln(1 - sigma_m / Su) for sigma_m > 0."""
    rho, sigma_m = np.asarray(rho, float), np.asarray(sigma_m, float)
    corr = np.where(sigma_m > 0.0, 1.0 - sigma_m / su, 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(corr > 0.0, np.log(rho) - np.log(corr), np.nan)


def signed_vm_mean(sigma_m, tau_m):
    """Signed von Mises mean of Goodman (VM mean): sign(sigma_m) sqrt(sigma_m^2 + 3 tau_m^2)."""
    sigma_m, tau_m = np.asarray(sigma_m, float), np.asarray(tau_m, float)
    return np.where(sigma_m < 0, -1.0, 1.0) * np.sqrt(sigma_m**2 + 3.0 * tau_m**2)


def is_non_proportional(phase) -> np.ndarray:
    """IIW non-proportional: phase between the harmonics neither 0 nor 180 degrees."""
    p = np.asarray(phase, float)
    return (p > PHASE_TOL) & (p < 180.0 - PHASE_TOL)


def iiw_cv(material_class: str, non_proportional) -> np.ndarray:
    """IIW comparison value: 0.5 for non-proportional loading of steels, else 1.0."""
    np_ = np.asarray(non_proportional, bool)
    return np.where(np_ & (material_class == "steel"), CV_NP_STEEL, 1.0)


# --------------------------------------------------------------------------- statistics
def test_draws(strata: np.ndarray, rng) -> list[np.ndarray]:
    """Index draws resampling tests within each dataset."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    return [
        np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups]) for _ in range(N_BOOT)
    ]


def dataset_draws(strata: np.ndarray, rng) -> list[np.ndarray]:
    """Index draws resampling datasets with replacement (all their tests)."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    out = []
    for _ in range(N_BOOT):
        picked = rng.integers(0, len(groups), len(groups))
        out.append(np.concatenate([groups[i] for i in picked]))
    return out


def _nanrms(x: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    return rms(x)


def _ci(values) -> tuple[float, float]:
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    return (float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))) if v.size else (np.nan,) * 2  # fmt: skip


def paired_stats(a: np.ndarray, b: np.ndarray, draws_t, draws_d) -> dict:
    """RMS(a) - RMS(b) on the tests where both are defined, with both 95 % intervals."""
    ok = np.isfinite(a) & np.isfinite(b)
    aa, bb = np.where(ok, a, np.nan), np.where(ok, b, np.nan)
    est = _nanrms(aa) - _nanrms(bb)
    bt = [_nanrms(aa[i]) - _nanrms(bb[i]) for i in draws_t]
    bd = [_nanrms(aa[i]) - _nanrms(bb[i]) for i in draws_d]
    (tl, th), (dl, dh) = _ci(bt), _ci(bd)
    return dict(n_pair=int(ok.sum()), delta=est, lo_test=tl, hi_test=th, lo_dataset=dl, hi_dataset=dh)  # fmt: skip


def level_stats(a: np.ndarray, draws_t, draws_d) -> dict:
    (tl, th), (dl, dh) = _ci([_nanrms(a[i]) for i in draws_t]), _ci(
        [_nanrms(a[i]) for i in draws_d]
    )
    ok = np.isfinite(a)
    return dict(n=int(ok.sum()), rms=_nanrms(a), bias=float(np.nanmean(a)) if ok.any() else np.nan,
                lo_test=tl, hi_test=th, lo_dataset=dl, hi_dataset=dh)  # fmt: skip


def summarise_set(g: pd.DataFrame, label: dict, base: str, estimators, comparators) -> list[dict]:
    """Level rows for `estimators` and paired rows base - comparator for one set of tests."""
    strata = g["Material"].to_numpy()
    rng = np.random.default_rng(SEED)
    dt, dd = test_draws(strata, rng), dataset_draws(strata, rng)
    m = int(np.unique(strata).size)
    common = dict(**label, n_tests=len(g), n_datasets=m, n_distinct_dataset_draws=math.comb(2 * m - 1, m))  # fmt: skip
    rows = []
    for est in estimators:
        if est in g:
            rows.append(dict(common, Kind="level", Estimator=est, Comparator="",
                             **level_stats(g[est].to_numpy(float), dt, dd)))  # fmt: skip
    for comp in comparators:
        if comp in g and comp != base:
            s = paired_stats(g[base].to_numpy(float), g[comp].to_numpy(float), dt, dd)
            rows.append(dict(common, Kind="paired", Estimator=base, Comparator=comp, **s))
    return rows


def interval_sign(lo: float, hi: float) -> str:
    if hi < 0.0:
        return "below 0"
    if lo > 0.0:
        return "above 0"
    return "includes 0"


def hypothesis_reading(rows: pd.DataFrame) -> dict:
    """Reading rule of Part 1 on one set (paired rows of GP_MEAN)."""
    vs = rows.set_index("Comparator")
    a, b = vs.loc["GP"], vs.loc["LODO"]
    if not a["hi_test"] < 0.0:
        verdict = "not supported"
    elif b["lo_test"] <= 0.0:  # interval of GP + mean - LODO includes zero or lies below it
        verdict = "supported"
    else:
        verdict = "partly supported"
    return dict(
        verdict=verdict,
        robust_to_dataset_sampling=bool(a["hi_dataset"] < 0.0),
        gp_mean_minus_gp=interval_sign(a["lo_test"], a["hi_test"]),
        gp_mean_minus_lodo=interval_sign(b["lo_test"], b["hi_test"]),
    )


def iiw_reading(rows: pd.DataFrame) -> str:
    vs = rows.set_index("Comparator")
    gp, orc = vs.loc["GP"], vs.loc["ORACLE"]
    if gp["hi_test"] < 0.0 and orc["lo_test"] <= 0.0 <= orc["hi_test"]:
        return "closes the OP gap"
    if gp["lo_test"] > 0.0:
        return "makes it worse"
    return "no resolved change"


# --------------------------------------------------------------------------- data
def dataset_tests(mc, ceiling: pd.DataFrame, wide: pd.DataFrame, panel: list[str]) -> tuple:
    """Per assessed harmonic test of one dataset: components, reference strengths, controls."""
    is_life = mc.assessment == "fatigue_life"
    block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
    mat = block["material"]
    index = {v["Observation_id"]: (k, c) for (k, c), v in observation_index(block).items()}
    info = dict(
        Material=mc.material,
        Assessment=mc.assessment,
        material_class=str(mat.get("material_class") or ""),
        su=float(mat.get("Tensile_strength_MPa") or np.nan),
        sig0=float(mat.get("Tensile_fatigue_R0_MPa") or np.nan),
    )
    if is_life:
        inp = material_inputs(mc)
        tf = inp["torsion_fit"]
        ok = tf is not None and bool(tf["identifiable"])
        info.update(A=inp["A"], b=inp["b"], At=tf["A"] if ok else np.nan, bt=tf["b"] if ok else np.nan)  # fmt: skip
        info["gp_defined"] = ok
        info["gp_reason"] = "" if ok else (tf or {}).get("reason", "no torsion reference tests")
    else:
        info.update(
            sigm1=float(mat.get("Tensile_fatigue_limit_MPa") or np.nan),
            taum1=float(mat.get("Torsional_fatigue_limit_MPa") or np.nan),
        )
        info["gp_defined"] = bool(np.isfinite(info["sigm1"]) and np.isfinite(info["taum1"]))
        info["gp_reason"] = "" if info["gp_defined"] else "Sigm1 or Taum1 missing"
    rows = []
    sub = ceiling[(ceiling["Material"] == mc.material) & (ceiling["Role"] == "assessed")]
    for r in sub.itertuples():
        kind, cid = index[r.Observation_id]
        case = (block["cases"] if kind == "case" else block["runouts"])[cid]
        comp = harmonic_components(case)
        if loading_class(comp) != r.Class:
            raise SystemExit(f"class mismatch on {mc.material} {r.Observation_id}")
        n_exp = case["meta"]["Nf_cycles"]
        if is_life:
            s_ref = info["A"] * n_exp ** info["b"]
            t_ref = info["At"] * n_exp ** info["bt"]
        else:
            s_ref, t_ref = info["sigm1"], info["taum1"]
        cols = [c for c in panel if c in wide.columns]
        vals = wide.loc[r.Observation_id, cols].to_numpy(float) if r.Observation_id in wide.index else np.array([])  # fmt: skip
        vals = vals[np.isfinite(vals)]
        args = (comp["sigma_a"], comp["tau_a"], comp["sigma_m"], comp["tau_m"], info["su"])
        rows.append(
            dict(
                Material=mc.material,
                Assessment=mc.assessment,
                Observation_id=r.Observation_id,
                Class=r.Class,
                N_exp=n_exp,
                sigma_a=comp["sigma_a"],
                tau_a=comp["tau_a"],
                sigma_m=comp["sigma_m"],
                tau_m=comp["tau_m"],
                phase=comp["phase"],
                sigma_ref=s_ref,
                tau_ref=t_ref,
                VM=math.log(math.sqrt(comp["sigma_a"] ** 2 + 3 * comp["tau_a"] ** 2) / s_ref),
                VM_ceiling=r.VM,
                GM_VM=math.log(goodman_amplitude(*args, mean="von_mises") / s_ref),
                GM_AX=math.log(goodman_amplitude(*args, mean="hydrostatic") / s_ref),
                LODO=r.LODO,
                ORACLE=r.ORACLE,
                PANEL_MED=float(np.median(vals)) if vals.size else np.nan,
                LODO_method=r.LODO_method,
                ORACLE_method=r.ORACLE_method,
            )
        )
    t = pd.DataFrame(rows)
    if len(t):
        rho = gp_ratio(t["sigma_a"], t["tau_a"], t["sigma_ref"], t["tau_ref"])
        t["GP"] = np.log(rho) if info["gp_defined"] else np.nan
        t["rho"] = rho
    return info, t


def calibration_points(info: dict, t: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Axial mean-stress tests (or the Sig0 point) and the mask of the target tests."""
    has_mean = (t["sigma_m"].abs() > MEAN_TOL) | (t["tau_m"].abs() > MEAN_TOL)
    axial_mean = (
        (t["tau_a"] <= AMP_TOL)
        & (t["sigma_a"] > AMP_TOL)
        & (t["sigma_m"].abs() > MEAN_TOL)
        & (t["tau_m"].abs() <= MEAN_TOL)
    )
    cal = t.loc[axial_mean, ["Observation_id", "sigma_a", "sigma_m", "sigma_ref"]].assign(
        source="axial mean-stress test"
    )
    if cal.empty and info["Assessment"] == "fatigue_limit" and np.isfinite(info["sig0"]):
        half = info["sig0"] / 2.0
        cal = pd.DataFrame(
            [dict(Observation_id="Summary Sig0", sigma_a=half, sigma_m=half, sigma_ref=info["sigm1"], source="Summary Sig0 (R = 0 limit)")]  # fmt: skip
        )
    target = has_mean & ~axial_mean & t["Class"].isin(TARGET_CLASSES)
    return cal, target


def collect(results: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    ceiling = pd.read_csv(CEILING_TESTS)
    panels = fixed_panels(COHORT_DIR)
    data = material_data(results, cohort, ceiling)
    datasets, targets, iiw = [], [], []
    for mc in cohort.materials:
        if mc.material not in data:
            continue
        info, t = dataset_tests(mc, ceiling, data[mc.material]["wide"], panels[mc.assessment])
        if t.empty:
            continue
        cal, target = calibration_points(info, t)
        ratio = (cal["sigma_m"].abs() / cal["sigma_a"]).max() if len(cal) else np.nan
        identifiable = bool(len(cal) and ratio >= MIN_MEAN_RATIO)
        reasons = []
        if cal.empty:
            reasons.append("no axial mean-stress test and no Sig0")
        elif not identifiable:
            reasons.append(f"max |sigma_m|/sigma_a = {ratio:.3f} < {MIN_MEAN_RATIO}")
        if not target.any():
            reasons.append("no combined test with a mean")
        if not info["gp_defined"]:
            reasons.append(f"GP rule undefined ({info['gp_reason']})")
        eligible = not reasons
        gamma = slope_m = np.nan
        if len(cal) and identifiable:
            gamma = fit_walker_gamma(cal["sigma_a"], cal["sigma_m"], cal["sigma_ref"])
            slope_m = fit_haigh_slope(cal["sigma_a"], cal["sigma_m"], cal["sigma_ref"])
        datasets.append(
            dict(
                Material=mc.material,
                Assessment=mc.assessment,
                material_class=info["material_class"],
                n_calibration=len(cal),
                calibration_source=";".join(sorted(set(cal["source"]))) if len(cal) else "",
                calibration_points=";".join(
                    f"{a:.1f}/{m:.1f}" for a, m in zip(cal["sigma_a"], cal["sigma_m"])
                ),  # fmt: skip
                max_mean_ratio=ratio,
                n_target=int(target.sum()),
                target_classes=";".join(sorted(set(t.loc[target, "Class"]))),
                gp_defined=info["gp_defined"],
                gamma_walker=gamma,
                slope_haigh_M=slope_m,
                slope_at_bound=bool(
                    np.isfinite(slope_m) and min(abs(slope_m - b) for b in M_BOUNDS) < 1e-3
                ),  # fmt: skip
                Su=info["su"],
                eligible=eligible,
                reason="; ".join(reasons),
            )
        )
        if info["gp_defined"]:
            npl = is_non_proportional(t["phase"])
            cv = iiw_cv(info["material_class"], npl)
            t["non_proportional"] = npl
            t["CV"] = cv
            t["IIW"] = t["GP"] - 0.5 * np.log(cv)
            t["IIW_CV05_ALL"] = t["GP"] - 0.5 * np.log(np.where(npl, CV_NP_STEEL, 1.0))
            t["material_class"] = info["material_class"]
        if eligible:
            seq = t["rho"] * t["sigma_ref"]
            t["GP_MEAN"] = walker_error(t["rho"], t["sigma_m"], t["sigma_ref"], gamma)
            t["GP_MEAN_VMM"] = walker_error(t["rho"], signed_vm_mean(t["sigma_m"], t["tau_m"]), t["sigma_ref"], gamma)  # fmt: skip
            t["GP_HAIGH"] = haigh_error(t["rho"], t["sigma_m"], t["sigma_ref"], slope_m)
            t["GP_SU"] = su_error(t["rho"], t["sigma_m"], info["su"])
            t["GP_MEAN_IIW"] = t["GP_MEAN"] - 0.5 * np.log(t["CV"])
            t["sigma_eq_a"] = seq
            t["gamma_walker"] = gamma
            targets.append(t[target].copy())
        if info["gp_defined"]:
            iiw.append(t[t["Class"].isin(("OP", "OPm"))].copy())
    return pd.DataFrame(datasets), pd.concat(targets, ignore_index=True), pd.concat(iiw, ignore_index=True)  # fmt: skip


# --------------------------------------------------------------------------- summaries
def meanstress_summary(tests: pd.DataFrame) -> pd.DataFrame:
    estimators = ("GP_MEAN",) + PRIMARY + SENSITIVITIES
    comparators = PRIMARY + SENSITIVITIES
    sets = [("life", tests["Assessment"] == "fatigue_life"),
            ("limit", tests["Assessment"] == "fatigue_limit"),
            ("pooled", pd.Series(True, index=tests.index))]  # fmt: skip
    for kind, short in (("fatigue_life", "life"), ("fatigue_limit", "limit")):
        for cls in TARGET_CLASSES:
            mask = (tests["Assessment"] == kind) & (tests["Class"] == cls)
            if mask.sum() >= 3:
                sets.append((f"{short} {cls}", mask))
    rows = []
    for name, mask in sets:
        g = tests[mask]
        part = summarise_set(g, dict(Set=name), "GP_MEAN", estimators, comparators)
        if name in ("life", "limit", "pooled"):
            paired = pd.DataFrame([r for r in part if r["Kind"] == "paired"])
            reading = hypothesis_reading(paired)
            for r in part:
                r.update({f"reading_{k}": v for k, v in reading.items()})
        rows.extend(part)
    return pd.DataFrame(rows)


def by_dataset(tests: pd.DataFrame) -> pd.DataFrame:
    rows = []
    cols = ("GP_MEAN",) + PRIMARY + SENSITIVITIES
    for mat, g in tests.groupby("Material", sort=False):
        row = dict(Material=mat, Assessment=g["Assessment"].iloc[0], n=len(g),
                   gamma_walker=g["gamma_walker"].iloc[0])  # fmt: skip
        for c in cols:
            row[f"rms_{c}"] = _nanrms(g[c].to_numpy(float))
        for c in PRIMARY:
            row[f"gp_mean_beats_{c}"] = bool(row["rms_GP_MEAN"] < row[f"rms_{c}"])
        rows.append(row)
    out = pd.DataFrame(rows)
    wins = {f"wins_vs_{c}": f"{int(out[f'gp_mean_beats_{c}'].sum())} of {len(out)}" for c in PRIMARY}  # fmt: skip
    return pd.concat([out, pd.DataFrame([dict(Material="all", **wins)])], ignore_index=True)


def iiw_summary(tests: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for kind, short in (("fatigue_life", "life"), ("fatigue_limit", "limit")):
        for cls in ("OP", "OPm"):
            base = tests[(tests["Assessment"] == kind) & (tests["Class"] == cls)]
            variants = [(f"{short} {cls}", base)]
            steel = base[base["material_class"] == "steel"]
            if 0 < len(steel) < len(base):
                variants.append((f"{short} {cls} steel", steel))
            for name, g in variants:
                if len(g) < 3:
                    continue
                comps = IIW_COMPARATORS + (("GP_MEAN", "GP_MEAN_IIW") if "GP_MEAN" in g and g["GP_MEAN"].notna().any() else ())  # fmt: skip
                part = summarise_set(g, dict(Set=name), "IIW", ("IIW", "IIW_CV05_ALL") + comps, comps)  # fmt: skip
                part += [r for r in summarise_set(g, dict(Set=name), "IIW_CV05_ALL", (), ("GP", "ORACLE", "LODO"))]  # fmt: skip
                paired = pd.DataFrame([r for r in part if r["Kind"] == "paired" and r["Estimator"] == "IIW"])  # fmt: skip
                reading = iiw_reading(paired)
                for r in part:
                    r["reading"] = reading
                    r["n_non_proportional_steel"] = int(((g["CV"] < 1.0)).sum())
                rows.extend(part)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- manifest
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _git_head() -> str | None:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True,
                              text=True, check=True).stdout.strip()  # fmt: skip
    except (OSError, subprocess.CalledProcessError):
        return None


INPUTS = (CEILING_TESTS, VOI_TESTS, COHORT_DIR / "cohort_manifest.json", PROTOCOL)


def write_manifest(out_dir: Path, results: Path, checks: dict) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        status="post hoc (registered before the first run)",
        inputs={p.relative_to(REPO_ROOT).as_posix(): _sha256(p) for p in INPUTS},
        pipeline_results_dir=results.name,
        pipeline_result_files=len(list(results.glob("*.csv")))
        + len(list((results / "FatigueLimit").glob("*.csv"))),
        git_commit=_git_head(),
        implementation_revision=IMPLEMENTATION_REVISION,
        n_boot=N_BOOT,
        seed=SEED,
        checks=checks,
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
    m = json.loads(path.read_text(encoding="utf-8"))
    problems = [
        f"{name}: hash differs from manifest"
        for name, sha in m["outputs"].items()
        if not (out_dir / name).is_file() or _sha256(out_dir / name) != sha
    ]
    for rel, sha in m["inputs"].items():
        if _sha256(REPO_ROOT / rel) != sha:
            problems.append(f"input {rel} changed since the run")
    problems += [f"acceptance check failed: {k}" for k, v in m["checks"].items() if v.get("ok") is False]  # fmt: skip
    return problems


def acceptance_checks(tests: pd.DataFrame, iiw: pd.DataFrame) -> dict:
    both = pd.concat([tests, iiw], ignore_index=True).drop_duplicates("Observation_id")
    vm_dev = float(np.nanmax(np.abs(both["VM"] - both["VM_ceiling"])))
    voi = pd.read_csv(VOI_TESTS).set_index("Observation_id")["L2"]
    life = both[(both["Assessment"] == "fatigue_life") & both["Observation_id"].isin(voi.index)]
    gp_dev = float(np.nanmax(np.abs(life["GP"].to_numpy() - voi.loc[life["Observation_id"]].to_numpy())))  # fmt: skip
    return dict(
        vm_reproduces_ceiling=dict(max_abs=vm_dev, tol=1e-5, ok=vm_dev < 1e-5, n=len(both)),
        gp_reproduces_voi_L2=dict(max_abs=gp_dev, tol=1e-5, ok=gp_dev < 1e-5, n=len(life)),
    )


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"round-3 mean-stress outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")
    datasets, tests, iiw = collect(args.results_dir)
    checks = acceptance_checks(tests, iiw)
    bad = [k for k, v in checks.items() if not v["ok"]]
    if bad:
        raise SystemExit(f"acceptance checks failed: {bad}: {checks}")
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    datasets.to_csv(out / "ms_datasets.csv", **fmt)
    tests.drop(columns=["VM_ceiling"]).to_csv(out / "ms_tests.csv", **fmt)
    summary = meanstress_summary(tests)
    summary.to_csv(out / "ms_summary.csv", **fmt)
    by_dataset(tests).to_csv(out / "ms_by_dataset.csv", **fmt)
    iiw.drop(columns=["VM_ceiling"]).to_csv(out / "iiw_tests.csv", **fmt)
    isum = iiw_summary(iiw)
    isum.to_csv(out / "iiw_summary.csv", **fmt)
    write_manifest(out, args.results_dir, checks)
    show = ["Set", "Kind", "Estimator", "Comparator", "n", "rms", "n_pair", "delta",
            "lo_test", "hi_test", "lo_dataset", "hi_dataset"]  # fmt: skip
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(datasets.to_string(index=False))
        print(summary[[c for c in show + ["reading_verdict"] if c in summary]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))  # fmt: skip
        print(isum[[c for c in show + ["reading"] if c in isum]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))  # fmt: skip


if __name__ == "__main__":
    main()

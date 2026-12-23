"""Value of information: what a torsion S-N curve or an R = 0 series buys (d163, goal 4).

Implements the pre-registered protocol `docs/research/value-of-information-protocol.md`.

Usage:
    # 1. Build the information-level workbook copies (overlays applied first):
    uv run python examples/value_of_information.py build <work_dir>
    # 2. Run the pipeline on them, as for the v15b cohort:
    uv run multifat-pipeline <work_dir>/workbooks/*_L1.xlsx --models all --results-dir <run_L1>
    uv run multifat-pipeline <work_dir>/workbooks/*_L3.xlsx --models all --results-dir <run_L3>
    # 3. Score against the v15b production run (L2):
    uv run python examples/value_of_information.py score <run_L2> <run_L1> <run_L3>
    uv run python examples/value_of_information.py --check

Levels:
- L1: every pure-torsion test removed (zero axial amplitude, non-zero shear, any mean), the
  torsional fatigue limit set to sigma_-1/sqrt(3), torsion S-N constants cleared;
- L3 (42CrMo4_FABEST_bar): the R = 0 series FAB111 removed and Sig0 set to the maximum stress of
  the R = 0 cycle at the reference life, 2 sigma_a,fit(N_ref), from its failures.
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
import openpyxl
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    life_errors,
    harmonic_components,
    loading_class,
    rms,
)
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.imp.overlays import apply_overlay_to_workbook  # noqa: E402
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402

COHORT_DIR = REPO_ROOT / "examples" / "data" / "v15b_cohort"
OUT_DIR = REPO_ROOT / "examples" / "data" / "value_of_information"
PROTOCOL = REPO_ROOT / "docs" / "research" / "value-of-information-protocol.md"
N_BOOT = 2000
SEED = 0
AMP_TOL = 1e-6
L1_CLASSES = ("Umean", "IP", "OP", "IPm", "OPm")
L3_MATERIAL = "42CrMo4_FABEST_bar"
L3_SERIES = "FAB111"
TORSION_SN_HEADERS = (
    "tau_f",
    "b0",
    "gamma_f",
    "c0",
    "shear fatigue strength coefficient",
    "shear fatigue strength exponent",
    "shear fatigue ductility coefficient",
    "shear fatigue ductility exponent",
)


# --------------------------------------------------------------------------- copies
def _header_key(text) -> str:
    """Lower-case header without units in brackets and without '*'."""
    s = str(text or "").split("(")[0].replace("*", "").strip().lower()
    return s


def _summary_columns(ws) -> dict[str, int]:
    return {_header_key(c.value): c.column for c in ws[1] if c.value is not None}


def _data_rows(ws) -> range:
    return range(2, ws.max_row + 1)


def _set_summary(ws, header: str, value, *, create: bool = False) -> None:
    cols = _summary_columns(ws)
    key = _header_key(header)
    if key not in cols:
        if not create:
            return
        col = ws.max_column + 1
        ws.cell(row=1, column=col, value=header)
        cols[key] = col
    for r in _data_rows(ws):
        if any(ws.cell(row=r, column=c).value not in (None, "") for c in range(1, 5)):
            ws.cell(row=r, column=cols[key], value=value)


def _clear_summary(ws, headers) -> list[str]:
    cols = _summary_columns(ws)
    cleared = []
    for h in headers:
        if h in cols:
            for r in _data_rows(ws):
                ws.cell(row=r, column=cols[h], value=None)
            cleared.append(h)
    return cleared


def _all_cases(block: dict):
    yield from block["cases"].values()
    yield from block.get("runouts", {}).values()


def is_pure_torsion(case: dict) -> bool:
    """Zero axial amplitude and non-zero shear amplitude, at any mean (L1 removal rule)."""
    comp = harmonic_components(case)
    return comp is not None and comp["sigma_a"] <= AMP_TOL and comp["tau_a"] > AMP_TOL


def _delete_rows(ws, rows: list[int]) -> None:
    for r in sorted(set(rows), reverse=True):
        ws.delete_rows(r)


def _load_overlaid(workbook: Path):
    wb = openpyxl.load_workbook(workbook, data_only=True)
    apply_overlay_to_workbook(wb, workbook)
    return wb


def build_l1(workbook: Path, dest: Path) -> dict:
    """Write the L1 copy of ``workbook``; return what was removed and set."""
    block = next(iter(load_material_workbook(workbook).values()))
    rows = [c["meta"]["excel_row"] for c in _all_cases(block) if is_pure_torsion(c)]
    sigm1 = float(block["material"]["Tensile_fatigue_limit_MPa"])
    wb = _load_overlaid(workbook)
    _delete_rows(wb["Dataset"], rows)
    taum1 = sigm1 / math.sqrt(3.0)
    _set_summary(wb["Summary"], "Torsional fatigue limit (MPa)", taum1)
    cleared = _clear_summary(wb["Summary"], TORSION_SN_HEADERS)
    dest.parent.mkdir(parents=True, exist_ok=True)
    wb.save(dest)
    return dict(
        level="L1",
        workbook=workbook.name,
        copy=dest.name,
        removed_rows=len(rows),
        Taum1_measured=block["material"].get("Torsional_fatigue_limit_MPa"),
        Taum1_L1=taum1,
        Sigm1=sigm1,
        cleared=cleared,
    )


def build_l3(workbook: Path, dest: Path) -> dict:
    """Write the L3 copy of the FABEST bar workbook with Sig0 from the R = 0 series."""
    block = next(iter(load_material_workbook(workbook).values()))
    series = [c for c in _all_cases(block) if str(c["meta"]["specimen_id"]).startswith(L3_SERIES)]
    # Amendment 1 of the protocol: Sig0 from the authors' Basquin strength SN_FL of FAB111 at
    # N_ref (the rule of Sigm1, d119); the registered power-law fit includes a quasi-static failure
    # and is not identifiable without it.
    n_ref = _reference_life(workbook)
    sn_fl = fabest_strength(L3_SERIES)
    sig0 = 2.0 * sn_fl
    wb = _load_overlaid(workbook)
    _delete_rows(wb["Dataset"], [c["meta"]["excel_row"] for c in series])
    _set_summary(wb["Summary"], "Sig0 (MPa)", sig0, create=True)
    dest.parent.mkdir(parents=True, exist_ok=True)
    wb.save(dest)
    return dict(
        level="L3",
        workbook=workbook.name,
        copy=dest.name,
        removed_rows=len(series),
        SN_FL=sn_fl,
        N_ref=n_ref,
        Sig0=sig0,
    )


def fabest_strength(curve: str) -> float:
    """Authors' Basquin strength at 1e6 cycles (``SN_FL``) of a FABEST curve.

    The FABEST record stores each curve parameter as a row whose first cell is its key.
    """
    sys.path.insert(0, str(REPO_ROOT / "tools"))
    from convert_fabest import SOURCE

    wb = openpyxl.load_workbook(SOURCE, read_only=True, data_only=True, keep_vba=False)
    for row in wb[curve].iter_rows(values_only=True):
        if row and row[0] == "SN_FL":
            return float(row[1])
    raise KeyError(f"{curve}: no SN_FL row")


def _reference_life(workbook: Path) -> float:
    ws = openpyxl.load_workbook(workbook, read_only=True, data_only=True)["Summary"]
    rows = list(ws.iter_rows(values_only=True))
    col = [_header_key(h) for h in rows[0]].index("number of cycles")
    return float(rows[1][col])


def build(work_dir: Path) -> list[dict]:
    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    log = []
    for mc in cohort.materials:
        if mc.assessment != "fatigue_life" or mc.cohort_status != "included":
            continue
        wb = REPO_ROOT / mc.workbook
        log.append(build_l1(wb, work_dir / "workbooks" / f"{wb.stem}_L1.xlsx"))
        if mc.material == L3_MATERIAL:
            log.append(build_l3(wb, work_dir / "workbooks" / f"{wb.stem}_L3.xlsx"))
    (work_dir / "build_log.json").write_text(json.dumps(log, indent=2) + "\n", encoding="utf-8")
    return log


# --------------------------------------------------------------------------- scoring
def scoring_sets(cohort: FrozenCohort) -> dict[str, dict[str, set[str]]]:
    """Per comparison and material, the observation ids scored."""
    out = {"L1": {}, "L3": {}}
    for mc in cohort.materials:
        if mc.assessment != "fatigue_life" or mc.cohort_status != "included":
            continue
        block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
        from multifat.report.subsets import observation_index

        index = {v["Observation_id"]: (k, cid) for (k, cid), v in observation_index(block).items()}
        ids = {r.observation_id for r in mc.assessed_observations}
        l1, l3 = set(), set()
        for oid in ids:
            kind, cid = index[oid]
            case = block["cases"][cid] if kind == "case" else block["runouts"][cid]
            cls = loading_class(harmonic_components(case))
            if cls in L1_CLASSES:
                l1.add(oid)
            if (
                mc.material == L3_MATERIAL
                and cls == "Umean"
                and not str(case["meta"]["specimen_id"]).startswith(L3_SERIES)
            ):
                l3.add(oid)
        out["L1"][mc.material] = l1
        if l3:
            out["L3"][mc.material] = l3
    return out


def _errors(run: Path, material: str, ids: set[str]) -> pd.DataFrame:
    e = life_errors(run, material, ids)
    return e.pivot_table(index="Observation_id", columns="Method", values="e")


def compare(run_lo: Path, run_hi: Path, sets: dict[str, set[str]], label: str, suffix: str):
    """Per method, RMS at both levels on its complete materials; per-test paired errors."""
    rows, lost, paired = [], [], []
    for mat, ids in sets.items():
        # the loader names a copy after its file: <material><suffix>
        lo, hi = _errors(run_lo, f"{mat}{suffix}", ids), _errors(run_hi, mat, ids)
        for meth in sorted(set(hi.columns) | set(lo.columns)):
            full_hi = meth in hi.columns and hi[meth].reindex(sorted(ids)).notna().all()
            full_lo = meth in lo.columns and lo[meth].reindex(sorted(ids)).notna().all()
            if full_hi and not full_lo:
                lost.append(dict(Comparison=label, Material=mat, Method=meth))
            if full_hi and full_lo:
                for oid in sorted(ids):
                    paired.append((label, mat, meth, oid, lo.at[oid, meth], hi.at[oid, meth]))
    p = pd.DataFrame(
        paired, columns=["Comparison", "Material", "Method", "Observation_id", "e_lo", "e_hi"]
    )
    for meth, g in p.groupby("Method"):
        rows.append(
            dict(
                Comparison=label,
                Method=meth,
                n=len(g),
                n_materials=g["Material"].nunique(),
                rms_lo=rms(g["e_lo"]),
                rms_hi=rms(g["e_hi"]),
                delta=rms(g["e_lo"]) - rms(g["e_hi"]),
            )
        )
    return pd.DataFrame(rows), pd.DataFrame(lost), p


def bootstrap(p: pd.DataFrame, methods: pd.DataFrame, rng) -> tuple[pd.DataFrame, dict]:
    """Per-method and panel-median intervals, resampling tests within materials."""
    tests = p[["Material", "Observation_id"]].drop_duplicates().reset_index(drop=True)
    groups = [np.flatnonzero(tests["Material"].to_numpy() == m) for m in tests["Material"].unique()]
    key = p.set_index(["Material", "Observation_id"])
    meths = list(methods["Method"])
    deltas = np.empty((N_BOOT, len(meths)))
    by_meth = {m: key[key["Method"] == m] for m in meths}
    for k in range(N_BOOT):
        idx = np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])
        sample = pd.MultiIndex.from_frame(tests.iloc[idx])
        for j, m in enumerate(meths):
            take = by_meth[m].reindex(sample).dropna()
            deltas[k, j] = rms(take["e_lo"]) - rms(take["e_hi"]) if len(take) else np.nan
    out = methods.copy()
    out["delta_lo"] = np.nanquantile(deltas, 0.025, axis=0)
    out["delta_hi"] = np.nanquantile(deltas, 0.975, axis=0)
    med = np.nanmedian(deltas, axis=1)
    summary = dict(
        n_methods=len(meths),
        median_delta=float(np.median(methods["delta"])),
        median_delta_lo=float(np.quantile(med, 0.025)),
        median_delta_hi=float(np.quantile(med, 0.975)),
        n_worse=int((out["delta_lo"] > 0).sum()),
        n_better=int((out["delta_hi"] < 0).sum()),
        n_undecided=int(((out["delta_lo"] <= 0) & (out["delta_hi"] >= 0)).sum()),
    )
    return out, summary


def score(run_l2: Path, run_l1: Path, run_l3: Path, work_dir: Path | None, out_dir: Path) -> None:
    cohort = FrozenCohort.from_json(COHORT_DIR / "cohort_manifest.json")
    sets = scoring_sets(cohort)
    rng = np.random.default_rng(SEED)
    all_methods, all_lost, summaries, mats = [], [], [], []
    for label, run_lo, s, suffix in (
        ("L1-L2", run_l1, sets["L1"], "_L1"),
        ("L3-L2", run_l3, sets["L3"], "_L3"),
    ):
        methods, lost, paired = compare(run_lo, run_l2, s, label, suffix)
        methods, summ = bootstrap(paired, methods, rng)
        summ.update(
            Comparison=label, n_lost=len(lost), n_tests=int(paired["Observation_id"].nunique())
        )
        summaries.append(summ)
        all_methods.append(methods)
        all_lost.append(lost)
        for mat, g in paired.groupby("Material"):
            per = g.groupby("Method").apply(
                lambda d: rms(d["e_lo"]) - rms(d["e_hi"]), include_groups=False
            )
            mats.append(
                dict(
                    Comparison=label,
                    Material=mat,
                    n_tests=g["Observation_id"].nunique(),
                    n_methods=per.size,
                    median_delta=float(per.median()),
                )
            )
    mats = pd.DataFrame(mats)
    if work_dir is not None and (work_dir / "build_log.json").is_file():
        log = json.loads((work_dir / "build_log.json").read_text(encoding="utf-8"))
        ratio = {}
        for entry in log:
            if entry["level"] == "L1" and entry["Taum1_measured"]:
                blk = entry["copy"]
                ratio[blk] = abs(math.log(entry["Taum1_measured"] / entry["Taum1_L1"]))
        mats["ratio_gap"] = np.nan
        for entry in log:
            if entry["level"] != "L1" or not entry["Taum1_measured"]:
                continue
            for i, row in mats.iterrows():
                if row["Comparison"] == "L1-L2" and entry["workbook"].endswith(
                    f"{row['Material']}.xlsx"
                ):
                    mats.at[i, "ratio_gap"] = ratio[entry["copy"]]
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(all_methods).to_csv(out_dir / "voi_methods.csv", index=False, float_format="%.6g")
    pd.DataFrame(summaries).to_csv(out_dir / "voi_summary.csv", index=False, float_format="%.6g")
    mats.to_csv(out_dir / "voi_materials.csv", index=False, float_format="%.6g")
    pd.concat(all_lost).to_csv(out_dir / "voi_lost.csv", index=False)
    if work_dir is not None:
        (out_dir / "build_log.json").write_text(
            (work_dir / "build_log.json").read_text(encoding="utf-8"), encoding="utf-8"
        )
    write_manifest(out_dir)
    print(pd.DataFrame(summaries).to_string(index=False))
    print(mats.to_string(index=False))


# --------------------------------------------------------------------------- manifest
OUTPUTS = (
    "voi_methods.csv",
    "voi_summary.csv",
    "voi_materials.csv",
    "voi_lost.csv",
    "build_log.json",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def write_manifest(out_dir: Path) -> None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        cohort_manifest_sha256=_sha256(COHORT_DIR / "cohort_manifest.json"),
        git_commit=proc.stdout.strip() or None,
        implementation_revision=IMPLEMENTATION_REVISION,
        n_boot=N_BOOT,
        seed=SEED,
        outputs={n: _sha256(out_dir / n) for n in OUTPUTS if (out_dir / n).is_file()},
    )
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def check(out_dir: Path = OUT_DIR) -> list[str]:
    path = out_dir / "manifest.json"
    if not path.is_file():
        return [f"missing {path}"]
    m = json.loads(path.read_text(encoding="utf-8"))
    problems = [
        f"{n}: hash differs from manifest"
        for n, sha in m["outputs"].items()
        if not (out_dir / n).is_file() or _sha256(out_dir / n) != sha
    ]
    if _sha256(PROTOCOL) != m["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    if _sha256(COHORT_DIR / "cohort_manifest.json") != m["cohort_manifest_sha256"]:
        problems.append("cohort manifest changed since the run")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    sub = parser.add_subparsers(dest="cmd")
    b = sub.add_parser("build", help="write the information-level workbook copies")
    b.add_argument("work_dir", type=Path)
    s = sub.add_parser("score", help="score L1 and L3 against the v15b production run")
    s.add_argument("run_l2", type=Path)
    s.add_argument("run_l1", type=Path)
    s.add_argument("run_l3", type=Path)
    s.add_argument("--work-dir", type=Path, default=None)
    s.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args(argv)
    if args.check:
        problems = check()
        print("\n".join(problems) or f"value-of-information outputs at {OUT_DIR} are intact")
        if problems:
            raise SystemExit(1)
    elif args.cmd == "build":
        for entry in build(args.work_dir):
            print(entry)
    elif args.cmd == "score":
        score(args.run_l2, args.run_l1, args.run_l3, args.work_dir, args.out_dir)
    else:
        parser.print_help()


if __name__ == "__main__":
    main()

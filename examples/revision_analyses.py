"""Revision analyses R1-R3 of the accuracy ceiling: leakage, grouped LODO and cluster bootstrap.

Implements the post hoc protocol `docs/research/revision-protocol.md` (review of 22 December
2026, issues 4 and 7) on the v15b cohort and the pipeline run it was frozen from.

Usage:
    uv run python examples/revision_analyses.py <pipeline_results_dir>
    uv run python examples/revision_analyses.py --check

- R1: a leakage table (criterion -> cohort datasets its original paper used), and LODO, oracle
  and error budget without the leaked (criterion, dataset) cells, or without BP and CAIM (and
  PI, MMP) on the fatigue-limit datasets;
- R2: LODO that leaves out a whole material batch (R2a) or grade (R2b);
- R3: intervals that resample datasets within each class (R3a), or datasets then tests (R3b),
  next to the test-level intervals of the primary run; and the sign count per dataset.

Estimators, LODO rule, budget ladder, floors and batch scale are those of the primary run.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.accuracy_ceiling import LODO_MIN_COVERAGE, rms  # noqa: E402
from examples.accuracy_ceiling_sensitivity import material_data, reading  # noqa: E402
from examples.error_budget import SHARES, budget_levels, largest_shares  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.models.references import IMPLEMENTATION_REVISION  # noqa: E402
from multifat.report.cohort import FrozenCohort  # noqa: E402

COHORT_DIR = REPO_ROOT / "examples" / "data" / "v15b_cohort"
CEILING_DIR = REPO_ROOT / "examples" / "data" / "accuracy_ceiling"
OUT_DIR = REPO_ROOT / "examples" / "data" / "revision"
PAPERS = REPO_ROOT / "tests" / "data" / "papers"
PROTOCOL = REPO_ROOT / "docs" / "research" / "revision-protocol.md"
INPUTS = {
    "cohort_manifest.json": COHORT_DIR / "cohort_manifest.json",
    "cell_stats_all.csv": COHORT_DIR / "cell_stats_all.csv",
    "ceiling_tests.csv": CEILING_DIR / "ceiling_tests.csv",
    "ceiling_by_material.csv": CEILING_DIR / "ceiling_by_material.csv",
    "ceiling_by_class.csv": CEILING_DIR / "ceiling_by_class.csv",
    "ceiling_manifest.json": CEILING_DIR / "manifest.json",
}
OUTPUTS = (
    "leakage_table.csv",
    "picks.csv",
    "lodo_by_class.csv",
    "budget_by_class.csv",
    "sign_count.csv",
)

N_BOOT = 2000
SEED = 0
TOL_MPA = 1.5  # load match: amplitudes and means (protocol R1.0)
TOL_DEG = 1.5  # load match: phase
TOL_LIFE = 0.01  # load match on a fatigue-life dataset: relative life agreement (A1)
MIN_ROWS = 2  # distinct matched paper rows of one material group
BUDGET_CLASSES = ("Umean", "Tmean", "IP", "OP", "IPm", "OPm")
POOLED = "all_life"
LEVELS = ("source", "load_match", "same_series", "database", "uncertain")
LEAKED_R1A = ("source", "load_match", "same_series", "database")
FATLIM_METHODS = ("BP", "CAIM")
COAUTHORED = ("BP", "CAIM", "PI", "MMP")

# R2: groups of datasets left out together (protocol R2a, R2b)
BATCH_GROUPS = (("42CrMo4_FABEST", "42CrMo4_FABEST_bar"),)
GRADE_GROUPS = (
    ("42CrMo4_FABEST", "42CrMo4_FABEST_bar", "42CrMo4_Reis", "42CrMo4_Santus"),
    ("Al7075_T6", "Al7075_T651_Wang", "Al7075_T651_Karolczuk"),
    ("34Cr4", "34Cr4_Zenner1983", "34Cr4_FKM105"),
)
# grade keywords of the fatigue-life datasets, for paper tables that print no life (A1)
GRADE_KEYS = {
    "42CrMo4_FABEST": "42crmo4",
    "42CrMo4_FABEST_bar": "42crmo4",
    "42CrMo4_Reis": "42crmo4",
    "42CrMo4_Santus": "42crmo4",
    "Al2024_T3_Gates": "2024",
    "Al6082_T6_Susmel": "6082",
    "Al7075_T6": "7075",
    "Al7075_T651_Karolczuk": "7075",
    "Al7075_T651_Wang": "7075",
    "Cr5_WorkRoll_Kim": "5% cr",
    "Ti6Al4V_Berto": "ti",
}


# --------------------------------------------------------------------------- R1.0 load match
def _f(value) -> float:
    try:
        out = float(value)
    except (TypeError, ValueError):
        return 0.0
    return 0.0 if math.isnan(out) else out


def channels(ax=(0.0, 0.0, 0.0), hoop=(0.0, 0.0, 0.0), shear=(0.0, 0.0, 0.0)) -> dict:
    """Channel -> (amplitude, mean, phase lag behind the axial channel in deg)."""
    return {"axial": ax, "hoop": hoop, "torsion": shear}


def workbook_channels(case: dict) -> dict:
    """The channels of a workbook state from its harmonic tensors (as `tools/crosscheck_fatlim`)."""
    h = case["harmonics"]
    axial = complex(h["S_sin"][1, 1], h["S_cos"][1, 1])
    out = {}
    for name, (i, j) in (("axial", (1, 1)), ("hoop", (0, 0)), ("torsion", (0, 1))):
        z = complex(h["S_sin"][i, j], h["S_cos"][i, j])
        a, m = abs(z), float(h["S_mean"][i, j])
        d = (
            float(np.degrees(np.angle(axial / z))) % 360.0
            if a > 1e-9 and abs(axial) > 1e-9
            else 0.0
        )
        out[name] = (a, m, d)
    return out


def same_loads(a: dict, b: dict, tol_mpa: float = TOL_MPA, tol_deg: float = TOL_DEG) -> bool:
    """Amplitudes and means within `tol_mpa`, phases within `tol_deg` (sign of the lag free)."""
    for name in a:
        (aa, am, ad), (ba, bm, bd) = a[name], b[name]
        if abs(aa - ba) > tol_mpa or abs(am - bm) > tol_mpa:
            return False
        if aa > 1e-6 and name != "axial":
            gap = min(abs(ad - bd) % 360.0, 360.0 - abs(ad - bd) % 360.0)
            mirror = min(abs(ad + bd) % 360.0, 360.0 - abs(ad + bd) % 360.0)
            if min(gap, mirror) > tol_deg:
                return False
    return True


def is_reference(state: dict, tol: float = TOL_MPA) -> bool:
    """A pure reversed axial, hoop or torsion state (calibration reference, not counted)."""
    active = [k for k, (a, m, _) in state.items() if a > tol or abs(m) > tol]
    return len(active) == 1 and all(abs(m) <= tol for _, m, _ in state.values())


def _rows(name: str) -> list[dict]:
    with open(PAPERS / name, encoding="utf-8") as handle:
        return list(csv.DictReader(line for line in handle if not line.startswith("#")))


def _ax_sh(sa, sm, ta, tm, phase, label, life=None):
    return channels((_f(sa), _f(sm), 0.0), shear=(_f(ta), _f(tm), _f(phase))), label, life


def _vu(r):
    return (
        channels(
            (_f(r["sigma_xx_a"]), _f(r["sigma_xx_m"]), 0.0),
            (_f(r.get("sigma_yy_a")), _f(r.get("sigma_yy_m")), _f(r.get("delta_yy"))),
            (_f(r.get("sigma_xy_a")), _f(r.get("sigma_xy_m")), _f(r.get("delta_xy"))),
        ),
        None,
        None,
    )


def _robert(r):
    return (
        channels(
            (_f(r["sigma_11a"]), _f(r["sigma_11m"]), 0.0),
            (_f(r.get("sigma_22a")), _f(r.get("sigma_22m")), _f(r.get("delta_2"))),
            (_f(r["sigma_12a"]), _f(r["sigma_12m"]), _f(r.get("delta_12"))),
        ),
        None,
        None,
    )


def _fatlim(r):
    return (
        channels(
            (_f(r["sx_a"]), _f(r["sx_m"]), 0.0),
            (_f(r["sy_a"]), _f(r["sy_m"]), _f(r["d_sy"])),
            (_f(r["txy_a"]), _f(r["txy_m"]), _f(r["d_txy"])),
        ),
        None,
        None,
    )


# criterion -> transcribed tables of its original paper (references.py), with a row reader
# returning (channels, material label or None, life or None)
PAPER_TABLES = {
    "GAM": [
        (
            "goncalves2005_tables1_4.csv",
            lambda r: _ax_sh(
                r["sigma_a"], r["sigma_m"], r["tau_a"], r["tau_m"], r["beta"], r["material"]
            ),
        )
    ],
    "CARSPA": [
        (
            "carpinteri2001_tables2_4.csv",
            lambda r: _ax_sh(r["sigma_a"], 0, r["tau_a"], 0, r["beta"], r["material"]),
        )
    ],
    "NINIC": [
        (
            "ninic2006_tables2_5.csv",
            lambda r: _ax_sh(r["sigma_a"], 0, r["tau_a"], 0, r["phi"], r["material"]),
        )
    ],
    "RFB": [(f"robert1994_table{t}.csv", _robert) for t in (1, 2, 3)],
    "VHN": [(f"vu2010_table{t}.csv", _vu) for t in range(1, 15)],
    "WANG2018": [
        (
            "wang2018_tables3_5.csv",
            lambda r: _ax_sh(
                r["sigma_a"], r["sigma_m"], r["tau_a"], r["tau_m"], r["delta"], "7075", r["N_f"]
            ),
        )
    ],
    "WANG2022": [
        (
            "wang2022_tables4_7.csv",
            lambda r: _ax_sh(
                r["sigma_a"], r["sigma_m"], r["tau_a"], 0, r["delta"], None, r["N_exp"]
            ),
        )
    ],
    "ZHANGYAO": [
        (
            "zhang_yao2011_tables3_8.csv",
            lambda r: _ax_sh(
                r["sigma_a"], r["sigma_m"], r["tau_a"], r["tau_m"], r["delta"], r["material"]
            ),
        )
    ],
    "SWTD": [
        (
            "kujawski2014_table3.csv",
            lambda r: _ax_sh(
                r["sigma_a"], r["sigma_m"], r["tau_a"], 0, 90 if r["path"] == "D" else 0, "7075",
                r["Nf"],
            ),
        )
    ],  # fmt: skip
    "CAIM": [
        (
            "bohme2026_table2.csv",
            lambda r: _ax_sh(0, r["sigma_xm"], r["tau_xya"], 0, 0, r["group"]),
        )
    ],
}
FATLIM_TABLE = ("cizova2021_fatlim.csv", _fatlim)

# Links that the numeric rule cannot find, with their evidence (protocol R1.0 and A1).
DOCUMENTED = (
    (
        "WANG2018",
        "Al7075_T651_Wang",
        "source",
        "workbook Summary and PROVENANCE: Wang, Shang, Sun & Chen 2018 (doi:10.1016/"
        "j.tafmec.2017.10.007), Tables 3-5, the paper that proposes WANG2018",
    ),
    (
        "RFB",
        "30NCD16",
        "source",
        "PROVENANCE d161: workbook rows 17-28 are Table 3 of Robert, Fogue & Bahuaud 1994, the "
        "paper that proposes RFB",
    ),
    (
        "SIH",
        "34Cr4",
        "source",
        "workbook Summary: Heidenreich, Richter & Zenner 1984, 'Schubspannungsintensitaets"
        "hypothese - weitere experimentelle und theoretische Untersuchungen', a development "
        "report of the SIH by its authors; the implemented form is Zenner, Simbuerger & Liu 2000",
    ),
    (
        "SIH",
        "34Cr4_FKM105",
        "source",
        "workbook Summary and PROVENANCE d149: FKM-Heft 105 (Heidenreich, Zenner & Richter 1983),"
        " 'Schubspannungsintensitaetshypothese - Dauerschwingfestigkeit bei mehrachsiger "
        "Beanspruchung', the SIH development report; implemented form Zenner et al. 2000",
    ),
    (
        "SIH",
        "34Cr4_Zenner1983",
        "uncertain",
        "Zenner, Heidenreich & Richter 1983, 'Bewertung von Festigkeitshypothesen ...', by the "
        "SIH authors; whether it proposes or calibrates the SIH is not checked (paper not in the "
        "repository)",
    ),
    (
        "CARSPA",
        "982FA",
        "same_series",
        "Carpinteri & Spagnoli 2001 Tables 2-4 are the Nishihara-Kawamoto hard steel limits "
        "(f_-1 313.9, t_-1 196.2 MPa, as 982FA), printed with other values (e.g. 308.0/63.9 "
        "against 304.4/63.9 MPa)",
    ),
    (
        "LIUMAHADEVAN",
        "982FA",
        "same_series",
        "Liu & Mahadevan 2005 Figs. 2-5 (tests/methods/test_liu_mahadevan.py): hard steel "
        "313.9/196.2 MPa at 0-90 deg, the Nishihara-Kawamoto series; figures only",
    ),
    (
        "LIUMAHADEVAN",
        "34Cr4",
        "same_series",
        "Liu & Mahadevan 2005 Figs. 2-5: 34Cr4 410/256 MPa at 0/60/90 deg, the limits of 5_34Cr4 "
        "(Heidenreich et al. 1984 charge 1); figures only",
    ),
    (
        "LIUMAHADEVAN",
        "30NCD16",
        "same_series",
        "Liu & Mahadevan 2005 Figs. 2-5: 30NCD16 660/410 MPa at 0-90 deg (Froustey & Lasserre); "
        "figures only",
    ),
    (
        "PAPADOPOULOS",
        "982FA",
        "uncertain",
        "earlier papers of the same author (Papadopoulos et al. 1997 Table 1; Papadopoulos 1999 "
        "CISM) use the Nishihara-Kawamoto hard steel; the data of the 2001 paper "
        "(references.py) are not transcribed",
    ),
    (
        "PAPADOPOULOS",
        "34Cr4",
        "uncertain",
        "Papadopoulos et al. 1997 Table 1 prints 14 states of 5_34Cr4; the data of the 2001 "
        "paper are not transcribed",
    ),
    (
        "PAPADOPOULOS",
        "30NCD16",
        "uncertain",
        "Papadopoulos et al. 1997 Table 1 and Papadopoulos 1999 CISM Tables 2-3 print 30NCD16 "
        "states; the data of the 2001 paper are not transcribed",
    ),
    (
        "BP",
        "34Cr4_FKM105",
        "database",
        "PROVENANCE: 8 FatLim items (group Hei) match workbook rows on the axial and torsion "
        "channels (the FatLim hoop description differs, d141)",
    ),
    (
        "CAIM",
        "34Cr4_FKM105",
        "database",
        "as BP: 8 FatLim items of group Hei (PROVENANCE)",
    ),
    (
        "BP",
        "982FA",
        "uncertain",
        "not in the FatLim validation set by load match; PROVENANCE notes that FatLim holds "
        "other test series of this material",
    ),
    (
        "CAIM",
        "982FA",
        "uncertain",
        "as BP",
    ),
)
# PI (Papuga & Ruzicka 2008) was validated on a data set compiled by its first author, the
# precursor of FatLim; its item list is not in the repository: uncertain on every FatLim dataset.
PI_NOTE = (
    "Papuga & Ruzicka 2008 validate PI on a literature data set compiled by the first author "
    "(precursor of FatLim); the items are not in the repository"
)
FATLIM_NOTE = {
    "BP": "Boehme & Papuga 2024 develop BP on the FatLim database (data-driven)",
    "CAIM": "Boehme, Papuga & Lange 2026 use FatLim groups (Table 2: BaB, Bai, FAD, FLB, ...)",
}


def _group_key(label, row: dict) -> str:
    if label:
        return str(label)
    for keys in (("f_m1", "t_m1"), ("table",)):
        if all(k in row for k in keys):
            return "/".join(str(row[k]) for k in keys)
    return "all"


def match_table(states: list[tuple[dict, float]], rows, reader, *, life_grade: str | None):
    """Matched distinct paper rows per material group of one paper table.

    Parameters
    ----------
    states : list of (channels, life)
        Multiaxial states of one dataset (references left out), with their lives (NaN for
        limit states).
    rows : list of dict
        Paper rows.
    reader : callable
        Row -> (channels, material label or None, life or None).
    life_grade : str or None
        Grade keyword of a fatigue-life dataset (None for a fatigue-limit dataset).

    Returns
    -------
    dict
        Group -> set of matched paper row indices.
    """
    hits: dict[str, set[int]] = {}
    parsed = [(k, *reader(r), r) for k, r in enumerate(rows)]
    for state, life in states:
        for k, chans, label, plife, row in parsed:
            if is_reference(chans) or not same_loads(state, chans):
                continue
            if life_grade is not None:
                if plife is not None and _f(plife) > 0:
                    if abs(_f(plife) / life - 1.0) > TOL_LIFE:
                        continue
                elif label is None or life_grade not in str(label).lower():
                    continue
            hits.setdefault(_group_key(label, row), set()).add(k)
    return hits


def dataset_states(cohort: FrozenCohort, materials: set[str]) -> dict:
    """Multiaxial (non-reference) states and lives of every cohort dataset in `materials`."""
    out = {}
    for mc in cohort.materials:
        if mc.material not in materials:
            continue
        block = next(iter(load_material_workbook(REPO_ROOT / mc.workbook).values()))
        states = []
        for kind in ("cases", "runouts"):
            for case in block[kind].values():
                if not isinstance(case.get("harmonics"), dict):
                    continue
                chans = workbook_channels(case)
                if not is_reference(chans):
                    life = case["meta"].get("Nf_cycles")
                    states.append((chans, float(life) if life else float("nan")))
        out[mc.material] = (mc.assessment, states)
    return out


def build_leakage_table(cohort: FrozenCohort, cells: pd.DataFrame) -> pd.DataFrame:
    """Criterion -> cohort datasets its original paper used (protocol R1.0, amendment A1)."""
    kinds = cells.groupby("Material")["Assessment"].first().to_dict()
    states = dataset_states(cohort, set(kinds))
    rows = {}

    def put(method, material, level, n, source, note):
        key = (method, material)
        old = rows.get(key)
        new = dict(
            Method=method,
            Material=material,
            Assessment=kinds[material],
            evidence=level,
            n_matched_rows=n,
            paper_table=source,
            note=note,
        )
        if old is None:
            rows[key] = new
            return
        first, second = (
            (new, old) if LEVELS.index(level) < LEVELS.index(old["evidence"]) else (old, new)
        )
        rows[key] = dict(
            first,
            n_matched_rows=np.nanmax([_f(first["n_matched_rows"]), _f(second["n_matched_rows"])]) or np.nan,
            paper_table=first["paper_table"] or second["paper_table"],
            note=f"{first['note']}; also: {second['note']}",
        )  # fmt: skip

    for method, tables in PAPER_TABLES.items():
        for name, reader in tables:
            paper_rows = _rows(name)
            for mat, (kind, sts) in states.items():
                grade = GRADE_KEYS.get(mat) if kind == "fatigue_life" else None
                hits = match_table(sts, paper_rows, reader, life_grade=grade)
                best = max((len(v) for v in hits.values()), default=0)
                if best >= MIN_ROWS:
                    group = max(hits, key=lambda g: len(hits[g]))
                    put(
                        method,
                        mat,
                        "load_match",
                        best,
                        name,
                        f"{best} distinct paper rows (group {group}) match multiaxial states "
                        f"of the dataset",
                    )
    name, reader = FATLIM_TABLE
    fat_rows = _rows(name)
    for mat, (kind, sts) in states.items():
        if kind != "fatigue_limit":
            continue
        hits = match_table(sts, fat_rows, reader, life_grade=None)
        best = max((len(v) for v in hits.values()), default=0)
        if best >= MIN_ROWS:
            for method in FATLIM_METHODS:
                put(
                    method,
                    mat,
                    "database",
                    best,
                    name,
                    f"{FATLIM_NOTE[method]}; {best} FatLim items (Papuga et al. 2018 validation "
                    "set) match multiaxial states of the dataset; item list of the development "
                    "set not in the repository",
                )
            put("PI", mat, "uncertain", best, name, PI_NOTE)
    for method, mat, level, note in DOCUMENTED:
        if mat in kinds:
            put(method, mat, level, np.nan, "", note)
            if level == "database":
                put("PI", mat, "uncertain", np.nan, "", PI_NOTE)
    table = pd.DataFrame(rows.values())
    table["R1a"] = table["evidence"].isin(LEAKED_R1A)
    table["R1a_plus"] = True
    return table.sort_values(["Assessment", "Method", "Material"]).reset_index(drop=True)


# --------------------------------------------------------------------------- selection
def lodo_picks(
    cells: pd.DataFrame,
    *,
    drop_cells=frozenset(),
    exclude=frozenset(),
    groups=(),
) -> dict[str, str]:
    """LODO pick per held-out dataset under the primary rule.

    Parameters
    ----------
    cells : DataFrame
        Per-dataset statistics of every method (`Method`, `Material`, `Assessment`, `z`).
    drop_cells : set of (method, material)
        Cells removed from the selection evidence.
    exclude : set of (method, material)
        Methods that are not candidates when the material is held out.
    groups : iterable of tuples of materials
        Datasets left out together; any other dataset is its own group.

    Returns
    -------
    dict
        Held-out material -> picked method (lowest mean z on the datasets outside its group,
        among the methods scored there on at least 75 % of those datasets and on the held-out
        dataset).
    """
    group_of = {m: set(g) for g in groups for m in g}
    keep = [(m, mat) not in drop_cells for m, mat in zip(cells["Method"], cells["Material"])]
    evidence = cells[keep]
    out = {}
    for _, grp in cells.groupby("Assessment"):
        ev = evidence[evidence["Assessment"] == grp["Assessment"].iloc[0]]
        for held in sorted(grp["Material"].unique()):
            out_group = group_of.get(held, {held})
            others = ev[~ev["Material"].isin(out_group)]
            n_others = grp.loc[~grp["Material"].isin(out_group), "Material"].nunique()
            on_held = set(grp.loc[grp["Material"] == held, "Method"])
            cov = others.groupby("Method")["Material"].nunique()
            ok = set(cov[cov >= LODO_MIN_COVERAGE * n_others].index) & on_held
            ok = {m for m in ok if (m, held) not in exclude}
            scores = others[others["Method"].isin(ok)].groupby("Method")["z"].mean()
            out[held] = scores.sort_values(kind="mergesort").index[0]
    return out


def oracle_picks(cells: pd.DataFrame, *, exclude=frozenset()) -> dict[str, str]:
    """Per dataset, the method with the lowest RMS, without the (method, material) in `exclude`."""
    keep = [(m, mat) not in exclude for m, mat in zip(cells["Method"], cells["Material"])]
    c = cells[keep]
    return {mat: g.loc[g["rms"].idxmin(), "Method"] for mat, g in c.groupby("Material")}


def variants(cells: pd.DataFrame, leak: pd.DataFrame) -> dict[str, dict]:
    """Selection settings of every variant of the protocol (R1, R2)."""
    limit_mats = cells.loc[cells["Assessment"] == "fatigue_limit", "Material"].unique()
    r1a = frozenset(zip(leak.loc[leak["R1a"], "Method"], leak.loc[leak["R1a"], "Material"]))
    r1ap = frozenset(zip(leak["Method"], leak["Material"]))
    no_fatlim = frozenset((m, mat) for m in FATLIM_METHODS for mat in limit_mats)
    no_coauth = frozenset((m, mat) for m in COAUTHORED for mat in limit_mats)
    return {
        "PRIMARY": dict(),
        "R1a": dict(drop_cells=r1a, exclude=r1a),
        "R1a_plus": dict(drop_cells=r1ap, exclude=r1ap),
        "R1b_no_BP_CAIM": dict(exclude=no_fatlim),
        "R1c_no_BP_CAIM_PI_MMP": dict(exclude=no_coauth),
        "R2a_batch": dict(groups=BATCH_GROUPS),
        "R2b_grade": dict(groups=GRADE_GROUPS),
    }


def all_picks(cells: pd.DataFrame, leak: pd.DataFrame) -> pd.DataFrame:
    rows = []
    base_l, base_o = lodo_picks(cells), oracle_picks(cells)
    for name, kw in variants(cells, leak).items():
        lodo = lodo_picks(cells, **kw)
        oracle = oracle_picks(cells, exclude=kw.get("exclude", frozenset()))
        for mat in sorted(lodo):
            kind = cells.loc[cells["Material"] == mat, "Assessment"].iloc[0]
            rows.append(
                dict(
                    Variant=name,
                    Assessment=kind,
                    Material=mat,
                    LODO=lodo[mat],
                    ORACLE=oracle[mat],
                    LODO_changed=lodo[mat] != base_l[mat],
                    ORACLE_changed=oracle[mat] != base_o[mat],
                )
            )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- per-test errors
def method_error(wide: pd.DataFrame, oid: str, method: str) -> float:
    """Error of `method` on test `oid` (NaN if absent)."""
    if oid not in wide.index or method not in wide.columns:
        return float("nan")
    return float(wide.at[oid, method])


def variant_tests(tests: pd.DataFrame, data: dict, picks: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Per variant, the ceiling tests with the LODO and ORACLE errors of the variant's picks."""
    out = {}
    for name, p in picks.groupby("Variant", sort=False):
        lodo = p.set_index("Material")["LODO"].to_dict()
        oracle = p.set_index("Material")["ORACLE"].to_dict()
        t = tests[tests["Material"].isin(lodo)].copy()
        t["LODO"] = [
            method_error(data[r.Material]["wide"], r.Observation_id, lodo[r.Material])
            for r in t.itertuples()
        ]
        t["ORACLE"] = [
            method_error(data[r.Material]["wide"], r.Observation_id, oracle[r.Material])
            for r in t.itertuples()
        ]
        t["LODO_method"] = t["Material"].map(lodo)
        t["ORACLE_method"] = t["Material"].map(oracle)
        out[name] = t
    return out


# --------------------------------------------------------------------------- bootstrap draws
def test_draw(strata: np.ndarray, rng) -> np.ndarray:
    """Primary draw: resample tests within each dataset."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    return np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])


def cluster_draw(strata: np.ndarray, rng, *, two_stage: bool = False) -> np.ndarray:
    """R3: resample datasets with replacement (all their tests), then optionally the tests."""
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    picked = rng.integers(0, len(groups), len(groups))
    if two_stage:
        return np.concatenate([groups[i][rng.integers(0, groups[i].size, groups[i].size)] for i in picked])  # fmt: skip
    return np.concatenate([groups[i] for i in picked])


def n_distinct_draws(m: int) -> int:
    """Number of distinct multisets of m datasets drawn from m: C(2m - 1, m)."""
    return math.comb(2 * m - 1, m)


DRAWS = (
    ("test", lambda s, rng: test_draw(s, rng)),
    ("cluster", lambda s, rng: cluster_draw(s, rng)),
    ("two_stage", lambda s, rng: cluster_draw(s, rng, two_stage=True)),
)


def _ci(values) -> tuple[float, float]:
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    return (float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))) if v.size else (np.nan,) * 2


# --------------------------------------------------------------------------- summaries
def lodo_by_class(vt: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """RMS of VM, LODO and ORACLE and LODO - VM with test, cluster and two-stage intervals."""
    rows = []
    for name, t in vt.items():
        for (kind, cls), g in t.groupby(["Assessment", "Class"], sort=True):
            ok = np.isfinite(g["LODO"].to_numpy(float)) & np.isfinite(g["VM"].to_numpy(float))
            g = g[ok]
            if len(g) < 3:
                continue
            vm, lodo = g["VM"].to_numpy(float), g["LODO"].to_numpy(float)
            oracle = g["ORACLE"].to_numpy(float)
            strata = g["Material"].to_numpy()
            m = int(np.unique(strata).size)
            row = dict(
                Variant=name,
                Assessment=kind,
                Class=cls,
                n=len(g),
                n_datasets=m,
                n_distinct_cluster_draws=n_distinct_draws(m),
                rms_VM=rms(vm),
                rms_LODO=rms(lodo),
                rms_ORACLE=rms(oracle[np.isfinite(oracle)]),
                d_LODO_VM=rms(lodo) - rms(vm),
            )
            for label, draw in DRAWS:
                rng = np.random.default_rng(SEED)
                boot = []
                for _ in range(N_BOOT):
                    idx = draw(strata, rng)
                    boot.append(rms(lodo[idx]) - rms(vm[idx]))
                lo, hi = _ci(boot)
                row[f"{label}_lo"], row[f"{label}_hi"] = lo, hi
                row[f"{label}_reading"] = reading(lo, hi)
            rows.append(row)
    out = pd.DataFrame(rows)
    # the primary reading is that of the committed ceiling run (its own bootstrap draws)
    ceil = pd.read_csv(INPUTS["ceiling_by_class.csv"])
    ceil = ceil[ceil["Estimator"] == "LODO"].set_index(["Assessment", "Class"])
    key = list(zip(out["Assessment"], out["Class"]))
    out["primary_lo"] = [ceil["d_vs_vm_lo"].get(k, np.nan) for k in key]
    out["primary_hi"] = [ceil["d_vs_vm_hi"].get(k, np.nan) for k in key]
    out["primary_reading"] = [
        reading(lo, hi) if np.isfinite(lo) else None
        for lo, hi in zip(out["primary_lo"], out["primary_hi"])
    ]
    out["same_reading_as_primary"] = out["test_reading"] == out["primary_reading"]
    return out


def _budget_draws(g: pd.DataFrame, batch2: float, draw) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    cols = {c: g[c].to_numpy(float) for c in ("VM", "LODO", "ORACLE", "floor2")}
    strata = g["Material"].to_numpy()
    classes = g["Class"].to_numpy()
    out = []
    for _ in range(N_BOOT):
        if draw is DRAWS[0][1]:  # test level, as the primary budget: within datasets of the pool
            idx = draw(strata, rng)
        else:  # R3: every class keeps its place in the pool; draw within each class, then pool
            idx = np.concatenate(
                [np.flatnonzero(classes == c)[draw(strata[classes == c], rng)] for c in np.unique(classes)]
            )  # fmt: skip
        out.append(
            budget_levels(*(cols[c][idx] for c in ("VM", "LODO", "ORACLE", "floor2")), batch2)
        )
    return pd.DataFrame(out)


def budget_by_class(vt: dict[str, pd.DataFrame], floors: dict, batch2: float) -> pd.DataFrame:
    """Budget shares by life class and pooled, with test, cluster and two-stage intervals."""
    rows = []
    for name, t in vt.items():
        life = t[
            (t["Assessment"] == "fatigue_life")
            & (t["Role"] == "assessed")
            & t["Class"].isin(BUDGET_CLASSES)
        ]
        life = life[np.isfinite(life[["VM", "LODO", "ORACLE"]].to_numpy(float)).all(axis=1)]
        life = life.assign(floor2=life["Material"].map(floors) ** 2)
        sets = [(c, life[life["Class"] == c]) for c in BUDGET_CLASSES] + [(POOLED, life)]
        for cls, g in sets:
            if g.empty:
                continue
            point = budget_levels(g["VM"], g["LODO"], g["ORACLE"], g["floor2"], batch2)
            row = dict(
                Variant=name,
                Class=cls,
                n=len(g),
                n_datasets=g["Material"].nunique(),
                rms_VM=math.sqrt(point["M_VM"]),
                rms_LODO=math.sqrt(point["M_LODO"]),
                rms_OR=math.sqrt(point["M_OR"]),
            )
            row.update({s: point[s] for s in SHARES})
            for label, draw in DRAWS:
                boot = _budget_draws(g, batch2, draw)
                lo, hi = boot.quantile(0.025).to_dict(), boot.quantile(0.975).to_dict()
                for s in SHARES:
                    row[f"{s}_{label}_lo"], row[f"{s}_{label}_hi"] = lo[s], hi[s]
                row[f"largest_{label}"] = largest_shares(point, lo, hi)
            rows.append(row)
    return pd.DataFrame(rows)


def sign_count(vt: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Per class, the datasets on which LODO has a lower RMS than VM."""
    rows = []
    for name, t in vt.items():
        t = t[np.isfinite(t["LODO"].to_numpy(float))]
        for (kind, cls), g in t.groupby(["Assessment", "Class"], sort=True):
            per = g.groupby("Material").apply(
                lambda d: rms(d["LODO"]) - rms(d["VM"]), include_groups=False
            )
            rows.append(
                dict(
                    Variant=name,
                    Assessment=kind,
                    Class=cls,
                    n_datasets=len(per),
                    n_lodo_better=int((per < 0).sum()),
                    datasets_lodo_worse=";".join(sorted(per.index[per >= 0])),
                )
            )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- manifest
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def write_manifest(out_dir: Path, results_dir: Path) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        post_hoc=True,
        git_commit=_git_head(),
        implementation_revision=IMPLEMENTATION_REVISION,
        pipeline_results=re.sub(r".*/", "<scratch>/", str(results_dir)),
        n_boot=N_BOOT,
        seed=SEED,
        tolerances=dict(mpa=TOL_MPA, deg=TOL_DEG, life=TOL_LIFE, min_rows=MIN_ROWS),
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
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="full pipeline output dir")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    parser.add_argument(
        "--leakage-only", action="store_true", help="write the leakage table only (R1.0)"
    )
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"revision outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    if args.leakage_only:
        warnings.filterwarnings("ignore")
        cohort = FrozenCohort.from_json(INPUTS["cohort_manifest.json"])
        leak = build_leakage_table(cohort, pd.read_csv(INPUTS["cell_stats_all.csv"]))
        args.out_dir.mkdir(parents=True, exist_ok=True)
        leak.to_csv(args.out_dir / "leakage_table.csv", index=False)
        print(leak.drop(columns="note").to_string(index=False))
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")
    warnings.filterwarnings("ignore")

    cohort = FrozenCohort.from_json(INPUTS["cohort_manifest.json"])
    cells = pd.read_csv(INPUTS["cell_stats_all.csv"])
    tests = pd.read_csv(INPUTS["ceiling_tests.csv"])
    mats = pd.read_csv(INPUTS["ceiling_by_material.csv"])
    batch2 = json.loads(INPUTS["ceiling_manifest.json"].read_text())["floor"]["batch"] ** 2
    floors = mats.set_index("Material")["floor_loo"].to_dict()

    leak = build_leakage_table(cohort, cells)
    picks = all_picks(cells, leak)
    data = material_data(args.results_dir, cohort, tests)
    vt = variant_tests(tests, data, picks)
    prim = vt["PRIMARY"]
    for col in ("LODO", "ORACLE"):
        gap = np.nanmax(np.abs(prim[col].to_numpy(float) - tests[col].to_numpy(float)))
        if gap > 1e-5 or (prim[f"{col}_method"] != tests[f"{col}_method"]).any():
            raise SystemExit(f"{col}: the primary variant does not reproduce the ceiling run")

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fmt = dict(index=False, float_format="%.6g")
    leak.to_csv(out / "leakage_table.csv", index=False)
    picks.to_csv(out / "picks.csv", index=False)
    by_class = lodo_by_class(vt)
    by_class.to_csv(out / "lodo_by_class.csv", **fmt)
    budget = budget_by_class(vt, floors, batch2)
    budget.to_csv(out / "budget_by_class.csv", **fmt)
    signs = sign_count(vt)
    signs.to_csv(out / "sign_count.csv", index=False)
    write_manifest(out, args.results_dir)
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(leak[["Method", "Material", "evidence", "n_matched_rows"]].to_string(index=False))
        print(picks[picks["LODO_changed"] | picks["ORACLE_changed"]].to_string(index=False))


if __name__ == "__main__":
    main()

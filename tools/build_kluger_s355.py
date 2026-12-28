"""Build the life workbook 28_S355_Kluger from Kluger, Karolczuk & Derda (2020).

Source: Kluger K, Karolczuk A, Derda S. Application of life-dependent material parameters to
fatigue life prediction under multiaxial and non-zero mean loading. Materials 2020;13:1587,
doi:10.3390/ma13071587 (CC BY 4.0), with its Mendeley Data deposit doi:10.17632/spcvbphfdn.2
(CC BY 4.0). The deposit is copied in Experimental_Data/sources/Kluger2020/s355_tests.csv, checked
against Table A2 of the paper and against the constant-amplitude deposit of Karolczuk & Kluger
(2020), doi:10.17632/4tkphyg457.1 (CC0), which holds the same fully reversed tests.

Scope (decision d167): S355 steel, rolled bar of 22 mm, smooth hourglass specimens (Fig. 1 of the
paper), plane bending and torsion from one lever force (Section 4), 5-30 Hz, life = 20 % stiffness
drop. 144 tests (5 run-outs):

  - fully reversed plane bending (26), torsion (27) and in-phase bending-torsion at
    tau_a/sigma_a = 0.5 (20) and about 1.01 (13);
  - the same four loadings at R = -0.5 and R = 0 (58 tests, Table A2), static and cyclic parts
    in phase;
  - nominal surface stresses as copied from the deposit; bending enters the axial column with
    "derived from" = BENDING (stress gradient not modelled, as d122);
  - a deposit row enters when a second source confirms it (column ``imported``); one torsion test
    of the deposit is confirmed by neither and is left out.
  - Summary: E, Sy, Su of Table 4; nu = 0.3, not given by the paper (declared value, flagged).
    Sigm1 and Taum1 are the authors' Table 5 regressions log N = A - m log(sigma) for R = -1
    bending and torsion, evaluated at N = 2e6 cycles, the reference the paper uses for its fixed
    material parameters (Section 5).

Usage: uv run python tools/build_kluger_s355.py [transcription.csv] [output.xlsx]
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import openpyxl

from build_karolczuk_al7075 import DATASET_HEADERS, SUMMARY_HEADERS

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "Experimental_Data" / "sources" / "Kluger2020" / "s355_tests.csv"
OUTPUT = ROOT / "Experimental_Data" / "28_S355_Kluger.xlsx"
DOI = "10.3390/ma13071587"
AUTHORS = "Kluger K, Karolczuk A, Derda S."
YEAR = 2020
MATERIAL = "S355_Kluger"
E_MPA, SY_MPA, SU_MPA = 2.02e5, 355.0, 541.0  # Table 4
NU = 0.3  # not in the paper: declared repository value (flagged in PROVENANCE)
N_REF = 2e6  # reference life of the paper's fixed material parameters (Section 5)
# Table 5: log N = A - m log(sigma), R = -1 (sigma: amplitude)
TABLE5 = {"bending": (29.92, 9.48), "torsion": (44.78, 16.55)}


def table5_strength(series: str, n_cycles: float = N_REF) -> float:
    """Table 5 regression solved for the stress amplitude at ``n_cycles``."""
    a, m = TABLE5[series]
    return 10.0 ** ((a - math.log10(n_cycles)) / m)


def read_transcription(path: Path = SOURCE) -> list[dict]:
    """Rows of the deposit copy, with the stresses as floats."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    keys = ("sigma_m_MPa", "tau_m_MPa", "sigma_a_MPa", "tau_a_MPa", "N_cycles", "R")
    return [{**r, **{k: float(r[k]) for k in keys}} for r in rows]


def build(source: Path = SOURCE, output: Path = OUTPUT) -> dict:
    rows = read_transcription(source)
    tests = [r for r in rows if r["imported"] == "yes"]
    sigm1 = round(table5_strength("bending"), 1)
    taum1 = round(table5_strength("torsion"), 1)

    out = openpyxl.Workbook()
    summary = out.active
    summary.title = "Summary"
    summary.append(SUMMARY_HEADERS)
    values = [E_MPA, NU, SU_MPA, SY_MPA, sigm1, taum1]
    summary.append([f"doi:{DOI}", AUTHORS, YEAR, MATERIAL, *values, N_REF, -1, "plane bending"])
    summary.append([None] * 3 + ["Average", *values, N_REF, -1, "plane bending"])
    ds = out.create_sheet("Dataset")
    ds.append(DATASET_HEADERS)
    count: dict[str, int] = {}
    for t in tests:
        if t["karolczuk2020_no"]:
            name = f"K2020_No{t['karolczuk2020_no']}"
        else:
            key = f"{t['series'].replace(' ', '').replace('.', 'p').upper()}_R{t['R']:g}"
            count[key] = count.get(key, 0) + 1
            name = f"{key}_{count[key]}"
        bending = t["sigma_a_MPa"] != 0.0 or t["sigma_m_MPa"] != 0.0
        shear = t["tau_a_MPa"] != 0.0 or t["tau_m_MPa"] != 0.0
        runout = t["runout"] == "yes"
        ds.append([
            AUTHORS, YEAR, f"doi:{DOI}", name, t["N_cycles"], "Yes" if runout else "No",
            "stiffness decrease", "cylindrical", "No", float(t["d_mm"]) if t["d_mm"] else "Null",
            "Null", 0 if bending else "Null", 0 if shear else "Null",
            0, 0, t["sigma_m_MPa"], t["sigma_a_MPa"], "BENDING", t["tau_m_MPa"], t["tau_a_MPa"],
            "run-out" if runout else "failure",
        ])  # fmt: skip
    out.save(output)
    return dict(
        Sigm1=sigm1, Taum1=taum1, rows=len(tests), runouts=sum(t["runout"] == "yes" for t in tests)
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", nargs="?", type=Path, default=SOURCE)
    parser.add_argument("output", nargs="?", type=Path, default=OUTPUT)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    for k, v in build(args.source, args.output).items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()

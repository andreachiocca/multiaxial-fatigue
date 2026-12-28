"""Build the life workbook 29_S355_Dantas from Dantas et al. (2021).

Source: Dantas R, Correia J, Lesiuk G, Rozumek D, Zhu S-P, de Jesus A, Susmel L, Berto F.
Evaluation of multiaxial high-cycle fatigue criteria under proportional loading for S355 steel.
Eng Fail Anal 2021;120:105037, doi:10.1016/j.engfailanal.2020.105037. Tables 1, 3 and 8 are
transcribed in Experimental_Data/sources/Dantas2021/s355_table3.csv; this script turns that
transcription into the multifat workbook.

Scope (decision d167): S355 structural steel (University of Porto), smooth hourglass specimens
(minimum section 44.18 mm2), force and torque control at 10 Hz, 37 tests (13 run-outs at 5e6):

  - axial at R = 0.01 (13) and R = -1 (6), in-phase axial-torsion at tau_a/sigma_a = 1/2 with
    R = 0.01 (8) and R = -1 (8), and at tau_a/sigma_a = 1 with R = -1 (2); no torsion test;
  - Table 3 prints amplitudes and R; the means are derived, m = a (1 + R) / (1 - R), for the
    axial and the shear channel alike (the same R on both, in phase);
  - Summary: E, fy, fu of Table 1; nu = 0.3, not given by the paper (declared value, flagged).
    Sigm1 = 232 MPa is the uniaxial R = -1 fatigue limit at 2e6 cycles of Table 8. Taum1 is left
    empty: the torsional limit of Table 8 (183 MPa) comes from Rozumek & Pawliczek (2004), another
    S355 batch tested at Opole, so it is not a property of these specimens (d101, d158).

Usage: uv run python tools/build_dantas_s355.py [transcription.csv] [output.xlsx]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import openpyxl

from build_karolczuk_al7075 import DATASET_HEADERS, SUMMARY_HEADERS

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "Experimental_Data" / "sources" / "Dantas2021" / "s355_table3.csv"
OUTPUT = ROOT / "Experimental_Data" / "29_S355_Dantas.xlsx"
DOI = "10.1016/j.engfailanal.2020.105037"
AUTHORS = "Dantas R, Correia J, Lesiuk G, Rozumek D, Zhu S-P, de Jesus A, Susmel L, Berto F."
YEAR = 2021
MATERIAL = "S355_Dantas"
E_MPA, SY_MPA, SU_MPA = 211600.0, 367.0, 579.0  # Table 1
NU = 0.3  # not in the paper: declared repository value (flagged in PROVENANCE)
SIGM1 = 232.0  # Table 8: uniaxial R = -1, 2e6 cycles
N_REF = 2e6


def read_transcription(path: Path = SOURCE) -> list[dict]:
    """Table 3 rows, with the means derived from R."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    tests = []
    for r in rows:
        R, sa, ta = float(r["R"]), float(r["sigma_a_MPa"]), float(r["tau_a_MPa"])
        k = (1.0 + R) / (1.0 - R)
        tests.append(
            dict(
                loading=r["loading"], R=R, sa=sa, ta=ta, sm=sa * k, tm=ta * k,
                N=float(r["N_cycles"]), runout=r["runout"] == "yes",
            )  # fmt: skip
        )
    return tests


def build(source: Path = SOURCE, output: Path = OUTPUT) -> dict:
    tests = read_transcription(source)
    out = openpyxl.Workbook()
    summary = out.active
    summary.title = "Summary"
    summary.append(SUMMARY_HEADERS)
    values = [E_MPA, NU, SU_MPA, SY_MPA, SIGM1, "Null"]
    summary.append([f"doi:{DOI}", AUTHORS, YEAR, MATERIAL, *values, N_REF, -1, "axial"])
    summary.append([None] * 3 + ["Average", *values, N_REF, -1, "axial"])
    ds = out.create_sheet("Dataset")
    ds.append(DATASET_HEADERS)
    count: dict[str, int] = {}
    for t in tests:
        shear = t["ta"] != 0.0
        key = f"{'AT' if shear else 'A'}_R{t['R']:g}" + (
            f"_T{t['ta'] / t['sa']:.1f}" if shear else ""
        )
        count[key] = count.get(key, 0) + 1
        ds.append([
            AUTHORS, YEAR, f"doi:{DOI}", f"{key}_{count[key]}", t["N"], "Yes" if t["runout"] else "No",
            "Null", "cylindrical", "No", "Null",
            "Null", 0, 0 if shear else "Null",
            0, 0, t["sm"], t["sa"], "AXIAL", t["tm"], t["ta"],
            "run-out" if t["runout"] else "failure",
        ])  # fmt: skip
    out.save(output)
    return dict(Sigm1=SIGM1, rows=len(tests), runouts=sum(t["runout"] for t in tests))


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

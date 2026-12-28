"""Build the life workbook 30_18Ni300_LPBF_Karolczuk from Karolczuk et al. (2024, 2025).

Sources: Karolczuk A, et al. Key role of surface defects in the multiaxial fatigue life of
additively manufactured unmachined 18Ni300 maraging steel. Int J Fatigue 2024;184:108319,
doi:10.1016/j.ijfatigue.2024.108319 (open access, CC BY 4.0), and Karolczuk A, Kurek A. Machine
learning insight into the mean stress impact on fatigue life of additively manufactured 18Ni300
maraging steel under various multiaxial stress paths. Int J Fatigue 2025;198:109023,
doi:10.1016/j.ijfatigue.2025.109023. Their Mendeley Data deposits (doi:10.17632/jrz7jcfbr8.1 and
doi:10.17632/sfkgmjnf37.1, CC BY 4.0) are copied in
Experimental_Data/sources/Karolczuk2025/ms1_18ni300_tests.csv: the 2025 file holds every test of
the 2024 file (paths 1-6, same values) plus one torsion test and paths 7-22.

Scope (decision d167): EOS MS1 (18Ni300) maraging steel, laser powder bed fusion, aged at 490 C
for 6 h, unmachined thin-walled tubes (d = 4.98, D = 5.93 mm; cracks start at surface defects),
force/torque control, 2-50 Hz, life = separation into two pieces. 313 tests (9 run-outs) on 22
axial-torsion paths: fully reversed axial (27) and torsion (30), in phase and at 90 deg with
tau_a/sigma_a = 0.99 and 0.49 (paths 3-6), and paths 7-22 with mean axial and/or shear stress
(R = 0 or -0.5 on the channel that carries a mean), in phase or at 90 deg.

  - nominal stresses of the deposit (F/A and M/W_s at the outer surface), copied at full
    precision; "hollow cylinder" geometry, outer diameter in the Diameter column;
  - Summary: Rm, Rp0.2 and E of Table 2 of the 2024 paper (measured on 0.5 mm thick tubular
    specimens of the same process, their ref. [29]); nu = 0.3, not given (declared value,
    flagged). Sigm1 and Taum1 are left empty: the papers print no fatigue limit from tests (the
    2024 paper estimates 468 +- 36 MPa for the axial limit from the Murakami parameter, a
    prediction), and a Basquin fit of paths 1-2 is not a fatigue limit here: the axial S-N data
    flatten at about 475 MPa from 4e4 to 1e6 cycles (surface defects), so a single power law
    gives 320 MPa at 1e6 and tau/sigma = 0.99.
  - Not in the homepage ranking (d167, d166): additive material is never pooled with base
    material; every crack starts at a surface defect.

Usage: uv run python tools/build_karolczuk_18ni300.py [transcription.csv] [output.xlsx]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import openpyxl

from build_karolczuk_al7075 import DATASET_HEADERS, SUMMARY_HEADERS

ROOT = Path(__file__).resolve().parents[1]

SOURCE = ROOT / "Experimental_Data" / "sources" / "Karolczuk2025" / "ms1_18ni300_tests.csv"
OUTPUT = ROOT / "Experimental_Data" / "30_18Ni300_LPBF_Karolczuk.xlsx"
DOI_2024 = "10.1016/j.ijfatigue.2024.108319"
DOI_2025 = "10.1016/j.ijfatigue.2025.109023"
AUTHORS = "Karolczuk A, et al."
AUTHORS_2025 = "Karolczuk A, Kurek A."
MATERIAL = "18Ni300_LPBF_Karolczuk"
E_MPA, SY_MPA, SU_MPA = 180000.0, 1928.0, 2004.0  # Table 2 of the 2024 paper
NU = 0.3  # not in the papers: declared repository value (flagged in PROVENANCE)
D_OUTER = 5.93  # mm


def read_transcription(path: Path = SOURCE) -> list[dict]:
    """Rows of the deposit copy, with numbers as floats."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    keys = ("phase_deg", "sigma_a_MPa", "sigma_m_MPa", "tau_a_MPa", "tau_m_MPa", "N_cycles")
    return [{**r, "path": int(r["path"]), **{k: float(r[k]) for k in keys}} for r in rows]


def build(source: Path = SOURCE, output: Path = OUTPUT) -> dict:
    tests = read_transcription(source)

    out = openpyxl.Workbook()
    summary = out.active
    summary.title = "Summary"
    summary.append(SUMMARY_HEADERS)
    values = [E_MPA, NU, SU_MPA, SY_MPA, "Null", "Null"]
    summary.append([f"doi:{DOI_2024}", AUTHORS, 2024, MATERIAL, *values, "Null", -1, "axial"])
    summary.append([None] * 3 + ["Average", *values, "Null", -1, "axial"])
    ds = out.create_sheet("Dataset")
    ds.append(DATASET_HEADERS)
    for t in tests:
        axial = t["sigma_a_MPa"] != 0.0 or t["sigma_m_MPa"] != 0.0
        shear = t["tau_a_MPa"] != 0.0 or t["tau_m_MPa"] != 0.0
        runout = t["runout"] == "yes"
        in_2024 = t["path"] <= 6 and bool(t["specimen_2024"])
        authors, year, doi = (
            (AUTHORS, 2024, DOI_2024) if in_2024 else (AUTHORS_2025, 2025, DOI_2025)
        )
        ds.append([
            authors, year, f"doi:{doi}", f"PATH{t['path']}_{t['label']}", t["N_cycles"],
            "Yes" if runout else "No", "complete rupture", "hollow cylinder", "No", D_OUTER,
            "Null", 0 if axial else "Null", t["phase_deg"] if shear else "Null",
            0, 0, t["sigma_m_MPa"], t["sigma_a_MPa"], "AXIAL", t["tau_m_MPa"], t["tau_a_MPa"],
            "run-out" if runout else "failure",
        ])  # fmt: skip
    out.save(output)
    return dict(rows=len(tests), runouts=sum(t["runout"] == "yes" for t in tests))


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

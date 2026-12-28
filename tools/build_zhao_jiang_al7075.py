"""Build the three 7075-T651 workbooks of Zhao & Jiang (2008), one per material batch.

Source: Zhao T, Jiang Y. Fatigue of 7075-T651 aluminum alloy. Int J Fatigue 2008;30:834-849,
doi:10.1016/j.ijfatigue.2007.07.005 (paywalled: the PDF is not in the repository; its SHA-256 is
in the header of the transcription). Tables 2-5 (pp. 838-840) are transcribed row by row in
Experimental_Data/sources/ZhaoJiang2008/al7075_t651_tables2_5.csv; this script turns that
transcription into the multifat workbooks. The text layer prints the minus sign as a control
character; every sign was read from it and checked on the page images.

Batches (Section 2.1, pp. 835-836): "the cold-rolled materials were acquired commercially in
different stocks", and Fig. 2 shows "the three batches". One batch, one workbook:

  - 40_Al7075_T651_ZhaoJiang_plate: dog-bone plate specimens (4.8 mm thick) cut at 0 and 90 deg
    to the rolling direction of one large plate (labels 0-xx and 90-xx): Table 2b-c (fully
    reversed, mostly strain-controlled, and tensile mean stresses up to R = 0.72) and Table 3a
    (compressive mean stresses, down to compression-compression);
  - 41_Al7075_T651_ZhaoJiang_bar: solid cylindrical specimens from a 25.4 mm bar (TorSxx),
    Table 2a, fully reversed strain-controlled;
  - 42_Al7075_T651_ZhaoJiang_tube: thin-walled tubes from a 38 mm bar (Tuxx): Table 4 (torsion,
    torsion with a static axial stress) and Table 5 paths c (proportional) and d (circular, 90 deg).

Stresses are the amplitudes and means measured at about half the life (p. 837), including the
small stable means of the strain-controlled tests, as printed (precedent: Gates & Fatemi, d143).
Many lives are low-cycle; they are kept and the classification and evaluation handle the scope.
Lives: uniaxial specimens to complete failure; tubes at a 10 % drop of the stress amplitude or a
visible crack (recorded as "stiffness decrease").

Not imported (listed in the transcription, column ``imported`` empty): the 11 two-step tests of
Table 3b (compression-compression, then R = 0 at 100 MPa on the same specimen: not one load
history) and the 6 tests of Table 5 paths e and f (torsion at 2 and 4 times the axial frequency:
not one harmonic). Re-tested specimens (_2, a second step on the run-out _1 of the same specimen)
are imported with the authors' labels, which flag them. Table 2 prints 0-55 twice; the two tests
are named 0-55_left and 0-55_right after their column.

Summary: Table 1 (E 71.7 GPa, nu 0.306, sigma_0.2 501, Su 561 MPa) for every batch: the paper does
not say on which batch the monotonic tests were run. Sigm1 and Taum1 are empty: the paper gives no
fatigue limit and no stress-life constants (its Eq. 2 is a strain-life fit).

Usage: uv run python tools/build_zhao_jiang_al7075.py [--check] [--source CSV] [--outdir DIR]
"""

from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from pathlib import Path

import openpyxl

from build_karolczuk_al7075 import DATASET_HEADERS, SUMMARY_HEADERS

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "Experimental_Data"
SOURCE = DATA / "sources" / "ZhaoJiang2008" / "al7075_t651_tables2_5.csv"
DOI = "10.1016/j.ijfatigue.2007.07.005"
AUTHORS = "Zhao T, Jiang Y."
YEAR = 2008
E_MPA, NU, SY_MPA, SU_MPA = 71700.0, 0.306, 501.0, 561.0  # Table 1, p. 837
WORKBOOKS = {  # transcription 'imported' value: (file name, geometry, failure type)
    "plate": ("40_Al7075_T651_ZhaoJiang_plate.xlsx", "flat", "complete rupture"),
    "bar": ("41_Al7075_T651_ZhaoJiang_bar.xlsx", "cylindrical", "complete rupture"),
    "tube": ("42_Al7075_T651_ZhaoJiang_tube.xlsx", "hollow cylinder", "stiffness decrease"),
}
PHASE_TORSION = {"a": 0.0, "b": 0.0, "c": 0.0, "d": 90.0}  # Fig. 4 paths of the tubes


def material_of(batch: str) -> str:
    """Material ID of a workbook (file name without the ordering prefix and extension)."""
    return WORKBOOKS[batch][0].split("_", 1)[1].removesuffix(".xlsx")


def read_transcription(path: Path = SOURCE) -> list[dict]:
    """Every transcribed row, with the stresses and the life as floats."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    for r in rows:
        for key in ("sigma_a", "sigma_m", "tau_a", "tau_m", "N"):
            r[key] = float(r[key])
        r["runout"] = r["runout"] == "yes"
    return rows


def specimen_name(row: dict) -> str:
    """The authors' label; the two rows Table 2 prints as 0-55 get their column."""
    if row["spec"] == "0-55":
        return "0-55_left" if row["N"] == 7 else "0-55_right"
    return row["spec"]


def build(source: Path = SOURCE, outdir: Path = DATA) -> dict:
    rows = read_transcription(source)
    info = {}
    for batch, (filename, geometry, failure) in WORKBOOKS.items():
        tests = [r for r in rows if r["imported"] == batch]
        material = material_of(batch)
        out = openpyxl.Workbook()
        summary = out.active
        summary.title = "Summary"
        summary.append(SUMMARY_HEADERS)
        values = [E_MPA, NU, SU_MPA, SY_MPA, "Null", "Null"]
        summary.append([f"doi:{DOI}", AUTHORS, YEAR, material, *values, "Null", -1, "axial"])
        summary.append([None] * 3 + ["Average", *values, "Null", -1, "axial"])
        ds = out.create_sheet("Dataset")
        ds.append(DATASET_HEADERS)
        for t in tests:
            axial = t["sigma_a"] != 0.0 or t["sigma_m"] != 0.0
            shear = t["tau_a"] != 0.0 or t["tau_m"] != 0.0
            phase_t = PHASE_TORSION.get(t["path"], 0.0)
            ds.append([
                AUTHORS, YEAR, f"doi:{DOI}", specimen_name(t), t["N"], "Yes" if t["runout"] else "No",
                failure, geometry, "No", "Null",
                "Null", 0 if axial else "Null", phase_t if shear else "Null",
                0, 0, t["sigma_m"], t["sigma_a"], "AXIAL", t["tau_m"], t["tau_a"],
                "run-out" if t["runout"] else "failure",
            ])  # fmt: skip
        out.save(outdir / filename)
        info[material] = dict(rows=len(tests), runouts=sum(t["runout"] for t in tests))
    info["not imported"] = sum(not r["imported"] for r in rows)
    return info


def _rows(path: Path, sheet: str) -> list[tuple]:
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        return [tuple(r) for r in wb[sheet].iter_rows(values_only=True)]
    finally:
        wb.close()


def check(source: Path = SOURCE, outdir: Path = DATA) -> list[str]:
    """Workbooks in ``outdir`` whose Summary or Dataset differs from a fresh build."""
    with tempfile.TemporaryDirectory() as tmp:
        build(source, Path(tmp))
        return [
            filename
            for filename, *_ in WORKBOOKS.values()
            for sheet in ("Summary", "Dataset")
            if _rows(Path(tmp) / filename, sheet) != _rows(outdir / filename, sheet)
        ]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--outdir", type=Path, default=DATA)
    parser.add_argument(
        "--check", action="store_true", help="compare the workbooks in --outdir with a fresh build"
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.check:
        stale = check(args.source, args.outdir)
        print("up to date" if not stale else "differs from the build: " + ", ".join(stale))
        sys.exit(1 if stale else 0)
    for k, v in build(args.source, args.outdir).items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()

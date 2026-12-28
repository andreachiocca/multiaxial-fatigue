"""Build the Ti-6Al-4V life workbooks of Fatemi et al. (2017), one per material condition.

Source: Fatemi A, Molaei R, Sharifimehr S, Phan N, Shamsaei N. Multiaxial fatigue behavior of
wrought and additive manufactured Ti-6Al-4V including surface finish effect. Int J Fatigue
2017;100:347-366, doi:10.1016/j.ijfatigue.2017.03.044 (paywalled: the PDF is not in the
repository; its SHA-256 is in the header of the transcription). Tables 1-3 (pp. 353-355) are
transcribed in Experimental_Data/sources/Fatemi2017/ti6al4v_tables1_3.csv; this script turns that
transcription into the multifat workbooks.

Scope: thin-walled tubes, fully reversed (R = -1) sinusoidal axial, torsion, in-phase and 90 deg
out-of-phase tests, strain-controlled when plastic and load-controlled otherwise (Section 2.3):

  - 43_Ti6Al4V_Fatemi (production route wrought): the 27 tests of Table 1 on tubes machined from
    pre-annealed grade 5 bars of 28.6 mm, polished inside and outside (Ra 0.12 um): axial 7 (one
    run-out), torsion 11, in-phase 5, 90 deg out-of-phase 4. A new batch, not the source of the
    Meneghetti or Berto workbooks;
  - the additively manufactured conditions of Table 2 (L-PBF as-built, 24 tests; L-PBF machined,
    20 tests) are separate workbooks of the additive route, never pooled with the wrought one
    (d165, d166); they are built only when listed in ``WORKBOOKS``.

Dataset: sigma_a and the outer-surface tau_a (the stress the paper uses for the fatigue analysis),
midlife values of the strain-controlled tests. The paper prints lives in REVERSALS (2N_f); the
workbook holds cycles, N_f = 2N_f / 2 (every printed value is even). Life: 10 % change of the load
or displacement amplitude for wrought tubes, 1-5 % for AM tubes ("stiffness decrease").

Summary: E, Sy, Su and the strain-life constants (on reversals 2N_f) of Table 3; nu = 0.29 as
measured (Section 3). Sigm1 and Taum1 are the authors' Basquin strengths at 1e6 cycles,
sigma_f' (2N)^b and tau_f' (2N)^b0 with the Table 3 constants (repository choice, as d142/d143 for
Gates & Fatemi 2017: the paper gives no fatigue limits); empty where the constants are not printed.

Usage: uv run python tools/build_fatemi_ti6al4v.py [--check] [--source CSV] [--outdir DIR]
"""

from __future__ import annotations

import argparse
import csv
import sys
import tempfile
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "Experimental_Data"
SOURCE = DATA / "sources" / "Fatemi2017" / "ti6al4v_tables1_3.csv"
DOI = "10.1016/j.ijfatigue.2017.03.044"
AUTHORS = "Fatemi A, Molaei R, Sharifimehr S, Phan N, Shamsaei N."
YEAR = 2017
N_REF = 1e6  # reference life of Sigm1 and Taum1 (d142, d143)
WORKBOOKS = {  # transcription condition: workbook file name
    "wrought": "43_Ti6Al4V_Fatemi.xlsx",
}
STRAIN_LIFE = (  # Summary column, transcription quantity (Table 3, reversals 2N_f)
    ("sigma_f (MPa)", "sigma_f_MPa"), ("b_fat (-)", "b_fat"),
    ("epsilon_f (-)", "epsilon_f"), ("c_fat (-)", "c_fat"),
    ("tau_f (MPa)", "tau_f_MPa"), ("b0 (-)", "b0"),
    ("gamma_f (-)", "gamma_f"), ("c0 (-)", "c0"),
)  # fmt: skip
PHASE = {"IP": 0.0, "90OP": 90.0}
NAME = {"Axial": "AXIAL", "Torsion": "TORSION", "IP": "IP", "90OP": "OP90"}

SUMMARY_HEADERS = [
    "Article DOI / Reference", "Authors", "Article year", "Material name",
    "Young's modulus (MPa)", "Poisson's ratio (-)", "Tensile strength (MPa)",
    "Yield strength (MPa)", "Tensile fatigue limit (MPa)", "Torsional fatigue limit (MPa)",
    "Number of Cycles (cycles)", "Stress ratio R", "Axial fatigue limit loading",
    *(column for column, _ in STRAIN_LIFE),
]  # fmt: skip
DATASET_HEADERS = [
    "Authors", "Article year", "Article DOI / Reference", "Specimen name",
    "Number of cycles to failure", "Run out (Yes/No)", "Failure type (complete rupture/stiffness decrease)",
    "Geometry type (flat/cylindrical/hollow cylinder)", "Notched", "Diameter (mm)",
    "Phase RADIAL load (°)", "Phase AXIAL load (°)", "Phase TORSIONAL load (°)",
    "Mean RADIAL stress  (MPa)", "Amplitute RADIAL stress  (MPa)",
    "Mean AXIAL stress  (MPa)", "Amplitute AXIAL stress  (MPa)", "derived from (AXIAL/BENDING) load",
    "Mean SHEAR stress  (MPa)", "Amplitute SHEAR stress  (MPa)",
    "Observation type (failure/run-out/fatigue limit)",
]  # fmt: skip


def material_of(condition: str) -> str:
    """Material ID of a workbook (file name without the ordering prefix and extension)."""
    return WORKBOOKS[condition].split("_", 1)[1].removesuffix(".xlsx")


def read_transcription(path: Path = SOURCE) -> tuple[dict[str, dict], list[dict]]:
    """Table 3 properties per condition and the tests of Tables 1-2 (life in cycles)."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    props: dict[str, dict] = {}
    for r in (r for r in rows if r["kind"] == "property"):
        props.setdefault(r["condition"], {})[r["quantity"]] = float(r["value"])
    tests = [
        dict(
            condition=r["condition"],
            loading=r["loading"],
            control=r["control"],
            sa=float(r["sigma_a"] or 0.0),
            ta=float(r["tau_a_surf"] or 0.0),
            reversals=int(r["reversals"]),
            N=int(r["reversals"]) / 2,
            runout=r["runout"] == "yes",
        )
        for r in rows
        if r["kind"] == "test"
    ]
    return props, tests


def basquin_strengths(props: dict[str, float], n_ref: float = N_REF) -> tuple:
    """Authors' Basquin strengths at ``n_ref`` cycles (None where Table 3 has no constants)."""
    sigma = tau = None
    if "sigma_f_MPa" in props:
        sigma = round(props["sigma_f_MPa"] * (2.0 * n_ref) ** props["b_fat"], 1)
    if "tau_f_MPa" in props:
        tau = round(props["tau_f_MPa"] * (2.0 * n_ref) ** props["b0"], 1)
    return sigma, tau


def young_modulus(props: dict[str, float]) -> float:
    """E of Table 3, or 2 G (1 + nu) from the printed G and nu where E is not printed."""
    return props["E_MPa"] if "E_MPa" in props else round(2.0 * props["G_MPa"] * (1 + props["nu"]))


def build(source: Path = SOURCE, outdir: Path = DATA) -> dict:
    props, tests = read_transcription(source)
    info = {}
    for condition, filename in WORKBOOKS.items():
        p = props[condition]
        material = material_of(condition)
        sigm1, taum1 = basquin_strengths(p)
        null = lambda v: "Null" if v is None else v  # noqa: E731
        values = [young_modulus(p), p["nu"], null(p.get("Su_MPa")), null(p.get("Sy_MPa"))]
        values += [null(sigm1), null(taum1), N_REF, -1, "push-pull"]
        values += [null(p.get(key)) for _, key in STRAIN_LIFE]
        out = openpyxl.Workbook()
        summary = out.active
        summary.title = "Summary"
        summary.append(SUMMARY_HEADERS)
        summary.append([f"doi:{DOI}", AUTHORS, YEAR, material, *values])
        summary.append([None] * 3 + ["Average", *values])
        ds = out.create_sheet("Dataset")
        ds.append(DATASET_HEADERS)
        count: dict[str, int] = {}
        kept = [t for t in tests if t["condition"] == condition]
        for t in kept:
            count[t["loading"]] = count.get(t["loading"], 0) + 1
            name = f"{NAME[t['loading']]}_{count[t['loading']]}"
            axial, shear = t["sa"] != 0.0, t["ta"] != 0.0
            ds.append([
                AUTHORS, YEAR, f"doi:{DOI}", name, t["N"], "Yes" if t["runout"] else "No",
                "stiffness decrease", "hollow cylinder", "No", "Null",
                "Null", 0 if axial else "Null", PHASE.get(t["loading"], 0.0) if shear else "Null",
                0, 0, 0, t["sa"], "AXIAL", 0, t["ta"],
                "run-out" if t["runout"] else "failure",
            ])  # fmt: skip
        out.save(outdir / filename)
        info[material] = dict(
            Sigm1=sigm1, Taum1=taum1, rows=len(kept), runouts=sum(t["runout"] for t in kept)
        )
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
            for filename in WORKBOOKS.values()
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

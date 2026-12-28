"""Convert the notched FABEST curves (42CrMo4 +QT) into the notched dataset format.

Source: The FABEST database, version FAB_v20261014, Zenodo, doi:10.5281/zenodo.23359038, CC BY 4.0,
kept unchanged in Experimental_Data/sources/FABEST/ and checked against its SHA-256 before reading
(the same file and reading rules as ``tools/convert_fabest.py``: "finished" is a failure at "till
break", "interrupted" a run-out at "till END").

Curves (Master Index, sheet of each curve):
  - notched: FAB050 (transverse hole, axial, net section), FAB051/FAB052 (V-groove D20/d10, rho 0.5
    and 2, axial), FAB053 (hole, torsion, GROSS section), FAB054 (V-groove rho 0.5, torsion),
    FAB055/FAB056 (V-groove D12/d6, rho 0.375 and 1.2, axial); all R = -1, constant amplitude;
  - plain curves of the same production lots: FAB001 (hourglass d4) and FAB004 (dog-bone d8),
    May 2021 with FAB050-FAB052; FAB025-FAB029 (hourglass d8), November 2021 with FAB055-FAB056;
    FAB017 (thin-walled tube, torsion), February 2022 with FAB053-FAB054;
  - the other plain solid-bar batches turned at VSB and tested axially at R = -1 at CTU (the lab
    of the axial notched curves; one heat for the whole database): FAB014 (December 2020, v01),
    FAB035-FAB037 (July 2022, v03C) and FAB038 (August 2023, v03D). Ground (FAB002, FAB003),
    hollow (FAB005-FAB008, FAB016) and CNC-Invest (FAB081, FAB082) series are not included.

Usage: uv run python tools/convert_fabest_notched.py [--check]
"""

from __future__ import annotations

import argparse
import csv
import io
import sys
from pathlib import Path

import openpyxl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from convert_fabest import DOI, SHA256, SOURCE, curve_points, sha256  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "Experimental_Data" / "notched" / "42CrMo4_FABEST_notched"
REF = f"FABEST database FAB_v20261014, doi:{DOI} (CC BY 4.0), Experimental_Data/sources/FABEST"

#: curve -> (specimen type, lot); the plain curves are named after their drawing.
CURVES = {
    "FAB050": ("hole_d2_D12", "May 2021"),
    "FAB051": ("V_r0.5_D20", "May 2021"),
    "FAB052": ("V_r2_D20", "May 2021"),
    "FAB053": ("hole_d2_D12_tor", "February 2022"),
    "FAB054": ("V_r0.5_D20_tor", "February 2022"),
    "FAB055": ("V_r0.375_D12", "November 2021"),
    "FAB056": ("V_r1.2_D12", "November 2021"),
    "FAB001": ("plain_v01_d4", "May 2021"),
    "FAB004": ("plain_v04_d8", "May 2021"),
    "FAB025": ("plain_v03C_d8", "November 2021"),
    "FAB026": ("plain_v03C_d8", "November 2021"),
    "FAB027": ("plain_v03C_d8", "November 2021"),
    "FAB028": ("plain_v03C_d8", "November 2021"),
    "FAB029": ("plain_v03C_d8", "November 2021"),
    "FAB017": ("plain_v09B_tube", "February 2022"),
    # further CTU batches of VSB-turned solid plain bars, R = -1 (Master Index): same heat
    "FAB014": ("plain_v01_d4", "December 2020"),
    "FAB035": ("plain_v03C_d8", "July 2022"),
    "FAB036": ("plain_v03C_d8", "July 2022"),
    "FAB037": ("plain_v03C_d8", "July 2022"),
    "FAB038": ("plain_v03D_d8", "August 2023"),
}

TESTS = ["test_id", "specimen_type", "load", "R", "sigma_a", "tau_a", "sigma_b_a", "sigma_m",
         "tau_m", "sigma_b_m", "phase_deg", "frequency_Hz", "N_f", "runout", "runout_basis",
         "source", "note"]  # fmt: skip
GEOM = ["specimen_type", "description", "fe_case", "fe_case_axi", "notch_radius", "opening_angle",
        "kt_axial", "kt_torsion", "kt_basis", "nominal_section", "source", "status", "note"]  # fmt: skip
SUMM = ["quantity", "value", "unit", "source", "status"]
CURV = ["specimen_type", "load", "R", "k", "amplitude_A", "N_A", "T", "n_data", "source", "note"]

GEOMETRY = [
    dict(
        specimen_type="plain_v01_d4",
        description="unnotched hourglass bar d = 4 (drawing v01)",
        kt_axial=1.0,
        kt_basis="net",
        nominal_section="net",
        source="Master Index; FAB001 (May 2021), FAB014 (December 2020)",
    ),
    dict(
        specimen_type="plain_v04_d8",
        description="unnotched dog-bone bar d = 8 (drawing v04)",
        kt_axial=1.0,
        kt_basis="net",
        nominal_section="net",
        source="Master Index; FAB004",
    ),
    dict(
        specimen_type="plain_v03C_d8",
        description="unnotched hourglass bar d = 8 (drawing v03C)",
        kt_axial=1.0,
        kt_basis="net",
        nominal_section="net",
        source="Master Index; FAB025-FAB029 (November 2021), FAB035-FAB037 (July 2022)",
    ),
    dict(
        specimen_type="plain_v03D_d8",
        description="unnotched hourglass bar d = 8 (drawing v03D)",
        kt_axial=1.0,
        kt_basis="net",
        nominal_section="net",
        source="Master Index; FAB038",
    ),
    dict(
        specimen_type="plain_v09B_tube",
        description="unnotched hourglass tube 19.7/18 (v09B)",
        kt_torsion=1.0,
        kt_basis="net",
        nominal_section="net",
        source="Master Index; FAB017",
    ),
    dict(
        specimen_type="hole_d2_D12",
        description="transverse through hole d 2 in a d 12 bar, axial",
        fe_case="FAB050_H20",
        notch_radius=1.0,
        kt_basis="",
        nominal_section="net",
        source="Master Index; drawing 12_H20; SP_LOADS of FAB050",
        note="no published Kt (SP_KT_* empty); net section of a hole not defined by the source",
    ),
    dict(
        specimen_type="hole_d2_D12_tor",
        description="transverse hole d 2 in a d 12 bar, torsion",
        fe_case="FAB050_H20",
        notch_radius=1.0,
        kt_basis="",
        nominal_section="gross",
        source="Master Index; drawing H_2_12; SP_LOADS of FAB053",
        note="gross section; the FE case is the axial bar (straight, R50 transitions not modelled)",
    ),
    dict(
        specimen_type="V_r0.5_D20",
        description="V-groove D20/d10, 90 deg, rho 0.5, axial",
        fe_case="FAB051_V05",
        notch_radius=0.5,
        opening_angle=90,
        nominal_section="net",
        source="Master Index; drawing 10_V05",
        note="no published Kt",
    ),
    dict(
        specimen_type="V_r2_D20",
        description="V-groove D20/d10, 90 deg, rho 2, axial",
        fe_case="FAB052_V20",
        notch_radius=2.0,
        opening_angle=90,
        nominal_section="net",
        source="Master Index (SP_V3 = 2); drawing shows R0.5 only",
        status="published",
        note="radius from the database only",
    ),
    dict(
        specimen_type="V_r0.5_D20_tor",
        description="V-groove D20/d10, 90 deg, rho 0.5, torsion",
        fe_case="FAB051_V05",
        notch_radius=0.5,
        opening_angle=90,
        nominal_section="net",
        source="Master Index; drawing V_05_10",
        note="torsion bar with h7 grips; same notch",
    ),
    dict(
        specimen_type="V_r0.375_D12",
        description="V-groove D12/d6, 90 deg, rho 0.375, axial",
        fe_case="FAB055_V0375",
        notch_radius=0.375,
        opening_angle=90,
        nominal_section="net",
        source="Master Index (SP_V3 = 0.375)",
        note="0.375 mm by maintainer decision (2026-12-26); drawing 06_V03 prints R0.3",
    ),
    dict(
        specimen_type="V_r1.2_D12",
        description="V-groove D12/d6, 90 deg, rho 1.2, axial",
        fe_case="FAB056_V12",
        notch_radius=1.2,
        opening_angle=90,
        nominal_section="net",
        source="Master Index; drawing 06_V12",
    ),
]


def _value(rows, key):
    """Return the value next to ``key`` in the first column of a curve sheet."""
    for r in rows:
        if r and r[0] == key:
            return r[1]
    raise KeyError(key)


def _csv(header: list[str], cols: list[str], rows: list[dict]) -> str:
    buf = io.StringIO()
    for line in header:
        buf.write(f"# {line}\n")
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(cols)
    for r in rows:
        w.writerow(["" if r.get(c) is None else _fmt(r.get(c, "")) for c in cols])
    return buf.getvalue()


def _fmt(v):
    if isinstance(v, float) and v == int(v) and abs(v) < 1e15:
        return str(int(v))
    return str(v)


def build(source: Path = SOURCE) -> dict[str, str]:
    """Return the four CSV texts (file name -> content) of the dataset."""
    if sha256(source) != SHA256:
        raise ValueError(f"{source}: SHA-256 differs from FAB_v20261014 ({SHA256})")
    wb = openpyxl.load_workbook(source, read_only=True, data_only=True, keep_vba=False)
    tests, curves = [], []
    for curve, (st, lot) in CURVES.items():
        ws = wb[curve]
        rows = list(ws.iter_rows(values_only=True))
        section = _value(rows, "SP_LOADS")
        for p in curve_points(ws):
            tor = p["ta"] != 0.0
            tests.append(
                dict(
                    test_id=p["id"],
                    specimen_type=st,
                    load="torsion" if tor else "axial",
                    R=-1,
                    sigma_a=p["sa"],
                    tau_a=p["ta"],
                    sigma_b_a=0.0,
                    sigma_m=0.0,
                    tau_m=0.0,
                    sigma_b_m=0.0,
                    phase_deg=0.0,
                    frequency_Hz=p["freq"],
                    N_f=p["N"],
                    runout=int(p["runout"]),
                    runout_basis="interrupted (database)" if p["runout"] else "",
                    source=f"sheet {curve}",
                    note=f"lot {lot}; {section}",
                )
            )
        w, fl, nfl = (_value(rows, k) for k in ("SN_W", "SN_FL", "SN_NFL"))
        n = _value(rows, "SN_POINTN")
        curves.append(
            dict(
                specimen_type=st,
                load="torsion" if st.endswith(("_tor", "tube")) else "axial",
                R=-1,
                k=round(float(w), 6),
                amplitude_A=round(float(fl), 4),
                N_A=float(nfl),
                T="",
                n_data=n,
                source=f"sheet {curve} (SN_W, SN_FL, SN_NFL, SN_POINTN)",
                note=f"authors' Basquin fit of {curve}; points {_value(rows, 'SN_POINTS')}",
            )
        )
    tens = list(wb["Tensile test"].iter_rows(values_only=True))
    avg = next(r for r in tens if r and r[0] == "averaged")
    ReL, Rm, E, nu = avg[2], avg[3], avg[5], avg[6]
    tsrc = "sheet Tensile test, row averaged"
    summary = [
        dict(
            quantity="material", value="42CrMo4 +QT", unit="", source="MAT_NAME", status="published"
        ),
        dict(
            quantity="production_route",
            value="wrought",
            unit="",
            source="MAT_NAME: 42CrMo4 +QT, a quenched and tempered wrought steel (EN 10083-3)",
            status="derived",
        ),
        dict(quantity="reference", value=f"doi:{DOI}", unit="", source="", status="published"),
        dict(quantity="E", value=E, unit="MPa", source=tsrc, status="published"),
        dict(quantity="nu", value=nu, unit="-", source=tsrc, status="published"),
        dict(quantity="sigma_UTS", value=Rm, unit="MPa", source=tsrc, status="published"),
        dict(quantity="sigma_y", value=ReL, unit="MPa", source=f"{tsrc} (ReL)", status="published"),
    ]
    for g in GEOMETRY:
        g.setdefault("status", "published")
    head = [REF, "Generated by tools/convert_fabest_notched.py; do not edit by hand."]
    return {
        "tests.csv": _csv(
            head
            + [
                "One row per test point of each curve sheet (the <curve>_Rm static row skipped).",
                "Nominal amplitudes as reported (net section, FAB053 gross: note column), R = -1, no mean.",
                "Run-outs: 'interrupted' points (N = till END); failures: 'finished' (N = till break).",
            ],
            TESTS,
            tests,
        ),
        "summary.csv": _csv(head, SUMM, summary),
        "geometry.csv": _csv(
            head
            + [
                "No Kt is published (SP_KT_* rows empty); FE Kt in "
                "tools/fe_notched/kt_summary_2026-12-23.csv."
            ],
            GEOM,
            GEOMETRY,
        ),
        "curves.csv": _csv(
            head
            + [
                "Authors' Basquin fits: N_f = N_A (amplitude_A / amplitude)^k "
                "(SN_W = k, SN_FL at SN_NFL); fitted on the listed points."
            ],
            CURV,
            curves,
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed files differ")
    args = parser.parse_args()
    files = build()
    stale = []
    for name, text in files.items():
        path = OUT / name
        if args.check:
            if not path.is_file() or path.read_text(encoding="utf-8") != text:
                stale.append(name)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
    if stale:
        raise SystemExit(f"stale: {stale}; rerun tools/convert_fabest_notched.py")
    print(f"{'checked' if args.check else 'wrote'} {len(files)} files in {OUT}")


if __name__ == "__main__":
    main()

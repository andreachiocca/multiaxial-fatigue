"""Notched-specimen APDL package (tools/fe_notched): cases, generated macros and result conversion.

No ANSYS runs here: the tests check the case table, that the committed case macros and run_all.bat
are exactly the generated ones, and that a listing in the layout the macros write (NLIST + one
PRNSOL,S,COMP per unit load case, global Cartesian; 3D, or 2D axisymmetric with z = 0) converts to
an FE CSV of unit cases.
"""

import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "fe_notched"))

from build_package import (  # noqa: E402
    AXI_HSQ,
    AXI_SUNI,
    CASE_DIR,
    HERE,
    LEVELS,
    MACRO_DIR,
    case_macro,
    check_geometry,
    clean_results_bat,
    read_cases,
    run_all_bat,
)
from convert_results import UNIT_CASES, convert_job, headline, parse_kt  # noqa: E402

CASES = read_cases()


def test_every_case_is_geometrically_valid_and_sourced():
    assert len(CASES) == 30
    for row in CASES:
        assert check_geometry(row) == [], row["case"]
        assert row["source"].strip(), row["case"]


def test_committed_case_macros_and_bat_are_the_generated_ones():
    jobs = []
    for row in CASES:
        for level in LEVELS:
            job = f"{row['case']}_L{level}"
            jobs.append(job)
            assert (CASE_DIR / f"{job}.mac").read_text(encoding="utf-8") == case_macro(row, level)
    assert (HERE / "run_all.bat").read_bytes() == run_all_bat(jobs).encode("ascii")
    assert (HERE / "clean_results.bat").read_bytes() == clean_results_bat().encode("ascii")
    assert sorted(p.stem for p in CASE_DIR.glob("*.mac")) == sorted(jobs)


def test_macros_are_ascii():
    for p in [*MACRO_DIR.glob("*.mac"), *CASE_DIR.glob("*.mac")]:
        p.read_bytes().decode("ascii")


NLIST = """ LIST ALL SELECTED NODES.   DSYS=      0

    NODE        X             Y             Z           THXY     THYZ     THZX
        1   5.0000        0.0000        0.0000          0.00     0.00     0.00
        2   4.9000        0.1000        0.5000          0.00     0.00     0.00
"""


def _step(n: int, sy: float, syz: float) -> str:
    return f"""
  ***** POST1 NODAL STRESS LISTING *****

  LOAD STEP=     {n}  SUBSTEP=     1
   TIME=    {n:.4f}      LOAD CASE=   0

  THE FOLLOWING X,Y,Z VALUES ARE IN GLOBAL COORDINATES

    NODE     SX           SY           SZ           SXY          SYZ          SXZ
       1  0.10000       {sy:.5f}      0.20000       0.0000      {syz:.5f}      0.0000
       2  0.05000       {sy / 2:.5f}      0.10000       0.0000      {syz / 2:.5f}      0.0000

 MINIMUM VALUES
 NODE          2            2            2            1            2            1
 VALUE   0.05000      0.50000      0.10000       0.0000      0.10000       0.0000

 MAXIMUM VALUES
 NODE          1            1            1            1            1            1
 VALUE   0.10000      1.00000      0.20000       0.0000      0.20000       0.0000
"""


def test_listing_in_the_macro_layout_converts_to_unit_cases(tmp_path):
    job = tmp_path / "CASE_L1"
    job.mkdir()
    text = NLIST + _step(1, 4.9, 0.0) + _step(2, 0.0, 2.7) + _step(3, 4.1, 0.0)
    (job / "fe_result.txt").write_text(text, encoding="ascii")
    header = convert_job(job, tmp_path / "case.csv", material="CASE")
    assert (header.n_nodes, header.n_steps) == (2, 3)
    csv_text = (tmp_path / "case.csv").read_text(encoding="utf-8")
    assert "step_role: unit_case" in csv_text


def test_wide_format_listing_with_negative_e_numbers_converts(tmp_path):
    """With /FORMAT,9,G,16,7 the negative E-format values stay separated (MAPDL 2025 R2 run of
    GJS_C_SHARP_AX_L1 with the default width 13 fused them, e.g. -0.33748E-001-0.50019E-001)."""
    row = "      {n}  -0.3374800E-01  -0.5001900E-01  -0.1165300      0.3357000E-01   0.000000       0.000000"
    table = "\n".join(row.format(n=n) for n in (1, 2))
    text = NLIST
    for st in (1, 2, 3):
        text += _step(st, 1.0, 0.0).split("    NODE     SX")[0]
        text += (
            "    NODE     SX           SY           SZ           SXY          SYZ          SXZ\n"
        )
        text += table + "\n\n MINIMUM VALUES\n"
    job = tmp_path / "W_L1"
    job.mkdir()
    (job / "fe_result.txt").write_text(text, encoding="ascii")
    header = convert_job(job, tmp_path / "w.csv", material="W")
    assert (header.n_nodes, header.n_steps) == (2, 3)


def test_kt_result_parsing(tmp_path):
    path = tmp_path / "kt_result.txt"
    path.write_text(
        "# DG    20.0000 DN    14.0000\n"
        "KT_AXIAL_NET   SY      4.93210  S1      4.95000\n"
        "KT_TORSION_NET SYZ    -2.68000  TMAX      2.69000\n"
        "KT_BENDING_NET SY      4.10000  S1      4.12000\n",
        encoding="ascii",
    )
    kt = parse_kt(path)
    assert kt["KT_AXIAL_NET:SY"] == pytest.approx(4.9321)
    assert headline("notched_bar", kt) == (pytest.approx(4.9321), pytest.approx(2.68))


ELEM_LISTING = """
 PRINT ELEMENT TABLE ITEMS PER ELEMENT

   *****  POST1 ELEMENT TABLE LISTING *****

    STAT     CURRENT         CURRENT         CURRENT         CURRENT
    ELEM     EVOL            ECX             ECY             ECZ
       1   0.1250000E-01    7.000000       0.1000000       0.000000
       2   0.2500000E-01    6.900000      -0.1000000       0.1000000

 MINIMUM VALUES
 ELEM          1               2               2               1
 VALUE   0.1250000E-01    6.900000      -0.1000000       0.000000
ELEMENT STRESS STEP   1.
 PRINT ELEMENT TABLE ITEMS PER ELEMENT
    STAT     CURRENT    CURRENT    CURRENT    CURRENT    CURRENT    CURRENT
    ELEM     ESX        ESY        ESZ        ESXY       ESYZ       ESXZ
       1   0.1000000    4.800000   0.5000000  -0.2000000   0.000000   0.000000
       2   0.0500000    3.900000   0.4000000  -0.1000000   0.000000   0.000000

 MAXIMUM VALUES
 ELEM          1               1               1               2               1               1
 VALUE    0.1000000    4.800000   0.5000000  -0.1000000   0.000000   0.000000
"""


def test_element_table_converts(tmp_path):
    """The ETABLE listing gives one row per element and unit case; summary rows are skipped."""
    from convert_results import convert_elements

    src = tmp_path / "elem_result.txt"
    src.write_text(ELEM_LISTING, encoding="ascii")
    n_el, n_st = convert_elements(src, tmp_path / "e.csv")
    assert (n_el, n_st) == (2, 1)
    rows = [r for r in (tmp_path / "e.csv").read_text().splitlines() if not r.startswith("#")]
    assert rows[0].startswith("elem_id,volume,x,y,z,step,S_xx")
    assert rows[1].split(",")[:7] == ["1", "0.0125", "7.0", "0.1", "0.0", "1", "0.1"]


def test_element_table_refuses_ragged_rows(tmp_path):
    from convert_results import convert_elements

    src = tmp_path / "elem_result.txt"
    src.write_text(ELEM_LISTING.replace("6.900000      -0.1000000", "6.900000"), encoding="ascii")
    with pytest.raises(ValueError, match="ragged"):
        convert_elements(src, tmp_path / "e.csv")


# --- 2D axisymmetric macro (notched_bar_axi)

AXI_MACRO = MACRO_DIR / "notched_bar_axi.mac"
REFUSED = (
    "CYLINDRICAL",
    "SPHERICAL",
    "LOCAL COORDINATE",
    "TOP/BOTTOM",
    "ELEMENT NODAL",
    "ELEMENT=",
    "SECTION POINT",
    "RSYS",
)


def test_axisymmetric_cases_mirror_the_3d_round_bars():
    """Every GJS and En3B 2008 round bar has an _AXI twin with the same geometry and source."""
    by_name = {r["case"]: r for r in CASES}
    axi = [r for r in CASES if r["macro"] == "notched_bar_axi"]
    assert len(axi) == 9
    for row in axi:
        assert row["case"].endswith("_AXI")
        twin = by_name[row["case"][: -len("_AXI")]]
        assert twin["macro"] == "notched_bar"
        assert twin["case"].startswith(("GJS_", "EN3B08_"))
        for key in ("DG", "DN", "RHO", "OMEGA", "EMOD", "PNU", "kt_axial", "kt_torsion", "source"):
            assert row[key] == twin[key], (row["case"], key)
    assert UNIT_CASES["notched_bar_axi"] == ("axial FY", "torsion")


def test_axisymmetric_case_macro_sets_the_uniform_mesh():
    row = next(r for r in CASES if r["case"] == "GJS_C_SHARP_AX_AXI")
    for level in LEVELS:
        text = case_macro(row, level)
        assert f"SUNI = {AXI_SUNI / level:g}\n" in text
        assert f"HSQ = {AXI_HSQ:g}\n" in text
        assert text.rstrip().endswith("/INPUT,notched_bar_axi,mac\n/EXIT,NOSAVE")
    assert (AXI_SUNI, AXI_HSQ) == (0.02, 0.5)


def test_axisymmetric_macro_keeps_the_safeguards():
    """Lessons of the 3D runs: wide listing format, page size, /NOPR around SET, scalar-only
    *VWRITE, short format lines, no word the converter refuses, element-count guard."""
    text = AXI_MACRO.read_text(encoding="ascii")
    upper = text.upper()
    for word in REFUSED:
        assert word not in upper, word
    lines = text.splitlines()
    assert "/FORMAT,9,G,16,7,,240" in lines
    assert lines.index("/FORMAT,9,G,16,7,,240") < lines.index("/OUTPUT,fe_result,txt")
    assert lines.index("/PAGE,99999,240,99999,240") < lines.index("/OUTPUT,fe_result,txt")
    assert "KEYOPT,1,3,6" in lines and "ET,1,PLANE183" in lines
    assert "NELMAX = 300000" in lines
    for i, line in enumerate(lines):
        if line.strip().upper().startswith("*VWRITE"):
            assert "(" not in line, line  # array elements print whole columns
            assert lines[i + 1].startswith("("), line
            assert len(lines[i + 1]) < 80, lines[i + 1]
        if line.strip().upper().startswith("*IF"):
            # conditions on precomputed parameters or numbers only, never expressions
            assert re.fullmatch(r"\*IF,[A-Z0-9_.]+,[A-Z]{2},[A-Z0-9_.]+,THEN", line.strip()), line
    # SET inside the listing loops is wrapped in /NOPR ... /GOPR
    for i, line in enumerate(lines):
        if line.strip() == "PRNSOL,S,COMP":
            assert [x.strip() for x in lines[i - 3 : i]] == ["/NOPR", "SET,IS", "/GOPR"]


NLIST_AXI = """ LIST ALL SELECTED NODES.   DSYS=      0

    NODE        X             Y             Z           THXY     THYZ     THZX
        1   7.0000        0.0000        0.0000          0.00     0.00     0.00
        2   6.9900        0.0100        0.0000          0.00     0.00     0.00
        3   6.9800       -0.0100        0.0000          0.00     0.00     0.00
"""


def _axi_step(n: int, axial: float, torsion: float) -> str:
    rows = "\n".join(
        f"       {k}  {0.1 * axial:.7f}      {axial / k:.7f}      {0.3 * axial:.7f}"
        f"      {-0.01 * axial:.7f}      {-torsion / k:.7f}      {0.0:.7f}"
        for k in (1, 2, 3)
    )
    return f"""
 PRINT S    NODAL SOLUTION PER NODE

  ***** POST1 NODAL STRESS LISTING *****

  LOAD STEP=     {n}  SUBSTEP=     1
   TIME=    {n:.4f}      LOAD CASE=   0

  THE FOLLOWING X,Y,Z VALUES ARE IN GLOBAL COORDINATES

    NODE     SX           SY           SZ           SXY          SYZ          SXZ
{rows}

 MINIMUM VALUES
 NODE          3            3            3            1            1            1
 VALUE   0.1000000      1.6000000      0.3000000     -0.0100000     -2.5000000       0.000000
"""


def test_axisymmetric_listing_converts_to_two_unit_cases(tmp_path):
    """A 2D listing (z = 0 for every node; SYZ from torsion) converts like the 3D one."""
    job = tmp_path / "GJS_C_SHARP_AX_AXI_L1"
    job.mkdir()
    (job / "fe_result.txt").write_text(
        NLIST_AXI + _axi_step(1, 4.9, 0.0) + _axi_step(2, 0.0, 2.5), encoding="ascii"
    )
    header = convert_job(job, tmp_path / "axi.csv", material="GJS_C_SHARP_AX_AXI")
    assert (header.n_nodes, header.n_steps) == (3, len(UNIT_CASES["notched_bar_axi"]))
    import csv

    with open(tmp_path / "axi.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    assert {float(r["z"]) for r in rows} == {0.0}
    root = [r for r in rows if r["node_id"] == "1"]
    assert {int(r["step"]): float(r["S_yz"]) for r in root} == {1: 0.0, 2: -2.5}


def test_axisymmetric_kt_result_parsing(tmp_path):
    """Warnings and checks are comment lines; the factors parse as for the 3D macro."""
    path = tmp_path / "kt_result.txt"
    path.write_text(
        "# DG    20.0000 DN    14.0000 RHO     0.3000 OMEGA    60.00\n"
        "# LEVEL   1. SUNI   0.02000 HSQ   0.50000 SROOT   0.03750\n"
        "# MODEL 2D AXISYMMETRIC PLANE183 KEYOPT3 6 ELEMENTS     5321.\n"
        "# WARNING uniform square half-side reduced from   0.50000 to   0.40000\n"
        "KT_AXIAL_NET   SY      4.95120  S1      4.97000\n"
        "KT_TORSION_NET SYZ    -2.49000  TMAX      2.49500\n"
        "# CHECK FAR SY RATIO    1.00010 FAR SYZ RATIO    0.99990 both near 1\n"
        "# CHECK REACTION FY RATIO    1.00000 TORQUE RATIO    1.00000 both 1\n",
        encoding="ascii",
    )
    kt = parse_kt(path)
    assert set(kt) == {
        "KT_AXIAL_NET:SY",
        "KT_AXIAL_NET:S1",
        "KT_TORSION_NET:SYZ",
        "KT_TORSION_NET:TMAX",
    }
    assert headline("notched_bar_axi", kt) == (pytest.approx(4.9512), pytest.approx(2.49))

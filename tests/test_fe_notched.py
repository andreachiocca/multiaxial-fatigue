"""Notched-specimen APDL package (tools/fe_notched): cases, generated macros and result conversion.

No ANSYS runs here: the tests check the case table, that the committed case macros and run_all.bat
are exactly the generated ones, and that a listing in the layout the macros write (NLIST + one
PRNSOL,S,COMP per unit load case, 3D global Cartesian) converts to an FE CSV of unit cases.
"""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools" / "fe_notched"))

from build_package import (  # noqa: E402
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
from convert_results import convert_job, headline, parse_kt  # noqa: E402

CASES = read_cases()


def test_every_case_is_geometrically_valid_and_sourced():
    assert len(CASES) == 21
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


PATH_LISTING = """
 SET COMMAND GOT LOAD STEP=     1  SUBSTEP=     1  CUMULATIVE ITERATION=     1

 ***** PATH VARIABLE SUMMARY *****

         S               SX              SY              SZ              SXY             SYZ             SXZ
    0.000000       0.1152374E-001   3.780868        1.147717       0.2039251E-002 -0.1818989E-011   0.000000
   0.1250000E-001  0.2041690        3.372477        1.089021       0.4002974E-002 -0.3624126E-011   0.000000

 ***** PATH VARIABLE SUMMARY *****

         S               SX              SY              SZ              SXY             SYZ             SXZ
   0.2500000E-001  0.3396457        3.054373        1.038739       0.5941417E-002 -0.1117619E-011   0.000000

 ***** PATH VARIABLE SUMMARY *****

         S               S1              S3
    0.000000        3.780869       0.1152264E-001

 ***** PATH VARIABLE SUMMARY *****

         S               SX              SY              SZ              SXY             SYZ             SXZ
    0.000000       0.0             0.0             0.0             0.0            -2.039790        0.0
   0.1250000E-001  0.0             0.0             0.0             0.0            -1.915260        0.0

 ***** PATH VARIABLE SUMMARY *****

         S               S1              S3
    0.000000        2.039790      -2.039790
"""


def test_bisector_tensor_listing_groups_steps_by_component_tables(tmp_path):
    """Only the first SET is echoed: the step is the ordinal of the SX..SXZ group (paged)."""
    from extract_bisector_tensors import main, path_tensors

    src = tmp_path / "path_result.txt"
    src.write_text(PATH_LISTING, encoding="ascii")
    tables = path_tensors(src)
    assert sorted(tables) == [1, 2]
    assert [row[0] for row in tables[1]] == [0.0, 0.0125, 0.025]
    assert tables[1][0][2] == pytest.approx(3.780868)
    assert tables[2][1][5] == pytest.approx(-1.91526)
    main([str(tmp_path / "out.csv"), f"CASE={src}:1+2"])
    lines = (tmp_path / "out.csv").read_text().splitlines()
    assert any("sha256=" in line for line in lines if line.startswith("#"))
    assert sum(1 for line in lines if line.startswith("CASE,")) == 5

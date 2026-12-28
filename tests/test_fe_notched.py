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
    axi_half_side,
    axi_section_volume,
    axi_suni,
    build,
    CASE_DIR,
    HERE,
    LEVELS,
    MACRO_DIR,
    case_macro,
    check_geometry,
    clean_results_bat,
    new_jobs,
    read_cases,
    run_all_bat,
    run_new_bat,
)
from convert_results import (  # noqa: E402
    UNIT_CASES,
    check_messages,
    convert_job,
    headline,
    parse_checks,
    parse_kt,
)

CASES = read_cases()


def test_every_case_is_geometrically_valid_and_sourced():
    assert len(CASES) == 42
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
        text = p.read_bytes().decode("ascii")
        # MAPDL reads at most 640 characters per input line (long source and note comments)
        assert max(len(line) for line in text.splitlines()) < 640, p.name


NEW_3D_V7 = ("EN8_R150", "EN8_R300", "EN8_R600", "AM316L_R007", "AM316L_R200", "AM316L_R500")
NEW_CASES_V7 = (*NEW_3D_V7, *(c + "_AXI" for c in NEW_3D_V7))


def test_new_round_bars_of_faruq_2019_and_wang_2021():
    """Package v7: En8 U notches (Fig. 5a, D38/D18, R1.5/3/6) and AM 316L notches (Fig. 7, D12/D8,
    90 deg V R0.07, R2, R5), each with its _AXI twin; E and nu, published Kt only for En8."""
    by_name = {r["case"]: r for r in CASES}
    expected = {
        "EN8_R150": ("38", "18", "1.5", "0", "2.69", "1.34"),
        "EN8_R300": ("38", "18", "3", "0", "2.12", "1.24"),
        "EN8_R600": ("38", "18", "6", "0", "1.72", "1.2"),
        "AM316L_R007": ("12", "8", "0.07", "90", "", ""),
        "AM316L_R200": ("12", "8", "2", "0", "", ""),
        "AM316L_R500": ("12", "8", "5", "0", "", ""),
    }
    for case, geo in expected.items():
        for name, macro in ((case, "notched_bar"), (case + "_AXI", "notched_bar_axi")):
            row = by_name[name]
            keys = ("DG", "DN", "RHO", "OMEGA", "kt_axial", "kt_torsion")
            assert (row["macro"], *(row[k] for k in keys)) == (macro, *geo), name
            assert (row["EMOD"], row["PNU"]) == (
                ("210000", "0.3") if case.startswith("EN8") else ("190800", "0.3")
            )
            assert ("Fig.5a p.29" if case.startswith("EN8") else "Fig.7 p.38") in row["source"]
    # nu of En8 is not printed (assumed); E/(2G) - 1 with Fig. 5d-e gives 0.2995
    assert "nu assumed 0.3" in by_name["EN8_R150"]["note"]
    assert 210000 / (2 * 80800) - 1 == pytest.approx(0.3, abs=1e-3)


def test_run_new_bat_lists_only_the_new_jobs(tmp_path):
    jobs = new_jobs(CASES, list(NEW_CASES_V7))
    assert len(jobs) == 24 and all(j.startswith(("EN8_", "AM316L_")) for j in jobs)
    assert "EN8_R150_L1" in jobs and "AM316L_R007_AXI_L2" in jobs
    bat = run_new_bat(jobs)
    assert bat.count("\r\n") == 4 and bat.split("\r\n")[3] == (
        'call "%~dp0run_all.bat" ' + " ".join(jobs)
    )
    with pytest.raises(SystemExit, match="not in cases.csv"):
        new_jobs(CASES, ["NO_SUCH_CASE"])
    with pytest.raises(SystemExit, match="needs --zip"):
        build(None, ["EN8_R150"])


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
    """Every GJS, En3B 2008, En8 and AM 316L round bar has an _AXI twin (same geometry, source)."""
    by_name = {r["case"]: r for r in CASES}
    axi = [r for r in CASES if r["macro"] == "notched_bar_axi"]
    assert len(axi) == 15
    for row in axi:
        assert row["case"].endswith("_AXI")
        twin = by_name[row["case"][: -len("_AXI")]]
        assert twin["macro"] == "notched_bar"
        assert twin["case"].startswith(("GJS_", "EN3B08_", "EN8_", "AM316L_"))
        for key in ("DG", "DN", "RHO", "OMEGA", "EMOD", "PNU", "kt_axial", "kt_torsion", "source"):
            assert row[key] == twin[key], (row["case"], key)
    assert UNIT_CASES["notched_bar_axi"] == ("axial FY", "torsion")


def test_axisymmetric_case_macro_sets_the_uniform_mesh():
    row = next(r for r in CASES if r["case"] == "GJS_C_SHARP_AX_AXI")
    for level in LEVELS:
        text = case_macro(row, level)
        assert f"SUNI = {AXI_SUNI / level:g}\n" in text
        assert f"HSQ = {axi_half_side(row, level)[0]:g}\n" in text
        assert f"HSQNOM = {AXI_HSQ:g}\n" in text
        assert f"VREV = {axi_section_volume(row):.10g}\n" in text
        assert text.rstrip().endswith("/INPUT,notched_bar_axi,mac\n/EXIT,NOSAVE")
    assert (AXI_SUNI, AXI_HSQ) == (0.02, 0.5)


def _notch_clearance(row, h, s):
    """Independent check: sample the upper notch surface densely and measure the distance to the
    square corner (RN + h, h) and to the edges near it."""
    import numpy as np

    dg, dn, rho, om = (float(row[k]) for k in ("DG", "DN", "RHO", "OMEGA"))
    rn, rg, a = dn / 2, dg / 2, np.radians(om / 2)
    xc = rn + rho
    t = np.linspace(0, np.pi, 200001)
    pts = np.c_[xc - rho * np.cos(t), rho * np.sin(t)]
    p1 = np.array([xc - rho * np.sin(a), rho * np.cos(a)])
    if p1[0] < rg:
        pts = pts[t <= np.pi / 2 - a + 1e-12]
        if a > 0:
            u = np.linspace(0, (rg - p1[0]) / np.cos(a), 200001)
            pts = np.r_[pts, p1 + np.c_[u * np.cos(a), u * np.sin(a)]]
    pts = pts[pts[:, 0] <= rg]
    corner = np.array([rn + h, h])
    return np.hypot(*(pts - corner).T).min()


def test_axisymmetric_square_keeps_clear_of_the_flanks():
    """Every square is a whole number of elements, within the limits, and its corner keeps 2 SUNI
    from the notch surface. GJS_C at level 1 is raised to 0.52: at 0.5 its flank crosses the right
    edge 0.038 mm below the corner (independent review)."""
    for row in (r for r in CASES if r["macro"] == "notched_bar_axi"):
        for level in LEVELS:
            s = axi_suni(row, level)
            h, _ = axi_half_side(row, level)
            assert abs(h / s - round(h / s)) < 1e-9 and h >= AXI_HSQ - 1e-12, row["case"]
            assert _notch_clearance(row, h, s) >= 2 * s - 1e-6, (row["case"], level)
    gjs_c = next(r for r in CASES if r["case"] == "GJS_C_SHARP_AX_AXI")
    assert _notch_clearance(gjs_c, 0.5, 0.02) < 0.04
    assert axi_half_side(gjs_c, 1)[0] == pytest.approx(0.52)
    assert axi_half_side(gjs_c, 2)[0] == pytest.approx(0.5)


def test_axisymmetric_uniform_size_resolves_the_root_radius():
    """SUNI <= RHO/4 at level 1 (at least four elements across the root radius, eight at level 2);
    only the 0.07 mm root of AM316L_R007 needs a smaller size than 0.02 (0.01 and 0.005). The
    uniform square stays far below the element limit NELMAX of the macro."""
    for row in (r for r in CASES if r["macro"] == "notched_bar_axi"):
        rho = float(row["RHO"])
        s1, s2 = axi_suni(row, 1), axi_suni(row, 2)
        assert s2 == s1 / 2 and s1 <= rho / 4 + 1e-12, row["case"]
        expected = 0.01 if row["case"] == "AM316L_R007_AXI" else AXI_SUNI
        assert s1 == pytest.approx(expected), row["case"]
        h = axi_half_side(row, 2)[0]
        assert (2 * h / s2) ** 2 < 300000 / 4, row["case"]
    sharp = next(r for r in CASES if r["case"] == "AM316L_R007_AXI")
    assert "! SUNI reduced from 0.02 by build_package: SUNI <= RHO/4\nSUNI = 0.01\n" in case_macro(
        sharp, 1
    )
    assert "SUNI = 0.005\n" in case_macro(sharp, 2)
    # 90 deg flank parallel to the square diagonal: 0.0205 mm from the corner, above 2 SUNI = 0.02
    assert _notch_clearance(sharp, 0.5, 0.01) == pytest.approx(0.0205, abs=5e-4)


@pytest.mark.parametrize(
    "case",
    ["GJS_C_SHARP_AX_AXI", "GJS_I_90_AX_AXI", "EN3B08_R400_AXI", "EN8_R150_AXI", "AM316L_R200_AXI"],
)
def test_axisymmetric_section_volume_matches_a_grid_integration(case):
    """VREV (Simpson on the notch profile) against an independent midpoint integration of
    2 pi x over the meridional section with a point-in-notch test (circle or flank wedge)."""
    import numpy as np

    row = next(r for r in CASES if r["case"] == case)
    dg, dn, rho, om = (float(row[k]) for k in ("DG", "DN", "RHO", "OMEGA"))
    rn, rg, a = dn / 2, dg / 2, np.radians(om / 2)
    xc = rn + rho
    p1x, p1y = xc - rho * np.sin(a), rho * np.cos(a)
    n = 2000
    x = (np.arange(n) + 0.5) * (rg - rn) / n + rn
    ymax = 6.0
    y = (np.arange(2 * n) + 0.5) * ymax / (2 * n)
    X, Y = np.meshgrid(x, y)
    inside = (X - xc) ** 2 + Y**2 < rho**2
    if p1x < rg and a > 0:
        # wedge: beyond the tangent normal, below the flank line
        along = (X - p1x) * np.cos(a) + (Y - p1y) * np.sin(a)
        normal = -(X - p1x) * np.sin(a) + (Y - p1y) * np.cos(a)
        inside |= (Y <= p1y + (X - p1x) * np.tan(a)) & ((X >= xc) | ((along >= 0) & (normal <= 0)))
    elif p1x < rg:
        # U notch: parallel flanks at |y| = rho beyond the centre of the root circle
        inside |= (X >= xc) & (Y <= rho)
    cell = (rg - rn) / n * ymax / (2 * n)
    v_notch = 2 * (2 * np.pi * X * inside).sum() * cell
    v_bar = np.pi * rg**2 * 2 * 3 * dg
    assert axi_section_volume(row) == pytest.approx(v_bar - v_notch, abs=2e-3 * v_notch)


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
    # KEYOPT(3)=6 has UX, UY, ROTY (no UZ): torsion through coupled ROTY and the moment MY
    assert "CP,NEXT,ROTY,ALL" in lines and "F,NM,MY,TTOR" in lines
    assert "D,ALL,UX,0,,,,UY,ROTY" in lines and "D,ALL,UX,0" in lines
    assert not re.search(r"\bUZ\b|\bFZ\b|^CE,", text, re.M)
    assert "*GET,VSUM,SSUM,,ITEM,EVTOT" in lines and "CVOL = VSUM/VREV" in lines
    # mapped rectangles: exact divisions on the lines of the material-side rectangles
    assert "LESIZE,ALL,,,NW,,1" in lines and lines.count("LESIZE,ALL,,,NH,,1") == 2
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
    """Warnings are comments and checks are CHECK_ lines; the factors parse as for 3D."""
    path = tmp_path / "kt_result.txt"
    path.write_text(
        "# DG    20.0000 DN    14.0000 RHO     0.3000 OMEGA    60.00\n"
        "# LEVEL   1. SUNI   0.02000 HSQ   0.52000 SROOT   0.03750\n"
        "# MODEL 2D AXISYMMETRIC PLANE183 KEYOPT3 6 ELEMENTS     5321.\n"
        "# WARNING uniform square half-side   0.40000 below nominal   0.50000\n"
        "KT_AXIAL_NET   SY      4.95120  S1      4.97000\n"
        "KT_TORSION_NET SYZ    -2.49000  TMAX      2.49500\n"
        "CHECK_FAR_RATIO SY    1.00010  SYZ    0.99990\n"
        "CHECK_REACTION_RATIO FY    1.00000  MY    1.00000\n"
        "CHECK_VOLUME_RATIO VOLU    0.15916  SUM   0.594460E+04\n",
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
    checks = parse_checks(path)
    assert checks["CHECK_REACTION_RATIO:MY"] == 1.0
    assert checks["CHECK_VOLUME_RATIO:SUM"] == pytest.approx(5944.6)
    msgs = check_messages(checks)
    assert len(msgs) == 1 and "per radian" in msgs[0]
    assert check_messages({**checks, "CHECK_VOLUME_RATIO:VOLU": 1.0004}) == []
    assert "loads" in check_messages({**checks, "CHECK_FAR_RATIO:SYZ": 0.5})[0]


# --- Stored FE results of package v7 (ANSYS 2025 R2, run by the maintainer, 28 December 2026) ----
#
# tools/fe_notched/kt_summary_2026-12-28.csv (convert_results.py) and the extracts in
# tests/data/notch/{en8,am316l}_{bisector_tensors,sed_nodes,axi_elements}.csv. Software and
# FE-consistency checks (mesh levels, 3D against axisymmetric, files against each other); the
# comparison with the published factors of Faruq & Susmel 2019 is the only external check.

NOTCH = ROOT / "tests" / "data" / "notch"
KT_V7 = HERE / "kt_summary_2026-12-28.csv"
V7 = ("EN8_R150", "EN8_R300", "EN8_R600", "AM316L_R007", "AM316L_R200", "AM316L_R500")


def _csv_rows(path: Path) -> list[dict]:
    import csv

    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def _kt_v7() -> dict[str, dict]:
    return {r["case"]: r for r in _csv_rows(KT_V7)}


def _bisector(case: str) -> dict[int, list[tuple[float, float, float]]]:
    """``{step: [(r, S_yy, |S_yz|), ...]}`` of a v7 case (3D or _AXI, mesh level 2)."""
    name = "en8" if case.startswith("EN8") else "am316l"
    out: dict[int, list] = {}
    for r in _csv_rows(NOTCH / f"{name}_bisector_tensors.csv"):
        if r["case"] == case:
            out.setdefault(int(r["step"]), []).append(
                (float(r["r"]), float(r["S_yy"]), abs(float(r["S_yz"])))
            )
    return out


def _interp(points, r: float, k: int) -> float:
    import bisect

    xs = [p[0] for p in points]
    i = min(max(bisect.bisect_left(xs, r), 1), len(xs) - 1)
    a, b = points[i - 1], points[i]
    return a[k] + (r - a[0]) / (b[0] - a[0]) * (b[k] - a[k])


def test_v7_kt_summary_lists_every_case_at_both_levels():
    """Twelve cases (six 3D, six _AXI), both mesh levels, the published En8 factors of cases.csv,
    and a change from level 1 to 2 below 1 % everywhere (0.62 % at most, AM316L_R007 torsion)."""
    kt = _kt_v7()
    assert sorted(kt) == sorted([*V7, *(c + "_AXI" for c in V7)])
    by_name = {r["case"]: r for r in CASES}
    for case, r in kt.items():
        assert r["macro"] == by_name[case]["macro"]
        for load in ("axial", "torsion"):
            assert r[f"{load}_published"] == by_name[case][f"kt_{load}"], case
            l1, l2 = float(r[f"{load}_L1"]), float(r[f"{load}_L2"])
            assert abs(l2 / l1 - 1) < 0.01, (case, load)
            assert float(r[f"{load}_mesh_change_pct"]) == pytest.approx(
                100 * (l2 / l1 - 1), abs=0.01
            )


@pytest.mark.parametrize("case", V7)
@pytest.mark.parametrize("model", ["", "_AXI"])
def test_v7_stored_files_agree_with_the_kt_summary(case, model):
    """The bisector extract starts at the root with the factors of kt_result.txt (level 2): S_yy of
    step 1 and |S_yz| of step 2 at r = 0. For the 3D cases, the SED node at the tip (s = t = 0)
    carries the same S_yy."""
    kt = _kt_v7()[case + model]
    tensors = _bisector(case + model)
    assert tensors[1][0][0] == 0 and tensors[2][0][0] == 0
    assert tensors[1][0][1] == pytest.approx(float(kt["axial_L2"]), rel=1e-5)
    assert tensors[2][0][2] == pytest.approx(float(kt["torsion_L2"]), rel=1e-5)
    if not model:
        name = "en8" if case.startswith("EN8") else "am316l"
        tip = [
            r
            for r in _csv_rows(NOTCH / f"{name}_sed_nodes.csv")
            if r["case"] == case and r["step"] == "1" and float(r["s"]) == 0 and float(r["t"]) == 0
        ]
        assert len(tip) == 1 and float(tip[0]["S_yy"]) == pytest.approx(float(kt["axial_L2"]))


_R007_3D = pytest.mark.xfail(
    strict=True,
    reason="AM316L_R007 3D: 7.548/3.204 against 7.161/3.116 axisymmetric (+5.4 %, +2.8 %). The "
    "revolved 3D mesh refines only the root lines (397 -> 426 meridional elements from level 1 "
    "to 2) and its profile changes by 10 % at r = 0.05-0.1 mm between levels; the axisymmetric "
    "model (uniform 0.01/0.005 mm square) is converged. Use the _AXI fields for this notch.",
)


@pytest.mark.parametrize(
    "case",
    [
        "EN8_R150",
        "EN8_R300",
        "EN8_R600",
        pytest.param("AM316L_R007", marks=_R007_3D),
        "AM316L_R200",
        "AM316L_R500",
    ],
)
def test_v7_3d_and_axisymmetric_factors_agree(case):
    """3D (48 sectors, SOLID186) and 2D axisymmetric (PLANE183) net factors at level 2 within
    0.3 %, and their bisector profiles within 1.5 % over the fine path segment (r <= LP1 =
    min(max(10 RHO, 2), DN/4)); torsion beyond it, near the axis, is not compared."""
    kt = _kt_v7()
    for load in ("axial", "torsion"):
        a, b = float(kt[case][f"{load}_L2"]), float(kt[case + "_AXI"][f"{load}_L2"])
        assert abs(a / b - 1) < 0.003, (case, load, a, b)
    row = next(r for r in CASES if r["case"] == case)
    lp1 = min(max(10 * float(row["RHO"]), 2), float(row["DN"]) / 4)
    solid, axi = _bisector(case), _bisector(case + "_AXI")
    for step, k in ((1, 1), (2, 2)):
        assert [p[0] for p in solid[step]] == [p[0] for p in axi[step]]
        for p, q in zip(solid[step], axi[step]):
            if p[0] <= lp1 + 1e-9:
                assert abs(p[k] / q[k] - 1) < 0.015, (case, step, p[0])


_EN8_GAP = (
    "the FE factor is converged (levels within 0.2 %, 3D and axisymmetric within 0.1 %) and the "
    "Peterson U-groove curve fit (coefficients from a secondary transcription of Pilkey) gives "
    "{peterson}; the published value (analytical, "
    "Faruq & Susmel 2019 refs. 56-57) is not reproduced: open for the maintainer"
)


@pytest.mark.parametrize(
    "case, load",
    [
        ("EN8_R150", "axial"),
        ("EN8_R300", "axial"),
        pytest.param(
            "EN8_R600",
            "axial",
            marks=pytest.mark.xfail(
                strict=True,
                reason="FE 1.594 against 1.72 (-7.3 %); "
                + _EN8_GAP.format(peterson="1.53, and 1.53 for a flankless R6 groove D30/D18"),
            ),
        ),
        pytest.param(
            "EN8_R150",
            "torsion",
            marks=pytest.mark.xfail(
                strict=True,
                reason="FE 1.658 against 1.34 (+23.7 %); " + _EN8_GAP.format(peterson="1.60"),
            ),
        ),
        pytest.param(
            "EN8_R300",
            "torsion",
            marks=pytest.mark.xfail(
                strict=True,
                reason="FE 1.382 against 1.24 (+11.5 %); " + _EN8_GAP.format(peterson="1.36"),
            ),
        ),
        ("EN8_R600", "torsion"),
    ],
)
def test_v7_en8_factors_against_the_published_ones(case, load):
    """Net factors of Fig. 5a (Faruq & Susmel 2019), from analytical solutions: within 4 %."""
    for name in (case, case + "_AXI"):
        r = _kt_v7()[name]
        fe, pub = float(r[f"{load}_L2"]), float(r[f"{load}_published"])
        assert abs(fe / pub - 1) < 0.04, (name, load, fe, pub)


@pytest.mark.parametrize("case", [c + "_AXI" for c in V7])
def test_v7_axisymmetric_elements_follow_the_bisector(case):
    """Element-average stresses of the uniform square (level 1) next to the bisector (centroid at
    |y| = SUNI/2) match the level-2 bisector profile within 0.2 %, from 3 SUNI (0.1 mm for the
    0.07 mm root, where the path points are 0.02 mm apart) to the edge of the extract."""
    name = "en8" if case.startswith("EN8") else "am316l"
    row = next(r for r in CASES if r["case"] == case)
    s, x0 = axi_suni(row, 1), float(row["DN"]) / 2
    d_min = 0.1 if float(row["RHO"]) < 4 * AXI_SUNI else 3 * s
    profile = _bisector(case)
    rows = [
        r
        for r in _csv_rows(NOTCH / f"{name}_axi_elements.csv")
        if r["case"] == case and abs(abs(float(r["y"])) - s / 2) < 1e-6 and float(r["x"]) < x0
    ]
    assert len(rows) >= 40
    n = 0
    for r in rows:
        d = x0 - float(r["x"])
        if d < d_min:
            continue
        assert float(r["S_yy"]) == pytest.approx(_interp(profile[1], d, 1), rel=2e-3), d
        assert abs(float(r["T_yz"])) == pytest.approx(_interp(profile[2], d, 2), rel=2e-3), d
        assert float(r["area"]) == pytest.approx(s * s, rel=1e-3)  # mapped square elements
        n += 1
    assert n >= 20

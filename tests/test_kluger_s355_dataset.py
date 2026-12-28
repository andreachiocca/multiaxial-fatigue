"""S355_Kluger: life dataset from Kluger, Karolczuk & Derda (2020) (decision d167).

Source: Materials 13 (2020) 1587, doi:10.3390/ma13071587, and its Mendeley deposit
doi:10.17632/spcvbphfdn.2, copied in Experimental_Data/sources/Kluger2020/s355_tests.csv;
tools/build_kluger_s355.py documents the scope and builds the workbook. The fully reversed rows
are cross-checked with the deposit of Karolczuk & Kluger (2020), doi:10.17632/4tkphyg457.1, and
the R = 0 bending failures reproduce Table 5 of the paper (A = 53.31, m = 17.01).
"""

import sys
from pathlib import Path

import numpy as np
import openpyxl
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from build_kluger_s355 import SOURCE, build, read_transcription, table5_strength  # noqa: E402

from multifat.imp.experimental_data import (  # noqa: E402
    extract_pure_torsion,
    extract_uniaxial_tension,
    load_material_workbook,
)

WORKBOOK = ROOT / "Experimental_Data" / "28_S355_Kluger.xlsx"
ROWS = read_transcription()
TESTS = [r for r in ROWS if r["imported"] == "yes"]


def _rows(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return [tuple(r) for r in wb[sheet].iter_rows(values_only=True)]


def test_committed_workbook_is_the_build(tmp_path):
    info = build(SOURCE, tmp_path / "kluger.xlsx")
    for sheet in ("Summary", "Dataset"):
        assert _rows(tmp_path / "kluger.xlsx", sheet) == _rows(WORKBOOK, sheet)
    assert (info["Sigm1"], info["Taum1"], info["rows"], info["runouts"]) == (310.1, 211.4, 144, 5)


def test_counts_by_loading_and_ratio():
    """87 fully reversed tests (one unconfirmed torsion test left out) and Table A2 (58)."""
    assert len(ROWS) == 145
    counts: dict[tuple, list[int]] = {}
    for t in TESTS:
        c = counts.setdefault((t["series"], t["R"]), [0, 0])
        c[t["runout"] == "yes"] += 1
    assert counts == {
        ("bending", -1.0): [24, 2],
        ("torsion", -1.0): [25, 2],
        ("ratio 0.5", -1.0): [20, 0],
        ("ratio 1.0", -1.0): [12, 1],
        ("bending", -0.5): [8, 0],
        ("bending", 0.0): [11, 0],
        ("torsion", -0.5): [8, 0],
        ("ratio 0.5", -0.5): [10, 0],
        ("ratio 0.5", 0.0): [8, 0],
        ("ratio 1.0", -0.5): [6, 0],
        ("ratio 1.0", 0.0): [7, 0],
    }
    assert all(t["karolczuk2020_no"] for t in TESTS if t["R"] == -1.0)
    assert all(t["in_paper_table"] == "yes" for t in TESTS if t["R"] != -1.0)


def test_table5_zero_pulsating_bending():
    """Table 5: log N = A - m log(sigma_max) on the R = 0 bending failures, A 53.31, m 17.01."""
    pts = [
        (t["sigma_m_MPa"] + t["sigma_a_MPa"], t["N_cycles"])
        for t in TESTS
        if t["series"] == "bending" and t["R"] == 0.0 and t["runout"] == "no"
    ]
    slope, intercept = np.polyfit(np.log10([p[0] for p in pts]), np.log10([p[1] for p in pts]), 1)
    assert (round(intercept, 2), round(-slope, 2)) == (53.31, 17.01)


def test_summary_strengths_from_table5():
    """Sigm1, Taum1: Table 5 R = -1 regressions at the paper's reference life of 2e6 cycles."""
    assert table5_strength("bending") == pytest.approx(310.1, abs=0.05)
    assert table5_strength("torsion") == pytest.approx(211.4, abs=0.05)


def test_workbook_imports_with_both_design_sets():
    data = load_material_workbook(WORKBOOK)
    block = data["S355_Kluger"]
    assert (len(block["cases"]), len(block["runouts"])) == (139, 5)
    assert (block["material"]["E_MPa"], block["material"]["nu"]) == (202000.0, 0.3)
    assert len(extract_uniaxial_tension(data)["S355_Kluger"]["points"]) == 24
    assert len(extract_pure_torsion(data)["S355_Kluger"]["points"]) == 25

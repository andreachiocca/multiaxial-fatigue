"""S355_Dantas: life dataset from Dantas et al. (2021), Table 3 (decision d167).

Source: Eng Fail Anal 120 (2021) 105037, doi:10.1016/j.engfailanal.2020.105037, transcribed in
Experimental_Data/sources/Dantas2021/s355_table3.csv; tools/build_dantas_s355.py documents the
scope and builds the workbook. The means are derived from the printed R.
"""

import sys
from pathlib import Path

import openpyxl
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from build_dantas_s355 import SOURCE, build, read_transcription  # noqa: E402

from multifat.imp.experimental_data import (  # noqa: E402
    extract_pure_torsion,
    extract_uniaxial_tension,
    load_material_workbook,
)

WORKBOOK = ROOT / "Experimental_Data" / "29_S355_Dantas.xlsx"
TESTS = read_transcription()


def _rows(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return [tuple(r) for r in wb[sheet].iter_rows(values_only=True)]


def test_committed_workbook_is_the_build(tmp_path):
    info = build(SOURCE, tmp_path / "dantas.xlsx")
    for sheet in ("Summary", "Dataset"):
        assert _rows(tmp_path / "dantas.xlsx", sheet) == _rows(WORKBOOK, sheet)
    assert (info["Sigm1"], info["rows"], info["runouts"]) == (232.0, 37, 11)


def test_table3_counts():
    """Nineteen uniaxial and eighteen biaxial tests (Section 3), run-outs at 5e6 cycles."""
    counts: dict[tuple, list[int]] = {}
    for t in TESTS:
        key = (t["loading"], t["R"], round(t["ta"] / t["sa"], 1))
        c = counts.setdefault(key, [0, 0])
        c[t["runout"]] += 1
    assert counts == {
        ("Axial", 0.01, 0.0): [8, 5],
        ("Axial", -1.0, 0.0): [5, 1],
        ("Axial+Torsional", 0.01, 0.5): [5, 3],
        ("Axial+Torsional", -1.0, 0.5): [6, 2],
        ("Axial+Torsional", -1.0, 1.0): [2, 0],
    }
    assert all(t["N"] == 5e6 for t in TESTS if t["runout"])


def test_means_follow_the_stress_ratio():
    for t in TESTS:
        smax, smin = t["sm"] + t["sa"], t["sm"] - t["sa"]
        assert smin / smax == pytest.approx(t["R"], abs=1e-12)


def test_workbook_imports_without_a_torsion_limit():
    data = load_material_workbook(WORKBOOK)
    block = data["S355_Dantas"]
    assert (len(block["cases"]), len(block["runouts"])) == (26, 11)
    assert block["material"]["Tensile_fatigue_limit_MPa"] == 232.0
    assert block["material"]["Torsional_fatigue_limit_MPa"] is None
    assert len(extract_uniaxial_tension(data)["S355_Dantas"]["points"]) == 5
    assert (
        "S355_Dantas" not in extract_pure_torsion(data)
        or not extract_pure_torsion(data)["S355_Dantas"]["points"]
    )

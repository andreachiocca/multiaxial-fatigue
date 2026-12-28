"""18Ni300_LPBF_Karolczuk: life dataset from Karolczuk et al. (2024) and Karolczuk & Kurek (2025).

Sources: Int J Fatigue 184 (2024) 108319, doi:10.1016/j.ijfatigue.2024.108319, and 198 (2025)
109023, doi:10.1016/j.ijfatigue.2025.109023, with their Mendeley deposits, copied in
Experimental_Data/sources/Karolczuk2025/ms1_18ni300_tests.csv (decision d167). Spot values are
checked against Table A1 of the 2024 paper (stresses rounded to 1 MPa there).
"""

import sys
from collections import Counter
from pathlib import Path

import openpyxl
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from build_karolczuk_18ni300 import SOURCE, build, read_transcription  # noqa: E402

from multifat.imp.experimental_data import (  # noqa: E402
    extract_pure_torsion,
    extract_uniaxial_tension,
    load_material_workbook,
)

WORKBOOK = ROOT / "Experimental_Data" / "30_18Ni300_LPBF_Karolczuk.xlsx"
TESTS = read_transcription()


def _rows(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return [tuple(r) for r in wb[sheet].iter_rows(values_only=True)]


def test_committed_workbook_is_the_build(tmp_path):
    info = build(SOURCE, tmp_path / "ms1.xlsx")
    for sheet in ("Summary", "Dataset"):
        assert _rows(tmp_path / "ms1.xlsx", sheet) == _rows(WORKBOOK, sheet)
    assert (info["rows"], info["runouts"]) == (313, 9)


def test_paths_and_the_2024_subset():
    counts = Counter(t["path"] for t in TESTS)
    assert counts[1] == 27 and counts[2] == 30 and sum(counts.values()) == 313
    assert sorted(counts) == list(range(1, 23))
    old = [t for t in TESTS if t["path"] <= 6]
    assert sum(bool(t["specimen_2024"]) for t in old) == 117  # every 2024 test, one added
    assert len({(t["path"], t["label"]) for t in TESTS}) == 313


@pytest.mark.parametrize(
    "path, label, sa, ta, n",
    [
        (1, "1", 1478, 0, 489),
        (2, "1", 0, 875, 277),
        (3, "1", 792, 782, 428),
        (6, "13", 439, 217, 847077),
    ],
)
def test_table_a1_spot_values(path, label, sa, ta, n):
    (t,) = [t for t in TESTS if t["path"] == path and t["label"] == label]
    assert (round(t["sigma_a_MPa"]), round(t["tau_a_MPa"]), t["N_cycles"]) == (sa, ta, n)


def test_workbook_imports_without_fatigue_limits():
    data = load_material_workbook(WORKBOOK)
    block = data["18Ni300_LPBF_Karolczuk"]
    assert (len(block["cases"]), len(block["runouts"])) == (304, 9)
    assert block["material"]["E_MPa"] == 180000.0
    assert block["material"]["Tensile_fatigue_limit_MPa"] is None
    assert block["material"]["Torsional_fatigue_limit_MPa"] is None
    assert len(extract_uniaxial_tension(data)["18Ni300_LPBF_Karolczuk"]["points"]) == 27
    assert len(extract_pure_torsion(data)["18Ni300_LPBF_Karolczuk"]["points"]) == 30

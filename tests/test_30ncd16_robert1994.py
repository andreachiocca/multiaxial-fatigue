"""30NCD16 Dataset rows 17-28 against Robert, Fogue & Bahuaud (1994), Table 3 (decision d161).

The rows are not printed in Froustey & Lasserre (1989), the paper the workbook cites; Robert et al.
(1994, ASTM STP 1231, doi:10.1520/STP13959S) print them in Table 3, "Froustey-Lasserre's tests
(third group)", which is the maintainer's source for them (d161). Row 20 is cleared as a duplicate
of row 7 (d127); row 25 is corrected to sigma_11a = 405 MPa by the overlay (d161).
"""

import csv
from pathlib import Path

import pytest
from openpyxl import load_workbook

from multifat.imp.overlays import apply_overlay_to_workbook

ROOT = Path(__file__).resolve().parents[1]
WORKBOOK = ROOT / "Experimental_Data" / "4_30NCD16.xlsx"
TABLE = ROOT / "tests" / "data" / "papers" / "robert1994_table3.csv"

# workbook row -> Robert 1994 Table 3 row
ROWS = {17: 3, 18: 4, 19: 5, 21: 17, 22: 18, 23: 19, 24: 20, 25: 21, 26: 22, 27: 23, 28: 24}


@pytest.fixture(scope="module")
def dataset():
    wb = load_workbook(WORKBOOK, data_only=True)
    assert apply_overlay_to_workbook(wb, WORKBOOK) is not None
    ws = wb["Dataset"]
    header = [c.value for c in ws[1]]
    return lambda row, field: ws.cell(row, header.index(field) + 1).value


@pytest.fixture(scope="module")
def table():
    with TABLE.open(encoding="utf-8") as fh:
        rows = csv.DictReader(line for line in fh if not line.startswith("#"))
        return {int(r["row"]): r for r in rows}


@pytest.mark.parametrize("row", sorted(ROWS))
def test_row_matches_robert1994_table3(dataset, table, row):
    printed = table[ROWS[row]]
    assert dataset(row, "Amplitute AXIAL stress  (MPa)") == float(printed["sigma_11a"])
    assert dataset(row, "Mean AXIAL stress  (MPa)") == float(printed["sigma_11m"])
    assert dataset(row, "Amplitute SHEAR stress  (MPa)") == float(printed["sigma_12a"])
    assert dataset(row, "Mean SHEAR stress  (MPa)") == float(printed["sigma_12m"])
    if float(printed["sigma_11a"]) and float(printed["sigma_12a"]):
        assert dataset(row, "Phase TORSIONAL load (°)") == float(printed["delta_12"])


def test_row_20_stays_cleared(dataset):
    assert dataset(20, "Authors") is None  # d127: copy of row 7 (Table 3 row 7)

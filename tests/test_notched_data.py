"""Notched-specimen datasets (Experimental_Data/notched): reader, provenance, counts, spot values."""

from __future__ import annotations

import shutil
import sys
from collections import Counter
from pathlib import Path

import openpyxl
import pytest

from multifat.imp.notched import (
    NOTCHED_DIR,
    NotchedDataError,
    load_notched_dataset,
    notched_datasets,
)

ROOT = Path(__file__).resolve().parents[1]

COUNTS = {  # dataset -> {specimen type: (tests, run-outs)}
    "En3B_SusmelTaylor2008": {"sharp_r0.2": (35, 2), "intermediate_r1.25": (33, 5),
                              "blunt_r4": (33, 3)},
    "En3B_SusmelTaylor2007": {"V_notch": (27, 0), "U_notch": (15, 0), "hole_8": (16, 0),
                              "hole_3.5": (16, 0)},
    "GJS600_Pedranz2023": {"plain_a": (15, 3), "plain_b": (40, 6), "sharp_c": (12, 3), "sharp_d": (16, 4), "sharp_e": (33, 5), "blunt_f": (21, 5), "blunt_g": (23, 3), "blunt_h": (49, 7), "sharp90_i": (24, 4)},
    "AISI316L_Braun2024": {"V_notch": (22, 8), "U_notch": (20, 7)},
    "42CrMo4_FABEST_notched": {"hole_d2_D12": (13, 3), "V_r0.5_D20": (12, 2),
                               "V_r2_D20": (14, 4), "hole_d2_D12_tor": (9, 1),
                               "V_r0.5_D20_tor": (9, 1), "V_r0.375_D12": (11, 1),
                               "V_r1.2_D12": (14, 4), "plain_v01_d4": (24, 6),
                               "plain_v04_d8": (10, 1), "plain_v03C_d8": (85, 12),
                               "plain_v09B_tube": (9, 1), "plain_v03D_d8": (10, 0)},
}  # fmt: skip


def _load(name):
    return load_notched_dataset(NOTCHED_DIR / name)


def _test(ds, test_id):
    (t,) = [t for t in ds.tests if t.test_id == test_id]
    return t


def test_every_dataset_loads_with_the_expected_counts():
    assert notched_datasets() == sorted(COUNTS)
    for name, expected in COUNTS.items():
        ds = _load(name)
        got = Counter(t.specimen_type for t in ds.tests)
        ro = Counter(t.specimen_type for t in ds.tests if t.runout)
        assert {k: (got[k], ro[k]) for k in got} == expected, name
        assert any("doi:" in line for line in ds.header["tests"])
        assert all(t.source for t in ds.tests)


def test_the_importer_does_not_see_the_notched_folder():
    """The plain workbooks and their fingerprints are untouched (MANIFEST.json test)."""
    from multifat.imp.schema import workbook_files

    assert all(
        p.parent.name == "Experimental_Data" for p in workbook_files(ROOT / "Experimental_Data")
    )


def test_reader_reports_format_problems(tmp_path):
    src = NOTCHED_DIR / "AISI316L_Braun2024"
    bad = tmp_path / "bad"
    shutil.copytree(src, bad)
    text = (bad / "tests.csv").read_text(encoding="utf-8")
    first = next(line for line in text.splitlines() if line.startswith("V_notch_1,"))
    broken = first.replace(",140,0,0,140,", ",140,0,0,70,").replace(
        "V_notch_1,V_notch", "V_notch_1,X"
    )
    (bad / "tests.csv").write_text(text.replace(first, broken), encoding="utf-8")
    with pytest.raises(NotchedDataError) as err:
        load_notched_dataset(bad)
    assert "not in geometry.csv" in str(err.value)
    assert "sigma_m 70 disagrees with R" in str(err.value)


def test_susmel_taylor_2008_spot_values():
    """Tables 1-3 of Susmel & Taylor (2008), pp. 1058-1059, read on the PDF."""
    ds = _load("En3B_SusmelTaylor2008")
    t = _test(ds, "TSN1")
    assert (t.tau_a, t.sigma_a, t.N_f, t.runout) == (114.1, 0.0, 2_900_000, True)
    t = _test(ds, "r03_ofP_6")
    assert (t.sigma_a, t.tau_a, t.phase_deg, t.N_f) == (129.8, 77.9, -90.0, 1_646_841)
    t = _test(ds, "r125_ofP_23")  # the lambda = sqrt(3) row among the R = 0 rows
    assert (t.R, t.sigma_a, t.tau_a, t.sigma_m, t.tau_m, t.N_f) == (
        0,
        235,
        135.7,
        235,
        135.7,
        59243,
    )
    t = _test(ds, "r4_iP_12@90")  # printed code repeated from the in-phase block
    assert (t.N_f, t.runout, t.phase_deg) == (2_113_544, True, -90.0)
    assert ds.constant("E") == 208500 and ds.summary["nu"]["status"] == "assumed"


def test_braun_2024_spot_values():
    """Tables 5-6 p. 13 (wrought): ranges halved; the cells checked in PROVENANCE.md (d160)."""
    ds = _load("AISI316L_Braun2024")
    assert (_test(ds, "V_notch_5").sigma_a, _test(ds, "V_notch_5").N_f) == (108.5, 281_733)
    assert _test(ds, "V_notch_14").sigma_a == 104  # range 208
    assert (_test(ds, "V_notch_18").sigma_a, _test(ds, "V_notch_18").N_f) == (90, 2_700_129)
    assert (_test(ds, "U_notch_4").sigma_a, _test(ds, "U_notch_4").N_f) == (154, 129_814)
    assert _test(ds, "U_notch_17").N_f == 2_598_329 and _test(ds, "U_notch_17").runout
    assert all(t.R == 0 and t.sigma_m == t.sigma_a for t in ds.tests)


def test_pedranz_2023_spot_values():
    """Appendix A pp. 19-24, read on the PDF."""
    ds = _load("GJS600_Pedranz2023")
    t = _test(ds, "sharp_d_tor_R-1_5")
    assert (t.tau_a, t.N_f, t.runout) == (270, 5597, False)
    t = _test(ds, "blunt_h_mul_R-1_l1_p90_10")
    assert (t.sigma_a, t.tau_a, t.phase_deg, t.N_f) == (137.5, 137.5, 90, 239_743)
    t = _test(ds, "blunt_h_mul_R0.1_l2_p45_6")
    assert (t.sigma_a, t.tau_a, t.R, t.N_f) == (35, 70, 0.1, 2_762_930)
    assert t.sigma_m == pytest.approx(35 * 1.1 / 0.9, rel=1e-6)
    t = _test(ds, "plain_a_axi_R-1_3")
    assert (t.N_f, t.runout) == (5_000_012, True)
    stopped = [t for t in ds.tests if t.N_f in (2_000_000, 3_000_000)]
    assert len(stopped) == 15 and all(t.runout for t in stopped)  # maintainer decision
    assert all(t.N_f >= 5_000_000 or t in stopped for t in ds.tests if t.runout)


def test_pedranz_failures_agree_with_the_ecp_zenodo_failures():
    """The failures are exactly the Zenodo tests of Chiocca et al. (2025), series by series.

    Run-outs: terminated at 5e6 cycles (Benedetti et al. 2022, p. 4) or stopped at exactly 2e6 or
    3e6 cycles (maintainer decision, 26 December 2026).
    """
    import csv

    path = ROOT / "tests" / "data" / "papers" / "chiocca_2025_ecp_gjs_zenodo.csv"
    with open(path, encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(line for line in fh if not line.startswith("#"))]
    zen = Counter()
    for r in rows:
        if r["criterion"] == "FS":
            zen[r["dataset"]] += 0  # keep the key
            zen[(r["dataset"], float(f"{float(r['N_f']):.3g}"))] += 1
    series = {  # Zenodo dataset -> (specimen type, R, lambda, phase)
        "ASS_BLUNT_R-1": ("blunt_f", -1, None, 0), "ASS_BLUNT_R05": ("blunt_f", 0.5, None, 0),
        "ASS_SHARP_R-1": ("sharp_c", -1, None, 0), "ASS_SHARP_R01": ("sharp90_i", 0.1, None, 0),
        "TOR_BLUNT_R-1": ("blunt_g", -1, None, 0), "TOR_BLUNT_R01": ("blunt_g", 0.1, None, 0),
        "TOR_SHARP_R-1": ("sharp_d", -1, None, 0),
        "MULTI_BLUNT_PSI0_LAMB1_R-1": ("blunt_h", -1, 1, 0),
        "MULTI_BLUNT_PSI90_LAMB1_R-1": ("blunt_h", -1, 1, 90),
        "MULTI_BLUNT_PSI0_LAMB2_R-1": ("blunt_h", -1, 2, 0),
        "MULTI_BLUNT_PSI45_LAMB2_R-1": ("blunt_h", -1, 2, 45),
        "MULTI_BLUNT_PSI45_LAMB2_R01": ("blunt_h", 0.1, 2, 45),
        "MULTI_SHARP_PSI0_LAMB1_R-1": ("sharp_e", -1, 1, 0),
        "MULTI_SHARP_PSI90_LAMB1_R-1": ("sharp_e", -1, 1, 90),
    }  # fmt: skip
    ds = _load("GJS600_Pedranz2023")
    for name, (st, R, lam, phase) in series.items():
        mine = Counter(
            (name, float(f"{t.N_f:.3g}"))
            for t in ds.failures(st)
            if t.R == R
            and t.phase_deg == phase
            and (lam is None or (t.sigma_a > 0 and t.tau_a / t.sigma_a == lam))
            and (lam is not None or t.load != "axial+torsion")
        )
        theirs = Counter({k: v for k, v in zen.items() if isinstance(k, tuple) and k[0] == name})
        assert mine == theirs, name


@pytest.mark.parametrize(
    "workbook, dataset, doi",
    [
        ("10_En3B.xlsx", "En3B_SusmelTaylor2007", "2007.01122"),
        ("10_En3B.xlsx", "En3B_SusmelTaylor2008", "2008.01296"),
        ("11_GJS600.xlsx", "GJS600_Pedranz2023", "107824"),
    ],
)
def test_supplied_workbook_rows_are_in_the_dataset(workbook, dataset, doi):
    """Every notched row of the supplied (unmodified) workbook is a test of the dataset."""
    wb = openpyxl.load_workbook(
        ROOT / "Experimental_Data" / workbook, read_only=True, data_only=True
    )
    rows = list(wb["Dataset"].iter_rows(values_only=True))
    head = rows[0]
    i_n, i_sa, i_ta = (head.index(h) for h in ("Number of cycles to failure",
                       "Amplitute AXIAL stress  (MPa)", "Amplitute SHEAR stress  (MPa)"))  # fmt: skip
    ds = _load(dataset)
    mine = {(round(t.N_f), round(t.sigma_a, 3), round(t.tau_a, 3)) for t in ds.tests}
    theirs = [r for r in rows[1:] if r[0] and doi in str(r[2])]
    assert theirs
    for r in theirs:
        key = (round(r[i_n]), round(float(r[i_sa] or 0), 3), round(float(r[i_ta] or 0), 3))
        assert key in mine, (workbook, r[3], key)


def test_susmel_2007_files_are_gross_nominal_amplitudes():
    """The ECP files' load column over the stress is the gross section 25 x 6 mm (x 2/(1-R))."""
    ds = _load("En3B_SusmelTaylor2007")
    curves = {(c["specimen_type"], float(c["R"])): c for c in ds.curves}
    for (st, R), c in curves.items():
        if st == "plain":
            continue
        tests = [t for t in ds.failures(st) if t.R == R]
        # every digitised point lies within a factor 3 in life of its Table 2 curve
        for t in tests:
            N = float(c["N_A"]) * (float(c["amplitude_A"]) / t.sigma_a) ** float(c["k"])
            assert 1 / 3 < t.N_f / N < 3, (st, R, t.test_id)


def test_fabest_dataset_is_the_conversion_of_the_database():
    sys.path.insert(0, str(ROOT / "tools"))
    from convert_fabest_notched import OUT, build

    for name, text in build().items():
        assert (OUT / name).read_text(encoding="utf-8") == text, name
    ds = _load("42CrMo4_FABEST_notched")
    t = _test(ds, "FAB051_9")
    assert (t.sigma_a, t.N_f, t.runout) == (176.7, 100_000_000, True)
    assert ds.geometry["hole_d2_D12_tor"]["nominal_section"] == "gross"

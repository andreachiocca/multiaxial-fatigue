"""Notched-specimen datasets (Experimental_Data/notched): reader, provenance, counts, spot values."""

from __future__ import annotations

import shutil
import sys
from collections import Counter
from pathlib import Path

import openpyxl
import pytest

from multifat.imp.notched import (
    PRODUCTION_ROUTES,
    NOTCHED_DIR,
    MaterialMixError,
    NotchedDataError,
    load_notched_dataset,
    notched_datasets,
    require_one_route_family,
    require_one_material,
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
    "CSN411523_Nesladek2024": {"plain_hollow": (17, 2), "V_groove": (17, 2), "U_groove": (16, 1),
                               "fillet": (16, 2)},
    "Steels_Braun2022_weldlike": {
        "S235r015w0_HAZ": (15, 0), "S235r015w135_HAZ": (13, 0), "S355r015w135_BM": (15, 3),
        "S355r015w0_HAZ": (17, 2), "S355r015w135_HAZ": (16, 2), "S355r05w135_HAZ": (17, 2),
        "S355r015w135_WM": (15, 2), "S690r015w0_HAZ": (17, 3), "S690r015w135_HAZ": (17, 2),
        "S355r015w0_BM": (15, 0), "S690r10w160_BM": (21, 8), "S690r015w0_BM": (16, 2),
        "S690r10w160_WM": (10, 3), "S690r015w0_WM": (14, 2), "S380r005w15_BM": (13, 0),
        "S380r005w135_BM": (13, 1), "S380r050w15_BM": (12, 1), "S380r050w135_BM": (13, 1),
        "S355r005w135_HAZ": (12, 2), "S355r005w15_HAZ": (12, 1), "S355rinfwinf": (11, 3),
        "S960r050w15": (8, 1), "S960r005w15": (8, 1), "S960rinfwInf": (4, 1), "S960r050w135": (8, 0),
        "S960r005w135": (8, 0)},
    "En8_FaruqSusmel2019": {"sharp_r1.5": (12, 0), "intermediate_r3": (6, 0), "blunt_r6": (6, 0)},
    "AM316L_WangWangSusmel2021": {"plain": (35, 5), "sharp_r0.07": (40, 7),
                                  "intermediate_r2": (30, 3), "blunt_r5": (30, 7)},
    "GJS400_BertoLazzarinTovo2014": {"V_r0.095": (78, 7)},
    "C40_Atzori2006": {},  # curves only: the tests are plotted, not printed
    "C40_SusmelTaylor2012": {},  # CA curves only; the VA tests are in sources/, not evaluated
}  # fmt: skip
OPEN_DATASETS = (
    "CSN411523_Nesladek2024",
    "Steels_Braun2022_weldlike",
    "GJS400_BertoLazzarinTovo2014",
    "C40_Atzori2006",
    "C40_SusmelTaylor2012",
)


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


# FE cases of package v7 (tools/fe_notched), run on 28 December 2026, linked by En8 (wrought) and
# AM 316L (additive, calibrated on its own); both are evaluation groups since d174
FE_V7 = {
    "En8_FaruqSusmel2019": {"sharp_r1.5": "EN8_R150", "intermediate_r3": "EN8_R300",
                            "blunt_r6": "EN8_R600"},
    "AM316L_WangWangSusmel2021": {"plain": "", "sharp_r0.07": "AM316L_R007",
                                  "intermediate_r2": "AM316L_R200", "blunt_r5": "AM316L_R500"},
}  # fmt: skip


@pytest.mark.parametrize("name", OPEN_DATASETS)
def test_open_datasets_are_outside_the_notch_evaluation(name):
    """Data only for Nesladek and Braun (no FE case: geometry incomplete or unchecked), so the
    notch evaluation (explicit groups) uses neither."""
    sys.path.insert(0, str(ROOT / "examples"))
    from notched_evaluation import ECP_GROUPS, GROUPS, MWCM_GROUPS

    ds = _load(name)
    links = {k: (g["fe_case"], g["fe_case_axi"]) for k, g in ds.geometry.items()}
    assert all(v == ("", "") for v in links.values())
    assert "no FE model yet" in " ".join(ds.header["geometry"])
    assert name not in {g.dataset for g in (*GROUPS, *MWCM_GROUPS, *ECP_GROUPS)}
    assert all(t.source for t in ds.tests) and ds.summary["E"]["status"] in ("published", "assumed")


@pytest.mark.parametrize("name", sorted(FE_V7))
def test_v7_datasets_link_their_fe_cases_and_are_evaluation_groups(name):
    """En8 and AM 316L link the package-v7 FE cases (3D and _AXI) and enter the notch evaluation
    as groups of their own dataset (d174): every group of each method family names them once."""
    sys.path.insert(0, str(ROOT / "examples"))
    from notched_evaluation import ECP_GROUPS, GROUPS, MWCM_GROUPS

    ds = _load(name)
    links = {k: (g["fe_case"], g["fe_case_axi"]) for k, g in ds.geometry.items()}
    assert links == {k: (c, c + "_AXI" if c else "") for k, c in FE_V7[name].items()}
    assert "package v7" in " ".join(ds.header["geometry"])
    assert "not yet" not in " ".join(ds.header["geometry"])
    for family in (GROUPS, MWCM_GROUPS, ECP_GROUPS):
        assert [g.dataset for g in family].count(name) == 1
    assert all(t.source for t in ds.tests) and ds.summary["E"]["status"] in ("published", "assumed")


def test_nesladek_2024_spot_values():
    """FF2.xlsm (doi:10.17632/gsyctsgvpj.2), sheet csv, cross-checked on the FF20xx sheets."""
    ds = _load("CSN411523_Nesladek2024")
    t = _test(ds, "FF2030_13")
    assert (t.sigma_a, t.N_f, t.runout, t.R) == (243.9156, 10_000_000, True, -1)
    t = _test(ds, "FF2040_19_1")  # re-test of the run-out specimen 19
    assert (t.sigma_a, t.N_f, t.runout) == (338.59, 7652, False)
    t = _test(ds, "FF2062_8")
    assert (t.tau_a, t.sigma_a, t.N_f, t.runout) == (142.6, 0, 10_648_000, True)
    assert not any(t.runout for t in ds.tests if t.test_id.startswith("FF2052"))
    assert all(t.frequency_Hz == "25" and t.sigma_m == t.tau_m == 0 for t in ds.tests)
    assert ds.constant("sigma_UTS") == 555 and ds.summary["E"]["status"] == "assumed"
    assert all(g["notch_radius"] == "" for g in ds.geometry.values())  # not given: flagged


def test_braun_2022_spot_values():
    """Zenodo 6020696 xlsx: range halved; R = 0 for series 1-17, -1 for 18-29 (text p.7)."""
    ds = _load("Steels_Braun2022_weldlike")
    t = _test(ds, "13_13-4")
    assert (t.R, t.N_f, t.runout) == (0, 2_346_131, False)
    assert t.sigma_a == pytest.approx(176.35712317442818 / 2, abs=1e-4) and t.sigma_m == t.sigma_a
    t = _test(ds, "14_14-7-3")
    assert (t.N_f, t.runout) == (10_000_000, True)
    assert t.sigma_a == pytest.approx(485.1598173515982 / 2, abs=1e-4)
    t = _test(ds, "22_VK09_B8o")
    assert (t.R, t.sigma_a, t.sigma_m, t.N_f, t.runout) == (-1, 93.75, 0, 11_536_366, True)
    assert _test(ds, "16_16-7@2").N_f == 222_144  # specimen number repeated in the file
    assert all((t.R == 0) == (int(t.test_id.split("_")[0]) <= 17) for t in ds.tests)
    assert ds.geometry["S355r005w15_HAZ"]["kt_axial"] == "12.3"


def test_faruq_susmel_2019_net_stresses_from_the_printed_loads():
    """Tables 2-4 of the AAM: sigma_a = 4 F/(pi d_n^2), tau_a = 16 T/(pi d_n^3), d_n = 18 mm."""
    import math
    import re

    ds = _load("En8_FaruqSusmel2019")
    for t in ds.tests:
        loads = [float(x) for x in re.findall(r"[\d.]+(?= (?:kN|Nm))", t.note)]
        assert t.sigma_a == pytest.approx(4 * loads[0] * 1e3 / (math.pi * 18**2), abs=0.005)
        torque = loads[1] if len(loads) > 1 else 0.0
        assert t.tau_a == pytest.approx(16 * torque * 1e3 / (math.pi * 18**3), abs=0.005)
    t = _test(ds, "SNUCAZMS1")
    assert (t.sigma_a, t.N_f) == (309.27, 6164)
    t = _test(ds, "INBCAZMSOoPh2")  # 51.0 kN, 132.5 Nm, 90 deg
    assert (t.phase_deg, t.N_f, t.R) == (90, 33_269, -1)
    t = _test(ds, "BNBCAZMSIph1")
    assert (t.specimen_type, t.N_f) == ("blunt_r6", 225_655)
    assert ds.geometry["sharp_r1.5"]["kt_axial"] == "2.69"


def test_wang_wang_susmel_2021_spot_values():
    """Tables 1-4 of the AAM (pp. 25-28), nominal net stresses as printed."""
    ds = _load("AM316L_WangWangSusmel2021")
    t = _test(ds, "V-12")
    assert (t.sigma_a, t.tau_a, t.phase_deg, t.N_f, t.runout) == (138, 79.7, 0, 2_005_448, True)
    t = _test(ds, "V-12@retest")  # re-tested out of phase
    assert (t.sigma_a, t.tau_a, t.phase_deg, t.N_f, t.runout) == (230, 132.8, 90, 3189, False)
    t = _test(ds, "R5-15")
    assert (t.R, t.sigma_m, t.tau_a, t.tau_m, t.N_f) == (0, 260, 150.1, 150.1, 17_556)
    t = _test(ds, "P21")
    assert (t.load, t.tau_a, t.N_f, t.runout) == ("torsion", 175, 2_048_693, True)
    assert _test(ds, "P32").runout and not any(t.test_id == "P32@retest" for t in ds.tests)
    assert ds.constant("E") == 190800 and ds.summary["nu"]["status"] == "published"


def test_berto_lazzarin_tovo_2014_spot_values():
    """Appendix A, Tables A1-A5 (p.26): net nominal amplitudes, tau_a = lambda sigma_a."""
    ds = _load("GJS400_BertoLazzarinTovo2014")
    t = _test(ds, "V_ax_R-1_5")
    assert (t.sigma_a, t.tau_a, t.R, t.N_f, t.runout) == (108.5, 0, -1, 408_667, False)
    t = _test(ds, "V_tor_R0_9")
    assert (t.tau_a, t.tau_m, t.N_f, t.runout) == (90, 90, 5_000_000, True)
    assert not _test(ds, "V_tor_R-1_9").runout  # 5,055,500 printed without a run-out mark
    t = _test(ds, "V_l1_R0_ph90_3")
    assert (t.sigma_a, t.tau_a, t.sigma_m, t.tau_m) == (60, 60, 60, 60)
    assert (t.phase_deg, t.N_f) == (90, 1_315_000)
    t = _test(ds, "V_l0.6_R-1_ph0_4")
    assert (t.sigma_a, t.tau_a, t.phase_deg, t.N_f) == (100, 60, 0, 2_700_000)
    assert {t.N_f for t in ds.tests if t.runout} == {5_000_000}
    assert ds.summary["E"]["status"] == "assumed" and ds.constant("sigma_UTS") == 378
    g = ds.geometry["V_r0.095"]
    assert (g["kt_axial"], g["kt_torsion"], g["notch_radius"]) == ("7.64", "3.23", "0.095")


def test_berto_lazzarin_tovo_2014_table3_fits_are_reproduced():
    """Table 3 (p.19) from the transcribed tests: least squares of log N on log S over the failures
    between 1e4 and 5e6 cycles (p.17) gives every printed k and the amplitudes at 1e6, 2e6, 5e6."""
    import numpy as np

    ds = _load("GJS400_BertoLazzarinTovo2014")
    table3 = {  # series: (load, R, lambda, phase, k, amplitudes at 1e6, 2e6, 5e6)
        1: ("axial", -1, 0, 0, 6.22, (100.5, 89.9, 77.6)),
        2: ("torsion", -1, 0, 0, 13.28, (160.0, 151.9, 141.8)),
        3: ("axial", 0, 0, 0, 7.02, (63.5, 57.6, 50.5)),
        4: ("torsion", 0, 0, 0, 13.79, (115.2, 109.6, 102.5)),
        5: ("axial+torsion", -1, 1, 0, 7.63, (81.0, 74.0, 65.6)),
        6: ("axial+torsion", -1, 1, 90, 15.44, (86.4, 82.6, 77.8)),
        7: ("axial+torsion", 0, 1, 0, 10.39, (60.3, 56.4, 51.6)),
        8: ("axial+torsion", 0, 1, 90, 9.95, (57.1, 53.3, 48.6)),
        9: ("axial+torsion", -1, 0.6, 0, 11.57, (105.9, 99.7, 92.1)),
        10: ("axial+torsion", -1, 0.6, 90, 9.75, (92.2, 85.9, 78.2)),
    }  # fmt: skip
    for series, (load, R, lam, phase, k, amplitudes) in table3.items():
        sel = [t for t in ds.tests
               if t.load == load and t.R == R and t.phase_deg == phase and not t.runout
               and 1e4 <= t.N_f <= 5e6 and (lam == 0 or t.tau_a == pytest.approx(lam * t.sigma_a))]  # fmt: skip
        s = np.log10([t.tau_a if load == "torsion" else t.sigma_a for t in sel])
        slope, intercept = np.polyfit(s, np.log10([t.N_f for t in sel]), 1)
        assert -slope == pytest.approx(k, abs=0.005), series
        for N, amplitude in zip((1e6, 2e6, 5e6), amplitudes):
            assert 10 ** ((intercept - np.log10(N)) / -slope) == pytest.approx(amplitude, abs=0.05)


def test_c40_curve_only_datasets():
    """Atzori et al. 2006 and Susmel & Taylor 2012 print fitted curves, not per-test values (CA)."""
    ds = _load("C40_Atzori2006")
    assert ds.tests == [] and "NO PER-TEST VALUES" in " ".join(ds.header["tests"])
    curves = {
        (c["specimen_type"], c["load"], c["R"], c["note"].split(":")[0]): c for c in ds.curves
    }
    c = curves[("V_r0.5", "axial", "-1", "Kf 2.24")]
    assert (c["k"], c["amplitude_A"], c["N_A"], c["n_data"]) == ("4.62", "117.8", "2000000", "14")
    c = curves[("V_r0.5", "axial+torsion", "0", "series 4")]
    assert (c["k"], c["amplitude_A"], c["T"], c["n_data"]) == ("5.27", "66.8", "1.514", "16")
    assert ds.geometry["shoulder_r0.5"]["kt_torsion"] == "1.82" and ds.constant("E") == 206000
    ds = _load("C40_SusmelTaylor2012")
    assert ds.tests == [] and ds.constant("sigma_UTS") == 852
    sharp = [c for c in ds.curves if c["specimen_type"] == "sharp_r0.225"]
    assert [(c["k"], c["amplitude_A"], c["N_A"]) for c in sharp] == [("4.2", "97.8", "1000000")]
    assert ds.geometry["blunt_r3"]["kt_axial"] == "1.62" and ds.summary["nu"]["status"] == "assumed"


def _source_rows(path):
    import csv

    with open(ROOT / "Experimental_Data" / "sources" / path, encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]
    return list(csv.DictReader(lines))


def test_variable_amplitude_tables_are_kept_apart():
    """VA tests the notched format cannot represent: transcribed in sources/, used by no dataset."""
    rows = _source_rows("SusmelTaylor2012/c40_notched_va_tables2-4.csv")
    assert len(rows) == 124  # abstract: 124 experimental results
    assert Counter(r["specimen_type"] for r in rows) == {
        "sharp_r0.225": 42, "intermediate_r1.2": 41, "blunt_r3": 41}  # fmt: skip
    assert set(Counter(r["specimen_type"] for r in rows)) <= set(
        _load("C40_SusmelTaylor2012").geometry
    )
    (r,) = [r for r in rows if r["code"] == "BB_13"]
    assert (r["sigma_a_max_MPa"], r["sigma_m_MPa"], r["tau_a_max_MPa"], r["tau_m_MPa"],
            r["delta_deg"], r["F"], r["N_f"]) == ("117.9", "23.6", "226.4", "45.3", "90", "1", "344115")  # fmt: skip
    (r,) = [r for r in rows if r["code"] == "S13_VA"]
    assert (r["spectrum"], r["sigma_a_max_MPa"], r["N_f"], r["delta_deg"]) == (
        "1000RD",
        "219.0",
        "391420",
        "",
    )
    rows = _source_rows("GatesFatemi2018/al2024_t3_notched_va_table1.csv")
    assert len(rows) == 17
    (r,) = [r for r in rows if r["specimen_id"] == "T 92"]
    assert (r["sigma_min_MPa"], r["tau_min_MPa"], r["exp_life_blocks"]) == ("-77", "-24", "23.90")
    header = " ".join(_load("C40_SusmelTaylor2012").header["tests"])
    assert "sources/SusmelTaylor2012/c40_notched_va_tables2-4.csv" in header
    assert "NO EVALUATION USES THEM" in header


# ------------------------------------------------------------------ production route (d165)

ROUTES = {  # dataset -> production_route of the summary (mixed: per series in geometry.csv)
    "En3B_SusmelTaylor2008": "wrought", "En3B_SusmelTaylor2007": "wrought",
    "GJS600_Pedranz2023": "cast", "AISI316L_Braun2024": "wrought",
    "42CrMo4_FABEST_notched": "wrought", "CSN411523_Nesladek2024": "wrought",
    "Steels_Braun2022_weldlike": "mixed", "En8_FaruqSusmel2019": "wrought",
    "AM316L_WangWangSusmel2021": "additive", "GJS400_BertoLazzarinTovo2014": "cast",
    "C40_Atzori2006": "wrought", "C40_SusmelTaylor2012": "wrought",
}  # fmt: skip
#: Braun et al. 2022, Tables 1-2 p.4 and pp.5-6: base metal from non-welded plates (Table 2)
BRAUN_BASE_SERIES = {4, 13, 14, 15, 18, 19, 20, 21}


def test_every_dataset_declares_its_production_route():
    assert sorted(ROUTES) == notched_datasets()
    for name, cls in ROUTES.items():
        ds = _load(name)
        assert ds.summary["production_route"]["value"] == cls, name
        assert ds.summary["production_route"]["source"], name
        assert all(ds.production_route(st) in PRODUCTION_ROUTES for st in ds.geometry), name


def test_additive_dataset_states_its_process():
    ds = _load("AM316L_WangWangSusmel2021")
    assert {ds.production_route(st) for st in ds.geometry} == {"additive"}
    assert "L-PBF" in ds.material_note("sharp_r0.07", "process")
    assert "flat on the build plate" in ds.material_note("plain", "build_orientation")
    assert "490 C" in ds.material_note("plain", "post_treatment")
    assert "machined" in ds.material_note("plain", "surface_state")


def test_braun_2022_series_are_classified_by_zone_and_grade():
    """Each series is wrought base metal or a welded zone of one grade; none shares a calibration
    with a series of another route, grade or zone."""
    ds = _load("Steels_Braun2022_weldlike")
    for st, g in ds.geometry.items():
        series = int(g["description"].split(":")[0].split()[1])
        zone = g["description"].rsplit(" ", 1)[1]
        if series in BRAUN_BASE_SERIES:
            assert (ds.production_route(st), zone, g["weld_zone"]) == ("wrought", "BM", ""), st
            assert g["material"].endswith("base metal")
        else:
            assert (ds.production_route(st), g["weld_zone"]) == ("welded", zone), st
            assert zone in ("HAZ", "WM") and "MAG" in g["process"] and g["post_treatment"]
            assert g["material"].endswith(zone)
    routes = Counter(ds.production_route(st) for st in ds.geometry)
    assert routes == {"wrought": 8, "welded": 18}
    tests = Counter(ds.production_route(t.specimen_type) for t in ds.tests)
    assert tests == {"wrought": 118, "welded": 222}
    # one grade and zone: allowed; base metal with HAZ, or two grades: refused
    assert require_one_material(ds, ["S355r015w0_BM", "S355r015w135_BM"], "test")[1] == "wrought"
    for mix in (["S355r015w135_BM", "S355r015w135_HAZ"], ["S355r015w135_HAZ", "S690r015w135_HAZ"],
                ["S355r015w135_HAZ", "S355r015w135_WM"]):  # fmt: skip
        with pytest.raises(MaterialMixError, match="several materials"):
            require_one_material(ds, mix, "test")


def test_material_families_are_never_pooled():
    assert require_one_route_family(["wrought", "wrought"], "test") == "wrought"
    assert require_one_route_family(["cast"], "test") == "cast"
    # wrought and cast base material: separate rows (maintainer, "Righe separate", d169)
    for mix in (["wrought", "cast"], ["wrought", "additive"], ["cast", "welded"],
                ["additive", "welded"]):  # fmt: skip
        with pytest.raises(MaterialMixError, match="several route families"):
            require_one_route_family(mix, "test")


def _edit(tmp_path, name, file, old, new):
    bad = tmp_path / name
    shutil.copytree(NOTCHED_DIR / name, bad)
    text = (bad / file).read_text(encoding="utf-8")
    assert old in text
    (bad / file).write_text(text.replace(old, new), encoding="utf-8")
    return bad


@pytest.mark.parametrize(
    "name, file, old, new, message",
    [
        ("AISI316L_Braun2024", "summary.csv", "production_route,wrought,", "production_route,steel,",
         "production_route 'steel' not in"),
        ("AISI316L_Braun2024", "summary.csv", "production_route,wrought,", "production_rout,wrought,",
         "missing production_route"),
        ("AM316L_WangWangSusmel2021", "summary.csv", "build_orientation,", "build_direction,",
         "additive material without build_orientation"),
        ("AM316L_WangWangSusmel2021", "summary.csv", "production_route,additive,",
         "production_route,wrought,", "build_orientation given for wrought material"),
        ("Steels_Braun2022_weldlike", "summary.csv", "production_route,mixed,",
         "production_route,welded,", "differs from the summary"),
        ("Steels_Braun2022_weldlike", "geometry.csv", ",welded,S235JR+N HAZ,", ",welded,,",
         "the series names no material"),
        ("Steels_Braun2022_weldlike", "geometry.csv", "HAZ,stress-relief", "BM,stress-relief",
         "weld_zone 'BM' not in"),
        ("Steels_Braun2022_weldlike", "geometry.csv", ",welded,S235JR+N HAZ,", ",additive,S235,",
         "additive material without build_orientation"),
        ("Steels_Braun2022_weldlike", "geometry.csv", "post_treatment\n", "post_treatment,x\n",
         "then optional"),
    ],
)  # fmt: skip
def test_reader_validates_the_production_route(tmp_path, name, file, old, new, message):
    with pytest.raises(NotchedDataError, match=message):
        load_notched_dataset(_edit(tmp_path, name, file, old, new))


def test_mixed_dataset_needs_two_routes(tmp_path):
    bad = _edit(tmp_path, "Steels_Braun2022_weldlike", "geometry.csv", ",wrought,", ",welded,")
    with pytest.raises(NotchedDataError) as err:
        load_notched_dataset(bad)
    assert "'mixed' but one route only" in str(err.value)
    assert "welded material without weld_zone" in str(err.value)


def _evaluation():
    sys.path.insert(0, str(ROOT / "examples"))
    import notched_evaluation as ne

    return ne


def test_every_evaluation_group_is_one_material():
    ne = _evaluation()
    for group in (*ne.GROUPS, *ne.MWCM_GROUPS, *ne.ECP_GROUPS):
        ds = _load(group.dataset)
        dataset, cls, material = ne.group_material(group, ds)
        assert dataset == group.dataset, group.name
        # base material, and the additive AM 316L (its own groups and row, d174)
        special = {"GJS600_Pedranz2023": "cast", "AM316L_WangWangSusmel2021": "additive"}
        assert cls == special.get(dataset, "wrought"), group.name


def test_a_group_mixing_routes_is_refused_before_any_fit():
    ne = _evaluation()
    ds = _load("Steels_Braun2022_weldlike")
    mixed = ne.Group("Braun S355J2+N, BM and HAZ", ds.name, 0.0, (), "S355r015w0_BM",
                     ("S355r015w0_HAZ",), {})  # fmt: skip
    with pytest.raises(MaterialMixError, match="several materials"):
        ne.calibrate_group(mixed, ds)
    grades = ne.MWCMGroup("Braun HAZ, two grades", ds.name, "S355r015w0_HAZ",
                          ("S690r015w0_HAZ",), {})  # fmt: skip
    with pytest.raises(MaterialMixError, match="several materials"):
        ne.group_material(grades, ds)


def _row(group, dataset, specimen_type, e_L=0.1):
    return dict(method="TCD-LM", group=group, dataset=dataset, specimen_type=specimen_type,
                role="assessed", e_L=e_L, life_error_log10=0.0)  # fmt: skip


def test_summary_statistics_never_pool_material_families():
    ne = _evaluation()
    base = [_row("En3B", "En3B_SusmelTaylor2007", "U_notch"),
            _row("GJS", "GJS600_Pedranz2023", "blunt_f", 0.3)]  # fmt: skip
    am = [_row("AM 316L", "AM316L_WangWangSusmel2021", "blunt_r5", 0.5)]
    welded = [_row("Braun S355 HAZ", "Steels_Braun2022_weldlike", "S355r015w135_HAZ", 0.7)]
    out = {s["group"]: s for s in ne.summarise(base + am + welded)}
    assert set(out) == {"En3B", "GJS", "AM 316L", "Braun S355 HAZ", "all wrought", "all cast",
                        "all additive", "all welded"}  # fmt: skip
    # wrought and cast are never pooled (d169): each cross-group row is one route
    assert out["all wrought"]["n"] == 1 and out["all wrought"]["e_L_rms"] == pytest.approx(0.1)
    assert out["all cast"]["n"] == 1 and out["all cast"]["e_L_rms"] == pytest.approx(0.3)
    assert out["all additive"]["n"] == 1 and out["all welded"]["n"] == 1
    with pytest.raises(MaterialMixError, match="pools several materials"):
        ne.summarise(base + [_row("En3B", "AM316L_WangWangSusmel2021", "blunt_r5")])
    with pytest.raises(MaterialMixError, match="pools several materials"):  # BM and HAZ
        ne.summarise([_row("Braun", "Steels_Braun2022_weldlike", "S355r015w0_BM"),
                      _row("Braun", "Steels_Braun2022_weldlike", "S355r015w0_HAZ")])  # fmt: skip


def _with_initiation_columns(tmp_path, site, size):
    """En8 with the optional ci_site and sqrt_area_um columns on its first test (d170)."""
    bad = tmp_path / "En8_FaruqSusmel2019"
    shutil.copytree(NOTCHED_DIR / "En8_FaruqSusmel2019", bad)
    lines = (bad / "tests.csv").read_text(encoding="utf-8").splitlines()
    first = next(i for i, ln in enumerate(lines) if not ln.startswith("#"))
    lines[first] += ",ci_site,sqrt_area_um"
    lines[first + 1] += f",{site},{size}"
    for i in range(first + 2, len(lines)):
        lines[i] += ",,"
    (bad / "tests.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return bad


def test_optional_initiation_columns(tmp_path):
    ds = load_notched_dataset(_with_initiation_columns(tmp_path, "subsurface", "85"))
    assert (ds.tests[0].ci_site, ds.tests[0].sqrt_area_um) == ("subsurface", "85")
    assert ds.tests[1].ci_site == ""
    with pytest.raises(NotchedDataError, match="ci_site 'skin' not in"):
        load_notched_dataset(_with_initiation_columns(tmp_path / "b", "skin", "85"))
    with pytest.raises(NotchedDataError, match="sqrt_area_um must be positive"):
        load_notched_dataset(_with_initiation_columns(tmp_path / "c", "internal", "-3"))

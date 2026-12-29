"""Notch-evaluation groups of the package-v7 datasets (d174): En8 (wrought) and AM 316L (additive).

The committed outputs of ``examples/notched_evaluation.py`` (``examples/data/notched/``) are read,
so these tests check what the evaluation decided, not a fresh run (``--check`` does that).
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))

import notched_evaluation as ne  # noqa: E402
from multifat.imp.notched import NOTCHED_DIR, load_notched_dataset  # noqa: E402

EN8 = "En8_FaruqSusmel2019"
AM = "AM316L_WangWangSusmel2021"
METHODS = ("TCD", "SED", "MWCM+TCD", "ECP-FS", "ECP-SWT", "ECP-FIN", "ECP-CAIM")


def _calibration(dataset: str) -> dict[str, dict]:
    return {r["method"]: r for r in ne.read_csv("calibration.csv") if r["dataset"] == dataset}


def test_en8_is_notched_only_and_no_method_can_be_calibrated():
    """No plain stress-life data (strain-controlled plain tests, not imported): notched_only. The
    only uniaxial notched series is the sharp R1.5 axial one, and the notched-only calibration
    needs two axial notches (and a torsion notch for MWCM + TCD): every method is skipped with
    that reason, no En8 test is predicted, and the wrought summary row holds no En8 test."""
    ds = load_notched_dataset(NOTCHED_DIR / EN8)
    assert ds.summary["calibration_basis"]["value"] == "notched_only"
    assert ds.summary["calibration_basis"]["status"] == "decision"
    assert "sharp_r1.5 (6 failures)" in ne.notched_series(ds)
    assert "notched torsion R = -1 series: none" in ne.notched_series(ds)
    cal = _calibration(EN8)
    assert sorted(cal) == sorted(METHODS)
    for method, rec in cal.items():
        assert rec["skipped"], method
        assert "sharp_r1.5 (6 failures)" in rec["skipped"], method
    skipped = {r["method"] for r in ne.read_csv("skipped.csv") if r["dataset"] == EN8}
    assert set(METHODS) <= skipped
    assert not [r for r in ne.read_csv("predictions.csv") if r["dataset"] == EN8]


def test_am316l_is_calibrated_on_itself_and_reported_as_additive():
    """AM 316L: plain axial and torsion R = -1 curves and the R0.07 axial notch calibrate TCD,
    SED and MWCM + TCD; m by Eq. 10 from the plain axial R = 0 curve; the summary rows of its
    tests are the group and ``all additive``, never a base-material row; ECP is skipped (one
    axial notch geometry) with CAIM in its material scope."""
    rows = [r for r in ne.read_csv("predictions.csv") if r["dataset"] == AM]
    assert {r["method"] for r in rows} == {"TCD-PM", "TCD-LM", "SED", "MWCM+TCD"}
    by = {}
    for r in rows:
        by.setdefault((r["method"], r["role"]), []).append(r)
    assert len(by["TCD-PM", "design"]) == len(by["SED", "design"]) == 8
    assert ("TCD-PM", "assessed") not in by and ("SED", "assessed") not in by
    assert len(by["MWCM+TCD", "design"]) == 8 and len(by["MWCM+TCD", "assessed"]) == 75
    assert {r["specimen_type"] for r in by["MWCM+TCD", "design"]} == {"sharp_r0.07"}
    assert all(r["R"] in ("-1", "0") for r in rows)
    cal = _calibration(AM)
    tcd, sed, mwcm = cal["TCD"], cal["SED"], cal["MWCM+TCD"]
    assert tcd["profile"] == "AM316L_R007_AXI" and not tcd["skipped"]
    assert (tcd["plain_n"], tcd["notched_n"]) == ("8", "8")
    assert not sed["skipped"] and not mwcm["skipped"]
    assert 0 < float(mwcm["m_MWCM"]) < 1 and mwcm["m_source"].startswith("Eq. 10")
    assert int(mwcm["n_plain_axial"]) == int(mwcm["n_plain_torsion"]) == 8
    for m in ("ECP-FS", "ECP-SWT", "ECP-FIN", "ECP-CAIM"):
        assert cal[m]["skipped"].startswith("one axial notch geometry only"), m
        assert "f_-1/t_-1 = 1.15 >= 1" in cal[m]["skipped"]
    summary = ne.read_csv("summary.csv")
    groups = {r["group"] for r in summary if r["group"].startswith(("AM 316L", "all"))}
    assert {"all additive", "all wrought", "all cast"} <= groups and "all" not in groups
    additive = {(r["method"], r["role"]): int(r["n"]) for r in summary
                if r["group"] == "all additive"}  # fmt: skip
    group = {(r["method"], r["role"]): int(r["n"]) for r in summary
             if r["group"].startswith("AM 316L")}  # fmt: skip
    assert additive == group  # one additive dataset: the route row equals its groups


def test_am316l_critical_distances_lie_where_the_axisymmetric_path_resolves_them():
    """The R0.07 bisector path (0.02 mm spacing) is used only beyond 0.1 mm (tools/fe_notched
    README, v7): L_M/2 at the longest life of every AM 316L test is above that, and the SED
    control volume lies inside the 0.6 mm of the stored axisymmetric nodes."""
    cal = _calibration(AM)
    longest = max(float(r["N_exp"]) for r in ne.read_csv("predictions.csv") if r["dataset"] == AM)
    for method in ("TCD", "MWCM+TCD"):
        A, B = float(cal[method]["A"]), float(cal[method]["B"])
        assert 0.5 * A * longest**B > ne.PROFILE_MIN_DISTANCE["AM316L_R007_AXI"], method
    R_0, r_0 = float(cal["SED"]["R_0"]), float(cal["SED"]["r_0"])
    assert r_0 == pytest.approx(0.07 / 3, rel=1e-5)  # 90 deg V notch: r_0 = rho/3 (6 digits)
    assert R_0 + r_0 <= 0.8 * 0.6


def test_unresolved_distance_skips_a_group_below_the_profile_resolution():
    """A critical distance below PROFILE_MIN_DISTANCE is refused with its reason; other cases are
    not restricted."""
    g = next(g for g in ne.GROUPS if g.dataset == AM)
    assert ne.unresolved_distance(g, 1.79, -0.097, [1e4, 1.6e6], "TCD") == ""
    why = ne.unresolved_distance(g, 0.1, -0.1, [1e6], "TCD")
    assert "below 0.1 mm" in why and "AM316L_R007_AXI" in why
    other = next(g for g in ne.GROUPS if g.dataset == "GJS600_Pedranz2023")
    assert ne.unresolved_distance(other, 1e-3, -0.5, [1e7], "TCD") == ""


def test_am316l_axisymmetric_sed_nodes():
    """``am316l_axi_sed_nodes.csv``: level-1 nodes of AM316L_R007_AXI within 0.6 mm of the tip,
    step 1 only; the tip node carries the level-1 axial factor of kt_summary_2026-12-28.csv."""
    path = ROOT / "tests" / "data" / "notch" / "am316l_axi_sed_nodes.csv"
    assert ne._node_radii(path) == {"AM316L_R007_AXI": 0.6}
    with open(path, encoding="utf-8") as fh:
        head = [line for line in fh if line.startswith("#")]
    assert "2D axisymmetric PLANE183" in head[0] and "within\n" in head[6]
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    assert {(r["case"], r["level"], r["step"]) for r in rows} == {("AM316L_R007_AXI", "L1", "1")}
    assert max(math.hypot(float(r["s"]), float(r["t"])) for r in rows) <= 0.6
    (tip,) = [r for r in rows if float(r["s"]) == 0 and float(r["t"]) == 0]
    kt = ROOT / "tools" / "fe_notched" / "kt_summary_2026-12-28.csv"
    with open(kt, encoding="utf-8") as fh:
        (row,) = [
            r
            for r in csv.DictReader(line for line in fh if not line.startswith("#"))
            if r["case"] == "AM316L_R007_AXI"
        ]
    assert float(tip["S_yy"]) == pytest.approx(float(row["axial_L1"]), rel=1e-4)


def test_readme_additive_numbers_follow_the_summary():
    """The additive paragraph of the README quotes the ``all additive`` rows."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "docs/images/notched_methods_additive.png" in readme
    rows = {(r["method"], r["role"]): r for r in ne.read_csv("summary.csv")
            if r["group"] == "all additive"}  # fmt: skip
    a = rows["MWCM+TCD", "assessed"]
    quoted = (
        f"{a['n']} tension-torsion failures of the three\nnotches with RMS $e_L$ = "
        f"{float(a['e_L_rms']):.2f} (mean {float(a['e_L_mean']):+.2f}, "
        f"{100 * float(a['within_factor_3']):.0f} % within a factor 3 on life)"
    )
    assert quoted in readme
    assert f"(mean {float(rows['MWCM+TCD', 'design']['e_L_mean']):+.2f})" in readme
    tcd = {round(float(rows[m, "design"]["e_L_rms"]), 2) for m in ("TCD-PM", "TCD-LM")}
    assert tcd == {0.07} and f"{float(rows['SED', 'design']['e_L_rms']):.2f} for SED" in readme

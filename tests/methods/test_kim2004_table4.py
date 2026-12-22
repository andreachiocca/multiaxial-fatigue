"""Kim et al. (2004), Table 4: normal-stress criterion on triangular paths (decision d162).

Kim KS, Nam KM, Kwak GJ, Hwang SM, Int J Fatigue 26 (2004) 683-689,
doi:10.1016/j.ijfatigue.2003.11.005. The 17 combined tests of Table 3 are fully reversed
triangular waves at a measured phase; the workbook `26_Cr5_WorkRoll_Kim` stores each as the closed
polygon through the peaks of both channels (d153). Eq. (1) of the paper, with the constants of
p. 687 (sigma_f' = 4100 MPa, b = -0.079, k1 = 0.77), is

    P_n = Delta sigma_n + k1 Delta sigma_h = sigma_f' (2 N_f)^b,

on the plane of maximum normal stress range, searched in 1 deg steps among the planes that
contain the radial direction. Table 4 lists the predicted lives and fracture angles.

What the repository owns, and passes: on every candidate plane the normal stress is linear along
each segment of a polygon, so its range follows from the vertices (`polygon_plane_steps`). The
test checks this against dense sampling of the triangular waves.

What does not reproduce, and is a strict xfail: Table 4 itself. From the printed loads, Eq. (1)
gives P_n between 3.5 % above and 13.4 % below the values implied by the predicted lives (median
3 % below), that is life ratios from 0.64 to 4.9; the angles differ by 0.3 to 5.5 deg, and
E3-1/E3-2 (39 deg printed) fall on the mirror plane (about 137 deg). The rounding of Table 3
(1 MPa, 1 deg phase) moves P_n by at most 0.32 % (4.1 % in life) and the angle by at most
0.2 deg, so the tolerances are 4.5 % on life and 1 deg on angle (0.5 deg for the printed integer,
0.2 deg for the input rounding, rest margin). The readings tried (triangular or sinusoidal waves,
measured or intended 0/45/90 deg phases) leave a mean |log10 ratio| of about 0.2 in each case;
with sinusoids the six near-in-phase angles match, but the out-of-phase lives are 2-3 times too
short. Kim therefore gives no paper reproduction of the polygon path handling; Gates & Fatemi
2017 Fig. 6 (`test_gates2017_fig6.py`) remains the only one.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from multifat.eval.polygon_planes import polygon_plane_steps, rotate_path
from multifat.imp.experimental_data import load_material_workbook
from multifat.imp.paths import is_polygon_case

ROOT = Path(__file__).resolve().parents[2]
TABLE4 = ROOT / "tests" / "data" / "papers" / "kim2004_table4.csv"
WORKBOOK = ROOT / "Experimental_Data" / "26_Cr5_WorkRoll_Kim.xlsx"
SIGMA_F, B_FAT, K1 = 4100.0, -0.079, 0.77
ANGLES = np.arange(0.0, 180.0, 0.1)
LIFE_TOL, ANGLE_TOL = 0.045, 1.0
XFAIL_REASON = (
    "Kim 2004 Table 4 contradicts Eq. (1) with the constants of p. 687 on the loads of Table 3: "
    "lives off by factors 0.64-4.9 and angles by up to 5.5 deg (E3 mirrored), beyond the Table 3 "
    "rounding (4.1 % in life, 0.2 deg) under triangular or sinusoidal waves and measured or "
    "intended phases (d162)"
)


def _table4():
    with open(TABLE4, encoding="utf-8") as fh:
        return {r["specimen"]: r for r in csv.DictReader(l for l in fh if not l.startswith("#"))}


def _surface_rotations(angles_deg):
    """Frames whose local z is the normal at angle theta from the axial (y) direction."""
    th = np.radians(angles_deg)
    rots = np.zeros((len(th), 3, 3))
    rots[:, 0, 0], rots[:, 1, 0] = np.cos(th), -np.sin(th)  # local x, in the surface
    rots[:, 2, 1] = 1.0  # local y, the third direction
    rots[:, 0, 2], rots[:, 1, 2] = np.sin(th), np.cos(th)  # local z, the plane normal
    return rots, np.transpose(rots, (0, 2, 1))


@pytest.fixture(scope="module")
def combined():
    block = next(iter(load_material_workbook(WORKBOOK).values()))
    table = _table4()
    rots, rots_t = _surface_rotations(ANGLES)
    out = {}
    for case in block["cases"].values():
        spec = case["meta"]["specimen_id"]
        if spec not in table:
            continue
        assert is_polygon_case(case)
        T0, T1 = polygon_plane_steps(rotate_path(case["path"]["S"], rots, rots_t), "longest_chord")
        dsn = T0[:, 2, 2] - T1[:, 2, 2]
        i = int(dsn.argmax())
        axial = case["path"]["S"][:, 1, 1]
        dsh = (axial.max() - axial.min()) / 3.0
        p_n = dsn[i] + K1 * dsh
        out[spec] = dict(
            path=case["path"]["S"],
            dsn=dsn,
            angle=ANGLES[i],
            life=0.5 * (p_n / SIGMA_F) ** (1.0 / B_FAT),
            row=table[spec],
        )
    assert sorted(out) == sorted(table)
    return out


def _triangle(t):
    t = np.mod(t, 1.0)
    return np.where(t < 0.25, 4 * t, np.where(t < 0.75, 2 - 4 * t, 4 * t - 4))


def test_vertex_range_equals_dense_sampling(combined):
    """The polygon reduction gives the normal stress range of the sampled triangular waves."""
    t = np.linspace(0.0, 1.0, 72001)
    th = np.radians(ANGLES[::10])
    phase = {r["specimen"]: float(r["phase_deg"]) for r in _sources() if r["phase_deg"]}
    for spec, c in combined.items():
        sa, ta = c["path"][:, 1, 1].max(), c["path"][:, 0, 1].max()
        sx, txy = sa * _triangle(t), ta * _triangle(t - phase[spec] / 360.0)
        sn = np.outer(np.cos(th) ** 2, sx) + np.outer(np.sin(2 * th), txy)
        np.testing.assert_allclose(c["dsn"][::10], sn.max(1) - sn.min(1), rtol=1e-6)


def _sources():
    path = ROOT / "Experimental_Data" / "sources" / "Kim2004" / "work_roll_steel_tables.csv"
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(l for l in fh if not l.startswith("#")))


@pytest.mark.xfail(strict=True, reason=XFAIL_REASON)
def test_table4_predicted_lives(combined):
    ratio = {s: c["life"] / float(c["row"]["N_pred"]) for s, c in combined.items()}
    assert all(abs(r - 1.0) <= LIFE_TOL for r in ratio.values()), ratio


@pytest.mark.xfail(strict=True, reason=XFAIL_REASON)
def test_table4_predicted_angles(combined):
    gap = {
        s: abs((c["angle"] - float(c["row"]["angle_pred_deg"]) + 90.0) % 180.0 - 90.0)
        for s, c in combined.items()
    }
    assert all(g <= ANGLE_TOL for g in gap.values()), gap


def test_table4_gap_is_recorded(combined):
    """Pin the size of the documented gap, so a change in the path handling shows up here."""
    ratio = np.array([c["life"] / float(c["row"]["N_pred"]) for c in combined.values()])
    assert ratio.min() == pytest.approx(0.639, abs=0.005)
    assert ratio.max() == pytest.approx(4.9, abs=0.05)
    assert np.median(np.abs(np.log10(ratio))) == pytest.approx(0.16, abs=0.02)

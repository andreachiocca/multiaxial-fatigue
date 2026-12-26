"""Estimate the lives of the Susmel & Taylor (2008) En3B notched tests with MWCM + TCD on the repository FE.

Usage:
    uv run python tools/fe_notched/mwcm_tcd_lives.py OUT.csv

Reads the bisector tensors ``tests/data/notch/en3b08_bisector_tensors.csv`` (written by
``extract_bisector_tensors.py``) and the tests of Tables 1-3
(``tests/data/papers/susmel_taylor_2008_en3b_tests.csv``), applies
``multifat.notch.mwcm_tcd.predict_life`` with the En3B constants of Tables 4 and 6
(``susmel_taylor_2008_constants.csv``), with ``L_M = A N_f^B`` calibrated on the repository
sharp-notch FE (``mwcm_tcd.calibrate_length_curve``, not the published A and B), and writes one
row per test with ``N_f_e``, ``r``, ``tau_a``, ``rho_eff`` and the life error index ``E_N`` of
Lazzarin & Susmel (2003) for both plane rules (``band``, the default, and ``strict``). It
prints the median and P10/P90 of ``N_f_e / N_f`` of the failures per rule, notch and phase.
This is a validation on the repository FE, not a reproduction of a published table (the paper
gives these lives only in Fig. 10a). It takes about two and a half minutes.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from multifat.notch import mwcm_tcd as mt

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data"
CASES = {"0.2": "EN3B08_R020", "1.25": "EN3B08_R125", "4": "EN3B08_R400"}


def _rows(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def bisector(case: str) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(r, unit tensors (len(r), 2, 3, 3))`` of unit axial and unit torsion."""
    rows = [x for x in _rows(DATA / "notch" / "en3b08_bisector_tensors.csv") if x["case"] == case]
    steps = []
    for step in ("1", "2"):
        sel = [x for x in rows if x["step"] == step]
        steps.append(
            np.array(
                [
                    [
                        [float(x["S_xx"]), float(x["S_xy"]), float(x["S_xz"])],
                        [float(x["S_xy"]), float(x["S_yy"]), float(x["S_yz"])],
                        [float(x["S_xz"]), float(x["S_yz"]), float(x["S_zz"])],
                    ]
                    for x in sel
                ]
            )
        )
        r = np.array([float(x["r"]) for x in sel])
    return r, np.stack(steps, axis=1)


def en3b_constants() -> tuple[mt.MWCMConstants, float, float]:
    """Return the En3B ``MWCMConstants`` and the published ``(A, B)`` of Tables 4 and 6."""
    rows = _rows(DATA / "papers" / "susmel_taylor_2008_constants.csv")
    t4 = {(x["key"], x["R"], x["load"]): x for x in rows if x["table"] == "table4"}
    t6 = next(x for x in rows if x["table"] == "table6" and x["key"] == "En3B")
    c = mt.MWCMConstants(
        sigma_A=float(t4["plain", "-1", "axial"]["amplitude_A"]),
        tau_A=float(t4["plain", "-1", "torsion"]["amplitude_A"]),
        k_tau_1=float(t4["plain", "-1", "axial"]["k"]),
        k_tau_0=float(t4["plain", "-1", "torsion"]["k"]),
        N_A=float(t6["N_A"]),
        m_MWCM=float(t6["m"]),
    )
    return c, float(t6["A"]), float(t6["B"])


def en3b_length_curve(c: mt.MWCMConstants) -> dict[str, float]:
    """Calibrate ``L_M = A N_f^B`` on the repository sharp-notch FE and the Table 4 curves."""
    rows = _rows(DATA / "papers" / "susmel_taylor_2008_constants.csv")
    t4 = {(x["key"], x["R"], x["load"]): x for x in rows if x["table"] == "table4"}
    sharp = t4["sharp", "-1", "axial"]
    r, U = bisector(CASES["0.2"])
    return mt.calibrate_length_curve(
        r, U, (c.sigma_A, c.k_tau_1), (float(sharp["amplitude_A"]), float(sharp["k"])), c.N_A
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    c, _, _ = en3b_constants()
    cal = en3b_length_curve(c)
    A, B = cal["A"], cal["B"]
    print(f"L_M = {A:.4g} N_f^{B:.4f} (calibrated on EN3B08_R020, lives 1e4 and N_A)")
    profiles = {rn: bisector(case) for rn, case in CASES.items()}
    out = []
    for x in _rows(DATA / "papers" / "susmel_taylor_2008_en3b_tests.csv"):
        r, U = profiles[x["rn"]]
        amp = [float(x["sigma_x_a"]), float(x["tau_xy_a"])]
        mean = amp if float(x["R"]) == 0 else [0.0, 0.0]
        N_f = float(x["N_f"])
        row = dict(x)
        for rule in mt.PLANE_RULES:
            res = mt.predict_life(
                r, U, mean, amp, [0.0, float(x["delta"])], c, A, B, plane_rule=rule
            )
            row.update(
                {
                    f"N_f_e_{rule}": f"{res['N_f_e']:.6g}",
                    f"r_{rule}": f"{res['r']:.5g}",
                    f"tau_a_{rule}": f"{res['tau_a']:.5g}",
                    f"rho_eff_{rule}": f"{res['rho_eff']:.4g}",
                    f"E_N_{rule}": f"{mt.life_error_index(N_f, res['N_f_e']):.4g}",
                }
            )
        out.append(row)
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    for rule in mt.PLANE_RULES:
        for rn in CASES:
            for delta in ("0", "90"):
                ratio = [
                    float(x[f"N_f_e_{rule}"]) / float(x["N_f"])
                    for x in out
                    if x["rn"] == rn and x["delta"] == delta and x["runout"] == "0"
                ]
                q = np.quantile(ratio, [0.1, 0.5, 0.9])
                print(
                    f"{rule:6s} rn = {rn:4s} mm, delta = {delta:2s}: {len(ratio):2d} failures, "
                    f"N_f_e/N_f median {q[1]:.3g} (P10 {q[0]:.3g}, P90 {q[2]:.3g})"
                )


if __name__ == "__main__":
    main()

"""Estimate the lives of the Susmel & Taylor (2008) En3B notched tests with MWCM + TCD on the repository FE.

Usage:
    uv run python tools/fe_notched/mwcm_tcd_lives.py OUT.csv

Reads the bisector tensors ``tests/data/notch/en3b08_bisector_tensors.csv`` (written by
``extract_bisector_tensors.py``) and the tests of Tables 1-3
(``tests/data/papers/susmel_taylor_2008_en3b_tests.csv``), applies
``multifat.notch.mwcm_tcd.predict_life`` with the En3B constants of Tables 4 and 6
(``susmel_taylor_2008_constants.csv``), and writes one row per test with ``N_f_e``, ``r``,
``tau_a``, ``rho_eff`` and the life error index ``E_N`` of Lazzarin & Susmel (2003). It prints the
median ``N_f_e / N_f`` of the failures per notch. This is a validation on the repository FE, not
a reproduction of a published table (the paper gives these lives only in Fig. 10a).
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
    """Return the En3B ``MWCMConstants`` and ``(A, B)`` of Tables 4 and 6."""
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


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    c, A, B = en3b_constants()
    profiles = {rn: bisector(case) for rn, case in CASES.items()}
    out = []
    for x in _rows(DATA / "papers" / "susmel_taylor_2008_en3b_tests.csv"):
        r, U = profiles[x["rn"]]
        amp = [float(x["sigma_x_a"]), float(x["tau_xy_a"])]
        mean = amp if float(x["R"]) == 0 else [0.0, 0.0]
        res = mt.predict_life(r, U, mean, amp, [0.0, float(x["delta"])], c, A, B)
        N_f = float(x["N_f"])
        out.append(
            dict(
                x,
                N_f_e=f"{res['N_f_e']:.6g}",
                r=f"{res['r']:.5g}",
                tau_a=f"{res['tau_a']:.5g}",
                rho_eff=f"{res['rho_eff']:.4g}",
                E_N=f"{mt.life_error_index(N_f, res['N_f_e']):.4g}",
            )
        )
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    for rn in CASES:
        ratio = [
            float(x["N_f_e"]) / float(x["N_f"]) for x in out if x["rn"] == rn and x["runout"] == "0"
        ]
        print(f"rn = {rn} mm: {len(ratio)} failures, median N_f_e/N_f = {np.median(ratio):.3g}")


if __name__ == "__main__":
    main()

"""Extract one azimuthal sector of the element table of a round notched bar for the SED tests.

Usage:
    uv run python tools/fe_notched/extract_sed_sector.py OUT.csv CASE_LEVEL=ELEMENTS_CSV:DN ...

``notched_bar.mac`` revolves the meridional mesh about the bar axis (global Y), so in the axial
(step 1) and torsion (step 2) unit cases every azimuthal sector carries the same elements and the
same strain energy densities. The sector whose element centroids have the smallest positive
azimuth ``atan2(z, x)`` is written; elements deeper than ``--depth`` below the notch root or
farther than ``--depth`` from the root plane are dropped. Before writing, the tool checks that the
sector reproduces the full-mesh average of the strain energy density (``multifat.notch.sed``)
over the control volumes of ``--check-radii`` within a relative 1e-6 (the listing carries seven
significant digits), and refuses otherwise.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
from pathlib import Path

import numpy as np

from multifat.notch import sed

COLUMNS = ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")


def read_elements(path: Path) -> dict[str, np.ndarray]:
    """Return the columns of a converted ``<job>_elements.csv`` as arrays."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    if not rows:
        raise ValueError(f"{path}: no element rows")
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def sector(table: dict[str, np.ndarray], tol_deg: float = 1e-3) -> np.ndarray:
    """Mask of the elements whose centroid azimuth is the smallest positive one."""
    phi = np.degrees(np.arctan2(table["z"], table["x"]))
    first = np.min(phi[phi > tol_deg])
    return np.abs(phi - first) < tol_deg


def check_sector(table, mask, DN, rho, two_alpha, E, nu, radii) -> None:
    """Refuse when the sector average differs from the full-mesh average."""
    for step in (1, 2):
        on = table["step"] == step
        S = np.column_stack([table[c] for c in COLUMNS])
        W = sed.strain_energy_density(S, E, nu)
        xyz = np.column_stack([table["x"], table["y"], table["z"]])
        s, t = sed.section_axisymmetric(xyz, DN / 2)
        for R_0 in radii:
            cv = sed.control_volume_mask(s, t, rho, two_alpha, R_0)
            if not np.any(cv[on]):
                continue  # no centroid inside: nothing to compare
            full = sed.average_sed(W[on], table["volume"][on], cv[on])
            part = sed.average_sed(W[on & mask], table["volume"][on & mask], cv[on & mask])
            if not math.isclose(full, part, rel_tol=1e-6):
                raise ValueError(f"sector average {part} != full average {full} (R_0 = {R_0})")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    parser.add_argument("cases", nargs="+", help="CASE_LEVEL=ELEMENTS_CSV")
    parser.add_argument("--cases-csv", type=Path, default=Path(__file__).with_name("cases.csv"))
    parser.add_argument("--depth", type=float, default=1.5, help="kept depth and half-height, mm")
    parser.add_argument("--check-radii", type=float, nargs="+", default=[0.05, 0.1, 0.3, 1.0])
    return parser


def _geometry(cases_csv: Path) -> dict[str, dict[str, str]]:
    with open(cases_csv, encoding="utf-8") as fh:
        return {
            r["case"]: r for r in csv.DictReader(line for line in fh if not line.startswith("#"))
        }


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    geometry = _geometry(args.cases_csv)
    header = [
        "# One azimuthal sector of the element tables of round notched bars (notched_bar.mac,",
        "# 3D SOLID186 revolved mesh, linear elastic, ANSYS 2025 R2, run by the maintainer on",
        "# 23 December 2026); steps 1 (axial, 1 MPa net) and 2 (torsion, 1 MPa net shear).",
        "# Element-average stresses in the global frame (MPa per unit nominal), volume in mm^3,",
        f"# centroid in mm; depth and half-height kept: {args.depth} mm. Written by",
        "# tools/fe_notched/extract_sed_sector.py, which checked that the sector reproduces the",
        f"# full-mesh SED average for R_0 = {args.check_radii} mm. Sources:",
    ]
    lines = []
    for spec in args.cases:
        name, path = spec.split("=", 1)
        case, level = name.rsplit("_", 1)
        g = geometry[case]
        DN, rho, two_alpha = float(g["DN"]), float(g["RHO"]), float(g["OMEGA"])
        E, nu = float(g["EMOD"]), float(g["PNU"])
        table = read_elements(Path(path))
        mask = sector(table)
        check_sector(table, mask, DN, rho, two_alpha, E, nu, args.check_radii)
        s, t = sed.section_axisymmetric(
            np.column_stack([table["x"], table["y"], table["z"]]), DN / 2
        )
        keep = mask & (s <= args.depth) & (np.abs(t) <= args.depth) & (table["step"] <= 2)
        digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        header.append(f"# {name}: {Path(path).name} sha256={digest} rows={int(keep.sum())}")
        for i in np.nonzero(keep)[0]:
            vals = [table[k][i] for k in ("volume", "x", "y", "z")]
            vals += [table[c][i] for c in COLUMNS]
            lines.append(
                f"{case},{level},{int(table['elem_id'][i])},{int(table['step'][i])},"
                + ",".join(f"{v:.7g}" for v in vals)
            )
    cols = "case,level,elem_id,step,volume,x,y,z," + ",".join(COLUMNS)
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header + [cols] + lines) + "\n")
    print(f"{args.out_csv}: {len(lines)} rows")


if __name__ == "__main__":
    main()

"""Extract the nodal stresses near a notch for the SED tests (exact control volume).

Usage:
    uv run python tools/fe_notched/extract_sed_nodes.py OUT.csv CASE_LEVEL=FE_CSV[:radius] ...

For every converted FE CSV (``<job>.csv``, nodal, unit cases) the nodes needed by
``multifat.notch.sed.average_sed_nodal`` are written with their section coordinates ``s`` (depth
along the bisector from the notch tip) and ``t`` (transverse), and ``w`` (thickness coordinate of
a plate, empty for a round bar):

- round bars (``notched_bar.mac``, axis Y, tip at radius DN/2): the nodes of the meridional
  half-plane ``z = 0, x > 0``, steps 1 (axial) and 2 (torsion); the 2D axisymmetric twins
  (``notched_bar_axi.mac``, case suffix ``_AXI``: x radius, y axis, every node at ``z = 0``) are
  read the same way;
- plates (``flat_notch.mac`` with an edge notch, tip at x = HN, bisector +x, thickness along z):
  the node layers ``z <= TH/2`` (the SED is even about the mid-thickness), step 1.

Only nodes within ``radius`` of the tip (``--radius``, or ``:radius`` after the file name) are
kept. The free meshes are not symmetric about the bisector plane, so both sides are kept. Before
writing, the tool checks that the kept nodes reproduce the average over all the nodes for every
``--check-radii`` value with ``R_0 + r_0 <= 0.8 radius``, within a relative ``--check-rtol``
(default 1e-6), and refuses otherwise. The listings of the axisymmetric twins cover only a box of
about 0.6 mm around the root, and there the linear interpolation of the quadrature points between
the root chord and the curved notch edge (Delaunay triangles across the notch opening) depends on
the farthest nodes by about 1e-4: such an extract is checked with a looser tolerance, printed in
its header.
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
#: round-bar macros: 3D and 2D axisymmetric (same section coordinates, nodes at z = 0)
ROUND_BARS = ("notched_bar", "notched_bar_axi")
#: element description of each macro, for the header
ELEMENTS = {"notched_bar": "3D SOLID186", "flat_notch": "3D SOLID186",
            "notched_bar_axi": "2D axisymmetric PLANE183"}  # fmt: skip


def read_nodes(path: Path) -> dict[str, np.ndarray]:
    """Return the columns of a converted FE CSV as arrays."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    keys = ("step", "x", "y", "z") + COLUMNS
    return {k: np.array([float(r[k]) for r in rows]) for k in keys}


def section(table: dict[str, np.ndarray], g: dict[str, str]):
    """Return ``(s, t, w, usable)`` of the nodes of a round-bar or edge-notched plate case."""
    x, y, z = table["x"], table["y"], table["z"]
    if g["macro"] in ROUND_BARS:
        usable = (np.abs(z) < 1e-6) & (x > 0)
        return float(g["DN"]) / 2 - x, y, np.full_like(x, np.nan), usable
    if g["macro"] == "flat_notch" and g["HN"] and float(g["HN"]) > 0:
        usable = z <= float(g["TH"]) / 2 + 1e-6
        return x - float(g["HN"]), y, z, usable
    raise ValueError(f"case {g['case']}: only notched_bar and edge-notched flat_notch")


def average(s, t, w, S, on, g, R_0) -> float:
    """SED average of the selected nodes over the exact control volume of ``R_0``."""
    E, nu, rho, a = (float(g[k]) for k in ("EMOD", "PNU", "RHO", "OMEGA"))
    if g["macro"] in ROUND_BARS:
        R = float(g["DN"]) / 2
        return sed.average_sed_nodal(s[on], t[on], S[on], E, nu, rho, a, R_0, root_radius=R)
    return sed.average_sed_nodal(s[on], t[on], S[on], E, nu, rho, a, R_0, layer=w[on])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    parser.add_argument("cases", nargs="+", help="CASE_LEVEL=FE_CSV[:radius]")
    parser.add_argument("--cases-csv", type=Path, default=Path(__file__).with_name("cases.csv"))
    parser.add_argument("--radius", type=float, default=1.0, help="kept radius from the tip, mm")
    parser.add_argument("--check-radii", type=float, nargs="+", default=[0.1, 0.3, 0.5])
    parser.add_argument(
        "--run-date", default="23 December 2026", help="date of the ANSYS run, for the header"
    )
    parser.add_argument(
        "--steps", type=int, nargs="+", help="unit cases to keep (default: all of the macro)"
    )
    parser.add_argument(
        "--check-rtol", type=float, default=1e-6, help="relative tolerance of the check"
    )
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    with open(args.cases_csv, encoding="utf-8") as fh:
        geometry = {
            r["case"]: r for r in csv.DictReader(line for line in fh if not line.startswith("#"))
        }
    macros = sorted(
        {geometry[spec.split("=", 1)[0].rsplit("_", 1)[0]]["macro"] for spec in args.cases}
    )
    kinds = " and ".join(dict.fromkeys(ELEMENTS[m] for m in macros))
    header = [
        f"# Nodal stresses near the notch of repository FE models (tools/fe_notched, {kinds},",
        f"# linear elastic, ANSYS 2025 R2, run by the maintainer on {args.run_date}), per unit",
        "# nominal net stress (MPa/MPa), global frame, nodal averaging; s, t, w in mm (section",
        "# coordinates of multifat.notch.sed; w = thickness coordinate of plates, empty for bars).",
        "# Nodes within the radius given per source of the tip (plates: layers z <= TH/2); written",
        "# by tools/fe_notched/extract_sed_nodes.py, which checked that they reproduce the",
        f"# all-node average for R_0 = {args.check_radii} mm (where R_0 + r_0 <= 0.8 radius) within",
        f"# {args.check_rtol:g}. Sources:".replace("e-0", "e-"),
    ]
    lines = []
    for spec in args.cases:
        name, path = spec.split("=", 1)
        radius = args.radius
        head, _, tail = path.rpartition(":")
        if head and "/" not in tail and "\\" not in tail:
            path, radius = head, float(tail)
        case, level = name.rsplit("_", 1)
        g = geometry[case]
        table = read_nodes(Path(path))
        s, t, w, usable = section(table, g)
        S = np.column_stack([table[c] for c in COLUMNS])
        r0 = sed.r_0(float(g["RHO"]), float(g["OMEGA"]))
        steps = (1, 2) if g["macro"] in ROUND_BARS else (1,)
        steps = tuple(k for k in steps if not args.steps or k in args.steps)
        n_kept = 0
        for step in steps:
            on = (table["step"] == step) & usable
            keep = on & (np.hypot(s, t) <= radius)
            for R_0 in args.check_radii:
                if R_0 + r0 > 0.8 * radius:
                    continue
                full, part = average(s, t, w, S, on, g, R_0), average(s, t, w, S, keep, g, R_0)
                if not math.isclose(full, part, rel_tol=args.check_rtol):
                    raise ValueError(f"{name} step {step} R_0 = {R_0}: kept {part} != all {full}")
            for i in np.nonzero(keep)[0]:
                w_txt = "" if np.isnan(w[i]) else f"{w[i]:.6g}"
                lines.append(
                    f"{case},{level},{step},{s[i]:.6g},{t[i]:.6g},{w_txt},"
                    + ",".join(f"{v:.6g}" for v in S[i])
                )
                n_kept += 1
        digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        header.append(f"# {name}: {Path(path).name} sha256={digest} radius={radius} rows={n_kept}")
    cols = "case,level,step,s,t,w," + ",".join(COLUMNS)
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header + [cols] + lines) + "\n")
    print(f"{args.out_csv}: {len(lines)} rows")


if __name__ == "__main__":
    main()

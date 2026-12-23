"""Extract the nodal stress tensors within a sphere around the notch root from a converted FE CSV.

Usage:
    uv run python tools/fe_notched/extract_sphere.py OUT.csv CASE=FE_CSV:radius:scale ...

For every ``CASE=FE_CSV:radius:scale`` the centre is the node of largest ``S_yy`` in unit case
(step) 1, the notch root of the axial case; every node within ``radius`` mm of it is written
with its coordinates and the six stress components of every unit case, multiplied by ``scale``
(for ``flat_notch`` jobs ``WG/WNET`` turns the unit net stress into a unit gross stress). The
input of the Effective Critical Plane FE-consistency tests (tests/methods/test_ecp.py).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np

COMPONENTS = ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")


def sphere(fe_csv: Path, radius: float, scale: float):
    """Return the centre and the rows (node, step, x, y, z, six components) within ``radius``."""
    rows = []
    with open(fe_csv, encoding="utf-8") as fh:
        for row in csv.DictReader(line for line in fh if not line.startswith("#")):
            rows.append(row)
    step1 = [r for r in rows if int(r["step"]) == 1]
    root = max(step1, key=lambda r: float(r["S_yy"]))
    centre = np.array([float(root[k]) for k in ("x", "y", "z")])
    out = []
    for r in rows:
        x = np.array([float(r[k]) for k in ("x", "y", "z")])
        if np.linalg.norm(x - centre) <= radius:
            values = [float(r[k]) * scale for k in COMPONENTS]
            out.append((int(r["node_id"]), int(r["step"]), *x, *values))
    out.sort(key=lambda t: (t[1], t[0]))
    return centre, out


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    parser.add_argument("cases", nargs="+", help="CASE=FE_CSV:radius:scale")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    header = [
        "# Nodal stress tensors per unit nominal stress (MPa/MPa) within a sphere around the notch",
        "# root (node of largest S_yy in step 1), coordinates in mm; written by",
        "# tools/fe_notched/extract_sphere.py from:",
    ]
    lines = []
    for spec in args.cases:
        case, rest = spec.split("=", 1)
        path, radius, scale = rest.rsplit(":", 2)
        centre, rows = sphere(Path(path), float(radius), float(scale))
        digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        header.append(
            f"# {case}: {Path(path).name} sha256={digest} centre=({centre[0]:g}, {centre[1]:g}, "
            f"{centre[2]:g}) radius={radius} scale={scale}"
        )
        lines += [f"{case}," + ",".join(f"{v:.9g}" for v in row) for row in rows]
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header + ["case,node_id,step,x,y,z," + ",".join(COMPONENTS)] + lines))
        fh.write("\n")
    print(f"{args.out_csv}: {len(lines)} rows")


if __name__ == "__main__":
    main()

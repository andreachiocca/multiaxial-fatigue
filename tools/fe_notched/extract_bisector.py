"""Extract the maximum principal stress along a notch bisector from a converted FE CSV.

Usage:
    uv run python tools/fe_notched/extract_bisector.py OUT.csv CASE=FE_CSV:x0:y0:z0:scale[:dir] ...

For every ``CASE=FE_CSV:x0:y0:z0:scale`` the nodes on the line ``y = y0, z = z0, x >= x0`` (the
bisector of the flat specimens of ``flat_notch.mac``, root at ``x0``) are sorted by ``x``; the
maximum principal stress of each node is multiplied by ``scale`` (for ``flat_notch`` jobs,
``WG/WNET`` turns the unit net stress into a unit gross stress) and written with
``r = x - x0``. With ``dir = -1`` the line runs towards smaller ``x`` and ``r = x0 - x`` (the
radial bisector of ``notched_bar.mac``, root at ``x0 = DN/2`` on the axis ``y = z = 0``). Only
nodes of unit case (step) 1 (axial) are read.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np


def bisector(
    fe_csv: Path,
    x0: float,
    y0: float,
    z0: float,
    scale: float,
    tol: float = 1e-6,
    direction: int = 1,
):
    """Return (r, sigma_1) on the line y = y0, z = z0, direction (x - x0) >= 0 of step 1."""
    rows = []
    with open(fe_csv, encoding="utf-8") as fh:
        reader = csv.DictReader(line for line in fh if not line.startswith("#"))
        for row in reader:
            if int(row["step"]) != 1:
                continue
            x, y, z = float(row["x"]), float(row["y"]), float(row["z"])
            if abs(y - y0) > tol or abs(z - z0) > tol or direction * (x - x0) < -tol:
                continue
            s = {k: float(row[k]) for k in ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")}
            T = np.array(
                [
                    [s["S_xx"], s["S_xy"], s["S_xz"]],
                    [s["S_xy"], s["S_yy"], s["S_yz"]],
                    [s["S_xz"], s["S_yz"], s["S_zz"]],
                ]
            )
            rows.append((direction * (x - x0), float(np.linalg.eigvalsh(T)[-1]) * scale))
    rows.sort()
    if not rows or abs(rows[0][0]) > tol:
        raise ValueError(f"{fe_csv}: no node at the notch root ({x0}, {y0}, {z0})")
    return [max(r, 0.0) for r, _ in rows], [s for _, s in rows]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    parser.add_argument("cases", nargs="+", help="CASE=FE_CSV:x0:y0:z0:scale[:direction]")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    lines = []
    header = [
        "# Maximum principal stress along the notch bisector per unit nominal stress (MPa/MPa): the",
        "# FE unit case times scale (flat_notch: WG/WNET gives the gross stress; notched_bar: net),",
        "# r from the notch root (mm); written by tools/fe_notched/extract_bisector.py from:",
    ]
    for spec in args.cases:
        case, rest = spec.split("=", 1)
        parts = rest.split(":")
        direction = int(parts.pop()) if len(parts) == 6 else 1
        path, x0, y0, z0, scale = parts
        r, s1 = bisector(
            Path(path), float(x0), float(y0), float(z0), float(scale), direction=direction
        )
        digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        header.append(
            f"# {case}: {Path(path).name} sha256={digest} root=({x0}, {y0}, {z0}) scale={scale}"
            + (f" direction={direction}" if direction != 1 else "")
        )
        lines += [f"{case},{ri:.6g},{si:.6g}" for ri, si in zip(r, s1)]
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header + ["case,r,sigma_1"] + lines) + "\n")
    print(f"{args.out_csv}: {len(lines)} points")


if __name__ == "__main__":
    main()

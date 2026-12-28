"""Extract the element tensors around the notch root of 2D axisymmetric jobs (ECP circle average).

Usage:
    uv run python tools/fe_notched/extract_axi_elements.py OUT.csv CASE=ELEMENTS_CSV ... [--radius R]

``ELEMENTS_CSV`` is the converted element table ``<job>_elements.csv`` of a ``notched_bar_axi``
job (PLANE183, axisymmetric with torsion; ``x`` radius, ``y`` axis, notch root at
``(DN/2, 0)``; step 1 unit axial net stress, step 2 unit torsion net shear). For every element
whose centroid lies within ``radius`` of the root the tool writes the centroid, the meridional
area ``A = VOLU / (2 pi x_c)`` (``VOLU`` is the volume of the 360 deg ring) and the element-average
stresses: ``S_xx, S_yy, S_zz, S_xy`` of step 1 (the other components are zero) and
``T_yz, T_xz`` of step 2 (the only non-zero components under torsion). The circle of radius
``r_c`` in the meridional plane is the control area of the 2D axisymmetric ECP (Chiocca et al.
2025); the area weights make the mean independent of the local element size.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
from pathlib import Path

AXIAL = ("S_xx", "S_yy", "S_zz", "S_xy")
TORSION = ("S_yz", "S_xz")


def read_cases(path: Path) -> dict[str, dict[str, str]]:
    with open(path, encoding="utf-8") as fh:
        return {r["case"]: r for r in csv.DictReader(l for l in fh if not l.startswith("#"))}


def elements(path: Path, x0: float, radius: float, tol: float = 1e-9) -> list[list[float]]:
    """Rows ``[elem_id, x, y, area, S_xx, S_yy, S_zz, S_xy, T_yz, T_xz]`` near the root."""
    by_id: dict[int, dict] = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(line for line in fh if not line.startswith("#")):
            x, y = float(r["x"]), float(r["y"])
            if math.hypot(x - x0, y) > radius:
                continue
            e = by_id.setdefault(int(r["elem_id"]), dict(x=x, y=y, volume=float(r["volume"])))
            step = int(r["step"])
            if step == 1:
                e["axial"] = [float(r[k]) for k in AXIAL]
                if abs(float(r["S_yz"])) > tol or abs(float(r["S_xz"])) > tol:
                    raise ValueError(
                        f"{path.name} element {r['elem_id']}: shear out of plane in step 1"
                    )
            elif step == 2:
                e["torsion"] = [float(r[k]) for k in TORSION]
    out = []
    for eid in sorted(by_id):
        e = by_id[eid]
        if "axial" not in e or "torsion" not in e:
            raise ValueError(f"{path.name} element {eid}: missing a step")
        area = e["volume"] / (2 * math.pi * e["x"])
        out.append([eid, e["x"], e["y"], area, *e["axial"], *e["torsion"]])
    return out


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    parser.add_argument("cases", nargs="+", help="CASE=ELEMENTS_CSV (CASE as in cases.csv)")
    parser.add_argument("--radius", type=float, default=0.5, help="kept radius from the root, mm")
    parser.add_argument("--cases-csv", type=Path, default=Path(__file__).with_name("cases.csv"))
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    geometry = read_cases(args.cases_csv)
    header = [
        "# Element-average stresses of 2D axisymmetric jobs (tools/fe_notched notched_bar_axi,",
        "# PLANE183 with torsion, linear elastic, ANSYS 2025 R2, run by the maintainer), per unit",
        "# nominal net load: S_* of step 1 (axial), T_yz, T_xz of step 2 (torsion), MPa/MPa; x radius,",
        "# y axis (mm); area = VOLU/(2 pi x) (mm^2); elements within the radius given of the root",
        "# (DN/2, 0); written by tools/fe_notched/extract_axi_elements.py from:",
    ]
    lines = []
    for spec in args.cases:
        name, path = spec.split("=", 1)
        case = name.rsplit("_L", 1)[0] if name[-3:-1] == "_L" else name
        x0 = float(geometry[case]["DN"]) / 2
        rows = elements(Path(path), x0, args.radius)
        digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        header.append(
            f"# {name}: {Path(path).name} sha256={digest} radius={args.radius} rows={len(rows)}"
        )
        lines += [f"{name}," + ",".join(f"{v:.7g}" for v in r) for r in rows]
    cols = "case,elem_id,x,y,area," + ",".join(AXIAL) + ",T_yz,T_xz"
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header + [cols] + lines) + "\n")
    print(f"{args.out_csv}: {len(lines)} rows")


if __name__ == "__main__":
    main()

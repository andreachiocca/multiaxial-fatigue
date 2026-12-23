"""Extract the stress tensor of each unit case along a notch bisector from an ANSYS path listing.

Usage:
    uv run python tools/fe_notched/extract_bisector_tensors.py OUT.csv CASE=PATH_RESULT[:steps] ...

``PATH_RESULT`` is the ``path_result.txt`` written by the ``notched_bar`` macro
(``tools/fe_notched/macros``): for every load step, the PRPATH listing of ``SX SY SZ SXY SYZ SXZ``
on the path ``BISECT`` from the notch root ``(DN/2, 0, 0)`` to the bar axis ``(0, 0, 0)``. The
path coordinate ``S`` is the distance ``r`` from the root. The listing interpolates the nodal
(averaged) stresses with the element shape functions, so it carries the midside nodes that the
corner-node FE CSV lacks. ``steps`` is a ``+``-separated list of the load steps to keep (default
``1+2``: unit axial and unit torsion of ``notched_bar``). Components are in the global frame
(``y`` is the bar axis), per unit nominal net stress of the step.
"""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path

COMPONENTS = ("SX", "SY", "SZ", "SXY", "SYZ", "SXZ")
CSV_NAMES = ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")
_NUMBER = re.compile(r"^[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?$")


def path_tensors(path_result: Path) -> dict[int, list[tuple[float, ...]]]:
    """Return ``{step: [(r, S_xx, S_yy, S_zz, S_xy, S_yz, S_xz), ...]}`` from a path listing.

    The macro loops ``SET,IS`` / ``PRPATH,SX,..,SXZ`` / ``PRPATH,S1,S3`` over the load steps and
    ANSYS echoes the ``SET`` of the first step only, so the step is the ordinal of the
    component group: a group of ``SX..SXZ`` pages ends at the next ``S1 S3`` listing.
    """
    out: dict[int, dict[float, tuple[float, ...]]] = {}
    step = 0
    in_table = False
    group_open = False
    for line in path_result.read_text(encoding="utf-8", errors="replace").splitlines():
        tokens = line.split()
        if tokens and tokens[0] == "S" and len(tokens) > 1:
            in_table = tuple(tokens[1:]) == COMPONENTS
            if in_table and not group_open:
                step += 1
                group_open = True
            elif not in_table:
                group_open = False
            continue
        if not in_table:
            continue
        if len(tokens) == 7 and all(_NUMBER.match(t) for t in tokens):
            values = tuple(float(t) for t in tokens)
            out.setdefault(step, {})[values[0]] = values
        elif tokens:
            in_table = False
    if not out:
        raise ValueError(f"{path_result}: no SX..SXZ path table found")
    return {k: [v[r] for r in sorted(v)] for k, v in out.items()}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_csv", type=Path)
    parser.add_argument("cases", nargs="+", help="CASE=PATH_RESULT[:steps], steps like 1+2")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    header = [
        "# Stress tensor of each unit case along the notch bisector (MPa per MPa of nominal net",
        "# stress), global frame (y = bar axis), r from the notch root (mm); written by",
        "# tools/fe_notched/extract_bisector_tensors.py from the ANSYS path listings:",
    ]
    lines = []
    for spec in args.cases:
        case, rest = spec.split("=", 1)
        path, steps = rest, ""
        head, sep, tail = rest.rpartition(":")
        if sep and re.fullmatch(r"\d+(\+\d+)*", tail):
            path, steps = head, tail
        keep = [int(s) for s in (steps or "1+2").split("+")]
        tables = path_tensors(Path(path))
        digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        header.append(
            f"# {case}: {Path(path).parent.name}/{Path(path).name} sha256={digest} steps={'+'.join(map(str, keep))}"
        )
        for step in keep:
            if step not in tables:
                raise ValueError(f"{path}: load step {step} missing")
            for row in tables[step]:
                lines.append(f"{case},{step}," + ",".join(f"{v:.6g}" for v in row))
    with open(args.out_csv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header + ["case,step,r," + ",".join(CSV_NAMES)] + lines) + "\n")
    print(f"{args.out_csv}: {len(lines)} points")


if __name__ == "__main__":
    main()

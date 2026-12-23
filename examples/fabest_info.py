"""Value of the FABEST supporting information for the fatigue predictions of 42CrMo4 +QT.

Implements the protocol registered in `docs/research/fabest-info-protocol.md` (P1, information
ladder). The FABEST participant workbook is read as data only (openpyxl, read-only, no macros).

Usage:
    uv run python examples/fabest_info.py --inventory           # tidy tables, no model
    uv run python examples/fabest_info.py <pipeline_results_dir>  # full run (registered)
    uv run python examples/fabest_info.py --check

Part B (primary): leave-one-series-out prediction of the unnotched axial series. Baseline: one
Basquin curve, ln sigma_ar = a + b ln N, of the Goodman amplitude sigma_ar = sigma_a /
(1 - sigma_m / S_u) (no correction for sigma_m <= 0), fitted on the other series. Grey box: the
same curve plus an additive shift x_s' beta of the series intercept, learned by an empirical
Bayes (ridge) regression of the series intercepts on series features. Rungs add feature groups
in a fixed order. Black box: gradient boosting on all features (a bound, not a model).

Part A (multiaxial): the PBS tube tests of the frozen v15b cohort. Baselines are the per-test
load errors of the pipeline run; the extra information is the production lot and the test
frequency.

Error: e_L = ln(sigma_eq / sigma_fit(N_exp)) as in the library (positive: the test was
stronger than the curve).
"""

from __future__ import annotations

import argparse
import hashlib
import math
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

SOURCE = REPO_ROOT / "Experimental_Data" / "sources" / "FABEST" / "FAB_v20261014.xlsm"
SOURCE_SHA256 = "720f637f5a1c74f579c62197137db54d0d2a495d6efdc607ddc4548a7d4cefff"
OUT_DIR = REPO_ROOT / "examples" / "data" / "fabest_info"
PROTOCOL = REPO_ROOT / "docs" / "research" / "fabest-info-protocol.md"

S_U = 1110.85  # MPa, mean of the four PBS tensile tests (sheet "Tensile test", averaged)
N_MIN = 1.0e3  # cycles: failures below are quasi-static and left out
BAD_COMMENT = re.compile(r"mistake|grip", re.IGNORECASE)


# =========================================================================== reading
def _rows(wb, name: str) -> list[tuple]:
    return [tuple(r) for r in wb[name].iter_rows(values_only=True)]


def _num(v) -> float:
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return float(v)
    if isinstance(v, str):
        try:
            return float(v.replace(",", "."))
        except ValueError:
            return float("nan")
    return float("nan")


def _curve(v) -> str | None:
    """Curve name from a cell: 'FAB045', 45 or '45' -> 'FAB045'."""
    if v is None:
        return None
    s = str(v).strip()
    m = re.fullmatch(r"(?:FAB)?0*(\d{1,3})(?:\.0)?", s)
    return f"FAB{int(m.group(1)):03d}" if m else s


def curve_points(rows: list[tuple], curve: str) -> list[dict]:
    """Test points of one FAB curve sheet (failures and run-outs, as reported)."""
    two = rows[0][11] == "load channel No. 2"
    ch1 = rows[1][7]
    n_end, n_break, status, comment = (15, 16, 17, 18) if two else (11, 12, 13, 14)
    out = []
    for r in rows[3:]:
        pid = r[5] if len(r) > 5 else None
        if not isinstance(pid, str) or not pid.startswith(curve + "_"):
            if pid is None and out:
                break
            continue
        if pid.endswith("_Rm") or not isinstance(r[7], (int, float)):
            continue
        st = r[status]
        if st is None and r[n_end] is None and r[n_break] is None:
            continue  # empty placeholder row (no load result, no cycles)
        if st not in ("finished", "interrupted"):
            raise ValueError(f"{pid}: unknown status {st!r}")
        finished = st == "finished"
        N = r[n_break] if finished and isinstance(r[n_break], (int, float)) else r[n_end]
        p = dict(
            series=curve,
            point=pid,
            specimen=pid[len(curve) + 1 :],
            channel1=ch1,
            amp1=float(r[7]),
            mean1=_num(r[8]) if r[8] is not None else 0.0,
            freq=_num(r[9]),
            amp2=float(r[11]) if two else 0.0,
            mean2=(_num(r[12]) if r[12] is not None else 0.0) if two else 0.0,
            phase2=(_num(r[14]) if r[14] is not None else 0.0) if two else 0.0,
            N=_num(N),
            failure=finished,
            comment=(r[comment] or "") if len(r) > comment else "",
        )
        out.append(p)
    return out


def specimen_key(series: str, mark) -> str:
    """Specimen key shared by test points and measurements: 'FAB045', '45-8' -> 'FAB045:8'.

    A trailing letter of a retest (8B, 24B, 33C) is kept apart: the retest is another test of the
    same specimen, so its key is that of the specimen ('FAB110:24').
    """
    s = str(mark).strip()
    s = re.sub(r"\s*\(.*\)$", "", s)  # '6 (crack)' -> '6'
    s = re.sub(r"^\d+-0*", "", s) if re.match(r"^\d+-\d+", s) else s  # PSI '45-08' -> '8'
    s = re.sub(r"^[A-Z]\d{2}-0*", "", s)  # PBS 'A37-02B' -> '2B'
    s = re.sub(r"^[SC](?=\d)", "", s)  # TUO 'S4', CTU 'C14' -> '4', '14'
    s = re.sub(r"[A-Z]$", "", s.upper()).lstrip("0") or "0"
    return f"{series}:{s}"


@dataclass
class Fabest:
    tests: pd.DataFrame
    series: pd.DataFrame
    roughness: pd.DataFrame
    rstress: pd.DataFrame
    hardness: pd.DataFrame
    production: pd.DataFrame
    tensile: pd.DataFrame
    sheets: list[str]


def read_master_index(rows: list[tuple]) -> pd.DataFrame:
    hdr = next(i for i, r in enumerate(rows) if len(r) > 11 and r[11] == "Curve ID")
    if rows[hdr][1] != "Manufacturer":
        raise ValueError("Master Index: unexpected layout")
    names = dict(
        manufacturer=1, sponsor=2, made=3, finish=4, drawing=5, position=6, type=7, d_min=8,
        d_in=9, l_crit=10, curve=11, lab=12, load_case=13, control=14, machine=15,
        experimenter=16, R=17, n_points=18, has_Ra=19, has_HV=20, has_RS=21, has_process=22,
    )  # fmt: skip
    out = []
    for r in rows[hdr + 1 :]:
        c = r[11] if len(r) > 11 else None
        if not (isinstance(c, str) and c.startswith("FAB")):
            continue
        out.append({k: r[i] if i < len(r) else None for k, i in names.items()})
    df = pd.DataFrame(out)
    for k in ("d_min", "d_in", "l_crit", "R", "n_points"):
        df[k] = df[k].map(_num)
    for k in ("has_Ra", "has_HV", "has_RS", "has_process"):
        df[k] = df[k].map(lambda v: v == "Yes")
    return df.rename(columns={"curve": "series"})


CSV_FIELDS = (
    "SPECIMEN", "SP_V1", "SP_V2", "SP_V3", "SP_ORIENT", "SP_LOADS", "C_COMMENT", "TREAT_S1",
    "TS1_COMMENT", "TREAT_S2", "TS2_COMMENT", "LD1_V2", "LD1_V3", "END", "END_PAR",
)  # fmt: skip


def read_csv_sheet(rows: list[tuple]) -> pd.DataFrame:
    """Per-curve header fields of the FinLiv 'csv' sheet (one column per curve)."""
    by_code = {r[1]: r for r in rows if len(r) > 1 and isinstance(r[1], str)}
    ids = by_code["CURVE_ID"]
    out = []
    for j in range(2, len(ids)):
        if not isinstance(ids[j], (int, float)):
            continue
        rec = dict(series=f"FAB{int(ids[j]):03d}")
        for f in CSV_FIELDS:
            v = by_code[f][j] if f in by_code and j < len(by_code[f]) else None
            rec[f"csv_{f}"] = v
        out.append(rec)
    return pd.DataFrame(out)


def read_roughness(rows: list[tuple]) -> pd.DataFrame:
    hdr = next(i for i, r in enumerate(rows) if r and r[0] == "Curve ID")
    if not str(rows[hdr][4]).startswith("Ra"):
        raise ValueError("Roughness: unexpected layout")
    out, curve, spec = [], None, None
    for r in rows[hdr + 1 :]:
        if not r or all(v is None for v in r[:7]):
            continue
        if r[0] is not None:
            curve, spec = _curve(r[0]), None
        if r[1] is not None:
            spec = r[1]
        ra = _num(r[4])
        if not math.isfinite(ra):
            continue
        loc = str(r[2] if r[2] is not None else "")
        out.append(
            dict(
                series=curve,
                specimen=str(spec),
                key=specimen_key(curve, spec),
                location=loc,
                cutoff_mm=_num(r[3]),
                Ra_um=ra,
                Rz_um=_num(r[5]),
                RSm_um=_num(r[6]),
                inner=("inner" in loc.lower()),
                notch_root=("notch" in loc.lower()),
            )
        )
    return pd.DataFrame(out)


def read_residual_stress(rows: list[tuple]) -> pd.DataFrame:
    hdr = next(i for i, r in enumerate(rows) if r and r[0] == "Series")
    out, series_cell, spec, pre_s, pre_n = [], None, None, None, None
    for r in rows[hdr + 1 :]:
        if not r or all(v is None for v in r[:8]):
            continue
        if r[0] is not None:
            series_cell, spec = str(r[0]), None
        if r[1] is not None:
            spec, pre_s, pre_n = str(r[1]), _num(r[2]), _num(r[3])
        sig = _num(r[5])
        if not math.isfinite(sig):
            continue
        pos = str(r[4] if r[4] is not None else "")
        m = re.search(r"depth=(\d+)", pos)
        depth = float(m.group(1)) if m else 0.0
        # a cell such as 'FAB110 - FAB114' covers a range of curves: one shared measurement
        span = re.findall(r"FAB(\d{3})", series_cell)
        if len(span) == 2:
            lo, hi = int(span[0]), int(span[1])
            members = [f"FAB{k:03d}" for k in range(lo, hi + 1)]
        else:
            members = [_curve(series_cell)]
        for s in members:
            out.append(
                dict(
                    series=s,
                    shared=len(members) > 1,
                    specimen=spec,
                    key=specimen_key(s, spec) if len(members) == 1 else None,
                    pre_stress_MPa=pre_s if pre_s is not None else float("nan"),
                    pre_cycles=pre_n if pre_n is not None else float("nan"),
                    position=pos,
                    depth_um=depth,
                    surface=depth == 0.0,
                    sigma_ax_MPa=sig,
                    sigma_ax_unc_MPa=_num(r[6]),
                    sigma_tg_MPa=_num(r[7]),
                    lab=r[11] if len(r) > 11 else None,
                )
            )
    return pd.DataFrame(out)


def read_hardness(rows: list[tuple]) -> pd.DataFrame:
    """Per-series HV10 means (CTU 'within central ... diameter'; TUO per face)."""
    out, curve = [], None
    for r in rows:
        if not r:
            continue
        for v in r[:3]:
            if isinstance(v, str):
                m = re.match(r"(CTU|TUO): (FAB\d{3})", v.strip())
                if m:
                    curve, lab = m.group(2), m.group(1)
        if curve and len(r) > 4 and isinstance(r[1], str) and isinstance(r[4], (int, float)):
            if r[1].startswith("within") or re.match(r"[SC]\d", r[1]):
                out.append(dict(series=curve, lab=lab, where=r[1], HV_mean=float(r[4])))
    return pd.DataFrame(out)


OUTER = "Outer surface of axisymmetric specimens"


def read_production(rows: list[tuple]) -> pd.DataFrame:
    """Turning parameters of the outer surface, one row per listed curve group."""
    h = next(i for i, r in enumerate(rows) if len(r) > 1 and r[1] == OUTER)
    head = rows[h]
    out = []
    labels = {
        "Rotation speed": "rpm",
        "Cutting speed at minimum diameter": "vc_m_min",
        "Feed rate": "feed_mm_rev",
        "Cooling fluid during last cuts": "cooling_last",
        "Cutter nose radius [mm]": "nose_radius_mm",
        "Last cut height": "last_cut_mm",
    }
    data = {r[1]: r for r in rows[h + 1 : h + 16] if len(r) > 1 and isinstance(r[1], str)}
    for j in range(3, len(head)):
        if head[j] is None:
            continue
        group = str(head[j])
        curves = re.findall(r"FAB\d{3}|FAB0[67]X", group)
        rng = re.match(r"(FAB\d{3})-(\d{3})", group)
        if rng:
            lo, hi = int(rng.group(1)[3:]), int(rng.group(2))
            curves = [f"FAB{k:03d}" for k in range(lo, hi + 1)]
        expanded = []
        for c in curves:
            if c == "FAB06X":
                expanded += ["FAB060", "FAB062", "FAB064", "FAB065"]
            elif c == "FAB07X":
                expanded += ["FAB070", "FAB072", "FAB074", "FAB075"]
            else:
                expanded.append(c)
        rec = dict(group=group)
        for lab, key in labels.items():
            v = data[lab][j] if lab in data and j < len(data[lab]) else None
            rec[key] = v if key == "cooling_last" else _num(v)
        for c in expanded:
            out.append(dict(series=c, **rec))
    return pd.DataFrame(out)


def read_tensile(rows: list[tuple]) -> pd.DataFrame:
    hdr = next(i for i, r in enumerate(rows) if r and r[0] == "Specimen ID")
    out = []
    for r in rows[hdr + 1 :]:
        if not r or r[0] is None:
            break
        out.append(dict(specimen=r[0], ReL=_num(r[2]), Rm=_num(r[3]), E=_num(r[5]), nu=_num(r[6])))
    return pd.DataFrame(out)


def read_fabest(path: Path = SOURCE) -> Fabest:
    """Tidy tables of the FABEST workbook (data only: read-only, values, no macros)."""
    import openpyxl

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True, keep_vba=False)
    names = list(wb.sheetnames)
    tests = []
    for name in names:
        if re.fullmatch(r"FAB\d{3}", name) and name != "FAB501":
            tests += curve_points(_rows(wb, name), name)
    tests = pd.DataFrame(tests)
    tests["key"] = [specimen_key(s, m) for s, m in zip(tests["series"], tests["specimen"])]
    series = read_master_index(_rows(wb, "Master Index")).merge(
        read_csv_sheet(_rows(wb, "csv")), on="series", how="left"
    )
    return Fabest(
        tests=tests,
        series=series,
        roughness=read_roughness(_rows(wb, "Roughness")),
        rstress=read_residual_stress(_rows(wb, "Residual stress")),
        hardness=read_hardness(_rows(wb, "CrossSec_Hardness")),
        production=read_production(_rows(wb, "Production")),
        tensile=read_tensile(_rows(wb, "Tensile test")),
        sheets=names,
    )


# =========================================================================== inventory
def specimen_family(row) -> str:
    t = str(row["type"]).lower()
    if "fretting" in t:
        return "fretting"
    if t.startswith("unnotched"):
        return "lcf" if row["control"] == "Strain" else "unnotched"
    if "notch" in t or "hole" in t:
        return "notched"
    if row["control"] == "Strain":
        return "lcf"
    return "unnotched"


def inventory(fb: Fabest) -> pd.DataFrame:
    """One row per curve: tests, failures, extra information and how it is resolved."""
    t = fb.tests
    rows = []
    for _, s in fb.series.iterrows():
        sid = s["series"]
        if sid not in set(t["series"]):
            continue
        ts = t[t["series"] == sid]
        keys = set(ts["key"])
        ra = fb.roughness[(fb.roughness["series"] == sid) & ~fb.roughness["inner"]]
        rs = fb.rstress[fb.rstress["series"] == sid]
        rows.append(
            dict(
                series=sid,
                family=specimen_family(s),
                load_case=s["load_case"],
                R=s["R"],
                lab=s["lab"],
                finish=s["finish"],
                type=s["type"],
                d_min=s["d_min"],
                position=s["position"],
                n_tests=len(ts),
                n_fail=int(ts["failure"].sum()),
                n_runout=int((~ts["failure"]).sum()),
                freq_min=ts["freq"].min(),
                freq_max=ts["freq"].max(),
                Ra_n=len(ra),
                Ra_specimens=ra["key"].nunique(),
                Ra_tests_linked=int(ts["key"].isin(set(ra["key"])).sum()),
                RS_n=len(rs),
                RS_shared=bool(rs["shared"].any()) if len(rs) else False,
                RS_tests_linked=int(ts["key"].isin(set(rs["key"].dropna())).sum()),
                HV_series=bool((fb.hardness["series"] == sid).any()),
                process=bool((fb.production["series"] == sid).any()),
                n_keys=len(keys),
            )
        )
    return pd.DataFrame(rows)


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _git_head() -> str | None:
    proc = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True
    )
    return proc.stdout.strip() or None


def write_inventory(fb: Fabest, out_dir: Path) -> pd.DataFrame:
    out_dir.mkdir(parents=True, exist_ok=True)
    inv = inventory(fb)
    inv.to_csv(out_dir / "inventory_series.csv", index=False, float_format="%.6g")
    return inv


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("pipeline", nargs="?", type=Path, help="pipeline results directory")
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--inventory", action="store_true", help="tidy tables only, no model")
    args = parser.parse_args(argv)
    fb = read_fabest(args.source)
    inv = write_inventory(fb, args.out_dir)
    if args.inventory:
        with pd.option_context("display.width", 250, "display.max_rows", 200):
            print(inv.to_string(index=False))
        return
    raise SystemExit("model run not implemented yet")


if __name__ == "__main__":
    main()

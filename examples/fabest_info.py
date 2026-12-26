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

Post hoc diagnostics (protocol amendments A1, A2): a black box with ln N and sigma_m/S_u only
(GBM_MS), the ladder on the R = -1 series only, an intercept-only reference (+B0) in part A,
and the black box without one feature group at a time (GBM-Gk).

Error: e_L = ln(sigma_eq / sigma_fit(N_exp)) as in the library (positive: the test was
stronger than the curve).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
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
BAD_COMMENT = re.compile(r"thread|grip|mistake|excluded", re.IGNORECASE)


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


# =========================================================================== part B: data
TAU = 0.05  # prior SD of a standardised coefficient (ln strength per feature SD)
N_BOOT = 2000
SEED = 0
MIN_GAIN = 0.005  # minimum RMS reduction that counts as a gain (decision rule)
PROXY = {"FAB060": "FAB047", "FAB070": "FAB045"}  # same turning set-up and tube drawing
GROUPS = {
    "G1": ("ln_d", "hollow", "dogbone"),
    "G2": ("ground", "polished", "offcentre"),
    "G3": ("ln_Ra",),
    "G4": ("rs_100",),
    "G5": ("ln_f", "end_drop"),
}
GROUP_NAMES = {
    "G1": "geometry",
    "G2": "process records",
    "G3": "roughness Ra",
    "G4": "residual stress",
    "G5": "test conditions",
}
LADDER = tuple((f"L{k}", tuple(GROUPS)[:k]) for k in range(len(GROUPS) + 1))
EXPECTED_SIGN = dict(
    ln_d=-1, hollow=0, dogbone=-1, ground=0, polished=+1, offcentre=0, ln_Ra=-1, rs_100=-1,
    ln_f=+1, end_drop=-1,
)  # fmt: skip


def axial_population(fb: Fabest) -> pd.DataFrame:
    """Failures of the unnotched axial series scored in part B, with sigma_ar and ln N."""
    s = fb.series.copy()
    s["family"] = s.apply(specimen_family, axis=1)
    ax = s[(s["family"] == "unnotched") & (s["load_case"] == "Axial")]
    t = fb.tests[fb.tests["series"].isin(set(ax["series"]))].copy()
    if set(t["channel1"]) != {"tension-compression"}:
        raise ValueError("part B: an axial series has another load channel")
    keep = t["failure"] & (t["N"] >= N_MIN) & ~t["comment"].str.contains(BAD_COMMENT)
    t = t[keep].copy()
    sa, sm = t["amp1"].to_numpy(float), t["mean1"].to_numpy(float)
    if np.any(sm >= S_U):
        raise ValueError("part B: a mean stress reaches S_u")
    t["sigma_ar"] = np.where(sm > 0, sa / (1.0 - sm / S_U), sa)
    t["y"] = np.log(t["sigma_ar"])
    t["lnN"] = np.log(t["N"])
    t["lab"] = t["series"].map(s.set_index("series")["lab"])
    return t.reset_index(drop=True)


def series_features(fb: Fabest, tests: pd.DataFrame) -> pd.DataFrame:
    """Series-level features of the protocol (NaN where no measurement and no proxy)."""
    meta = fb.series.set_index("series")
    ra = fb.roughness[~fb.roughness["inner"] & ~fb.roughness["notch_root"]]
    ra_mean = ra.groupby("series")["Ra_um"].mean()
    rs = fb.rstress[fb.rstress["surface"]]
    rs_mean = rs.groupby("series")["sigma_ax_MPa"].mean()
    ln_f = np.log(tests["freq"]).groupby(tests["series"]).mean()
    rows = []
    for sid in sorted(tests["series"].unique()):
        r = meta.loc[sid]
        typ = str(r["type"]).lower()
        src = PROXY.get(sid, sid)
        rows.append(
            dict(
                series=sid,
                lab=r["lab"],
                ln_d=math.log(float(r["d_min"]) / 8.0),
                hollow=float("hollow" in typ),
                dogbone=float("dog-bone" in typ),
                ground=float(r["finish"] == "Ground"),
                polished=float(r["finish"] == "Polished"),
                offcentre=float(r["position"] != "central"),
                ln_Ra=math.log(ra_mean[src]) if src in ra_mean.index else float("nan"),
                rs_100=rs_mean[src] / 100.0 if src in rs_mean.index else float("nan"),
                ln_f=float(ln_f[sid]),
                end_drop=float(r["csv_END"] == 7),
                Ra_source=src if src in ra_mean.index else "fold mean",
                RS_source=src if src in rs_mean.index else "fold mean",
            )
        )
    return pd.DataFrame(rows).set_index("series")


# =========================================================================== part B: model
def within_fit(y: np.ndarray, lnN: np.ndarray, sid: np.ndarray) -> dict:
    """OLS with series dummies: common slope b, intercepts c_s, within variance."""
    codes, uniq = pd.factorize(sid)
    n_s = np.bincount(codes).astype(float)
    ym = np.bincount(codes, y) / n_s
    xm = np.bincount(codes, lnN) / n_s
    dx, dy = lnN - xm[codes], y - ym[codes]
    b = float(np.sum(dx * dy) / np.sum(dx * dx))
    c = ym - b * xm
    resid = y - c[codes] - b * lnN
    dof = max(1, y.size - uniq.size - 1)
    return dict(b=b, c=pd.Series(c, index=uniq), n=pd.Series(n_s, index=uniq),
                s2e=float(np.sum(resid**2) / dof))  # fmt: skip


def intercept_model(c: np.ndarray, n_s: np.ndarray, s2e: float, X: np.ndarray, tau=TAU) -> dict:
    """Empirical-Bayes ridge of the series intercepts on standardised features."""
    S, p = X.shape
    D = np.column_stack([np.ones(S), X])
    prec = np.diag([0.0] + [1.0 / tau**2] * p)
    v_in = s2e / n_s
    su2 = max(0.0, float(np.var(c, ddof=1) - v_in.mean())) if S > 1 else 0.0
    for _ in range(200):
        w = 1.0 / (su2 + v_in)
        A = D.T @ (w[:, None] * D) + prec
        coef = np.linalg.solve(A, D.T @ (w * c))
        r = c - D @ coef
        p_eff = float(np.trace(D @ np.linalg.solve(A, D.T * w)))
        new = max(0.0, float(np.sum(r**2) / max(1.0, S - p_eff) - v_in.mean()))
        if abs(new - su2) < 1e-12:
            break
        su2 = new
    return dict(coef=coef, cov=np.linalg.inv(A), su2=su2, p_eff=p_eff)


def _standardise(F_train: pd.DataFrame, F_test: pd.DataFrame, cols) -> tuple:
    """Impute with the training mean, then standardise with training mean and SD."""
    if not cols:
        return np.zeros((len(F_train), 0)), np.zeros((len(F_test), 0)), [], []
    tr = F_train[list(cols)].astype(float)
    mu = tr.mean()
    tr = tr.fillna(mu)
    te = F_test[list(cols)].astype(float).fillna(mu)
    sd = tr.std(ddof=0).replace(0.0, np.inf)
    return ((tr - mu) / sd).to_numpy(), ((te - mu) / sd).to_numpy(), mu, sd


def grey_box_predict(train: pd.DataFrame, test: pd.DataFrame, F: pd.DataFrame, cols) -> tuple:
    """Fit on the training tests, predict y of the test tests; returns (pred, fit info)."""
    wf = within_fit(train["y"].to_numpy(), train["lnN"].to_numpy(), train["series"].to_numpy())
    s_tr = list(wf["c"].index)
    s_te = sorted(test["series"].unique())
    Xtr, Xte, mu, sd = _standardise(F.loc[s_tr], F.loc[s_te], cols)
    im = intercept_model(wf["c"].to_numpy(), wf["n"].to_numpy(), wf["s2e"], Xtr)
    icpt = pd.Series(im["coef"][0] + Xte @ im["coef"][1:], index=s_te)
    pred = icpt.loc[test["series"]].to_numpy() + wf["b"] * test["lnN"].to_numpy()
    return pred, dict(wf=wf, im=im, mu=mu, sd=sd, cols=list(cols))


def gbm_predict(
    train: pd.DataFrame,
    test: pd.DataFrame,
    F: pd.DataFrame,
    features: bool = True,
    drop: tuple[str, ...] = (),
) -> np.ndarray:
    """Black-box bound: gradient boosting on ln N, sigma_m/S_u and all features.

    With ``features=False`` only ln N and sigma_m/S_u are inputs (amendment A1, B-MS); ``drop``
    removes feature groups (amendment A2).
    """
    from sklearn.ensemble import GradientBoostingRegressor

    cols = [c for g, cs in GROUPS.items() if g not in drop for c in cs] if features else []

    def design(t):
        X = F.loc[t["series"], cols].reset_index(drop=True).astype(float)
        if "ln_f" in cols:
            X["ln_f"] = np.log(t["freq"].to_numpy(float))  # per test
        X.insert(0, "sm_su", t["mean1"].to_numpy(float) / S_U)
        X.insert(0, "lnN", t["lnN"].to_numpy(float))
        return X

    Xtr, Xte = design(train), design(test)
    med = Xtr.median()
    model = GradientBoostingRegressor(
        n_estimators=300, max_depth=2, learning_rate=0.05, subsample=0.8, random_state=0
    )
    model.fit(Xtr.fillna(med), train["y"].to_numpy())
    return model.predict(Xte.fillna(med))


def model_specs() -> dict[str, tuple[str, ...]]:
    """Every grey-box variant: ladder rungs, single groups, full minus one group."""
    specs = {name: groups for name, groups in LADDER}
    for g in GROUPS:
        specs[f"L0+{g}"] = (g,)
        specs[f"L5-{g}"] = tuple(h for h in GROUPS if h != g)
    return specs


def _cols(groups) -> list[str]:
    return [c for g in groups for c in GROUPS[g]]


def floor_errors(tests: pd.DataFrame) -> np.ndarray:
    """Each failure predicted from the other failures of its series (common slope)."""
    wf = within_fit(tests["y"].to_numpy(), tests["lnN"].to_numpy(), tests["series"].to_numpy())
    u = tests["y"].to_numpy() - wf["b"] * tests["lnN"].to_numpy()
    out = np.full(len(tests), np.nan)
    for sid, idx in tests.groupby("series").indices.items():
        if idx.size < 2:
            continue
        tot = u[idx].sum()
        out[idx] = u[idx] - (tot - u[idx]) / (idx.size - 1)
    return out


def cross_validate(tests: pd.DataFrame, F: pd.DataFrame, by: str = "series", gbm=True):
    """Out-of-fold e_L of every model, leaving out whole series (or labs)."""
    specs = model_specs()
    err = {name: np.full(len(tests), np.nan) for name in specs}
    if gbm:
        err["GBM"] = np.full(len(tests), np.nan)
        err["GBM_MS"] = np.full(len(tests), np.nan)  # post hoc (A1)
        for g in GROUPS:
            err[f"GBM-{g}"] = np.full(len(tests), np.nan)  # post hoc (A2)
    for _, idx in tests.groupby(by).indices.items():
        test = tests.iloc[idx]
        train = tests.drop(index=tests.index[idx])
        for name, groups in specs.items():
            pred, _ = grey_box_predict(train, test, F, _cols(groups))
            err[name][idx] = test["y"].to_numpy() - pred
        if gbm:
            err["GBM"][idx] = test["y"].to_numpy() - gbm_predict(train, test, F)
            err["GBM_MS"][idx] = test["y"].to_numpy() - gbm_predict(train, test, F, False)
            for g in GROUPS:
                err[f"GBM-{g}"][idx] = test["y"].to_numpy() - gbm_predict(train, test, F, drop=(g,))
    err["FLOOR"] = floor_errors(tests)
    return pd.DataFrame(err, index=tests.index)


# =========================================================================== statistics
def rms(x) -> float:
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.sqrt(np.mean(x * x))) if x.size else float("nan")


def cluster_boot(err: pd.DataFrame, clusters: np.ndarray, seed=SEED) -> dict[str, np.ndarray]:
    """Bootstrap MSE of every column, resampling whole clusters (series)."""
    codes, uniq = pd.factorize(clusters)
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, uniq.size, size=(N_BOOT, uniq.size))
    weight = np.stack([np.bincount(d, minlength=uniq.size) for d in draws])  # N_BOOT x S
    out = {}
    for col in err.columns:
        e = err[col].to_numpy(float)
        ok = np.isfinite(e)
        sse = np.bincount(codes[ok], e[ok] ** 2, minlength=uniq.size)
        n = np.bincount(codes[ok], minlength=uniq.size).astype(float)
        out[col] = (weight @ sse) / (weight @ n)
    return out


def _ci(x: np.ndarray) -> tuple[float, float]:
    return float(np.quantile(x, 0.025)), float(np.quantile(x, 0.975))


def series_balanced_rms(e: np.ndarray, clusters: np.ndarray) -> float:
    df = pd.DataFrame(dict(e2=np.asarray(e, float) ** 2, s=clusters)).dropna()
    return float(np.sqrt(df.groupby("s")["e2"].mean().mean()))


def ladder_table(err: pd.DataFrame, clusters: np.ndarray) -> pd.DataFrame:
    """RMS with CI of every model, paired differences to the previous rung and to L0."""
    boot = cluster_boot(err, clusters)
    mse = {c: float(np.nanmean(err[c].to_numpy() ** 2)) for c in err.columns}
    floor, l0 = mse["FLOOR"], mse["L0"]
    rows, prev = [], None
    order = [n for n, _ in LADDER] + [c for c in err.columns if c not in dict(LADDER)]
    for name in order:
        r = math.sqrt(mse[name])
        lo, hi = _ci(np.sqrt(boot[name]))
        row = dict(model=name, n=int(err[name].notna().sum()), rms=r, rms_lo=lo, rms_hi=hi,
                   rms_series=series_balanced_rms(err[name], clusters),
                   between_explained=(l0 - mse[name]) / (l0 - floor) if l0 > floor else np.nan)  # fmt: skip
        d0 = np.sqrt(boot[name]) - np.sqrt(boot["L0"])
        row.update(d_L0=r - math.sqrt(l0), d_L0_lo=_ci(d0)[0], d_L0_hi=_ci(d0)[1])
        ref = prev if name in dict(LADDER) else None
        if ref is not None:
            dp = np.sqrt(boot[name]) - np.sqrt(boot[ref])
            row.update(prev=ref, d_prev=r - math.sqrt(mse[ref]), d_prev_lo=_ci(dp)[0],
                       d_prev_hi=_ci(dp)[1])  # fmt: skip
            row["helps"] = bool(row["d_prev"] < -MIN_GAIN and row["d_prev_hi"] < 0)
        if name == "L5":
            row["L5_vs_L0_helps"] = bool(row["d_L0"] < -MIN_GAIN and row["d_L0_hi"] < 0)
        if name in dict(LADDER):
            prev = name
        rows.append(row)
    return pd.DataFrame(rows)


def coefficient_table(tests: pd.DataFrame, F: pd.DataFrame, groups) -> pd.DataFrame:
    """Posterior mean and SD of the coefficients, fitted on all series."""
    cols = _cols(groups)
    _, info = grey_box_predict(tests, tests.iloc[:1], F, cols)
    im, sd = info["im"], info["sd"]
    rows = []
    for k, c in enumerate(cols):
        z_mean, z_sd = im["coef"][k + 1], math.sqrt(im["cov"][k + 1, k + 1])
        scale = sd[c] if np.isfinite(sd[c]) else float("nan")
        rows.append(dict(feature=c, group=next(g for g in GROUPS if c in GROUPS[g]),
                         beta_std=z_mean, beta_std_sd=z_sd, feature_sd=scale,
                         beta=z_mean / scale, beta_sd=z_sd / scale,
                         expected_sign=EXPECTED_SIGN[c],
                         sign_agrees=(EXPECTED_SIGN[c] == 0) or (np.sign(z_mean) == EXPECTED_SIGN[c])))  # fmt: skip
    rows.append(dict(feature="(b, common slope)", beta=info["wf"]["b"]))
    rows.append(dict(feature="(sigma_u, between series)", beta=math.sqrt(im["su2"])))
    rows.append(dict(feature="(sigma_e, within series)", beta=math.sqrt(info["wf"]["s2e"])))
    return pd.DataFrame(rows)


# =========================================================================== part B: within
def within_series(fb: Fabest, tests: pd.DataFrame, floor: np.ndarray) -> pd.DataFrame:
    """Per-specimen Ra and residual stress against the within-series residual."""
    ra = fb.roughness[~fb.roughness["inner"] & ~fb.roughness["notch_root"]]
    rs = fb.rstress[fb.rstress["surface"] & fb.rstress["key"].notna()]
    feats = dict(
        ln_Ra=np.log(ra.groupby("key")["Ra_um"].mean()),
        rs_100=rs.groupby("key")["sigma_ax_MPa"].mean() / 100.0,
    )
    rows = []
    for name, z_of in feats.items():
        d = tests.assign(r=floor, z=tests["key"].map(z_of)).dropna(subset=["r", "z"])
        d = d[d.groupby("series")["z"].transform("size") >= 5].copy()
        if d.empty:
            continue
        for v in ("r", "z"):
            d[v] = d[v] - d.groupby("series")[v].transform("mean")
        series = sorted(d["series"].unique())

        def slope(sub):
            zz = float(np.sum(sub["z"] ** 2))
            return float(np.sum(sub["z"] * sub["r"]) / zz) if zz > 0 else 0.0

        gamma = slope(d)
        pred = np.zeros(len(d))
        for s in series:
            m = (d["series"] == s).to_numpy()
            pred[m] = slope(d[~m]) * d.loc[m, "z"].to_numpy()
        e = pd.DataFrame(dict(base=d["r"].to_numpy(), with_z=d["r"].to_numpy() - pred))
        boot = cluster_boot(e, d["series"].to_numpy())
        rng = np.random.default_rng(SEED)
        gb = []
        for _ in range(N_BOOT):
            pick = rng.choice(series, len(series))
            gb.append(slope(pd.concat([d[d["series"] == s] for s in pick])))
        diff = np.sqrt(boot["with_z"]) - np.sqrt(boot["base"])
        d_rms = rms(e["with_z"]) - rms(e["base"])
        rows.append(dict(feature=name, n_tests=len(d), n_series=len(series),
                         series=" ".join(series), gamma=gamma, gamma_lo=_ci(gb)[0],
                         gamma_hi=_ci(gb)[1], rms_base=rms(e["base"]),
                         rms_with=rms(e["with_z"]), d_rms=d_rms, d_lo=_ci(diff)[0],
                         d_hi=_ci(diff)[1],
                         helps=bool(d_rms < -MIN_GAIN and _ci(diff)[1] < 0)))  # fmt: skip
    return pd.DataFrame(rows)


# =========================================================================== part A
COHORT_DIR = REPO_ROOT / "examples" / "data" / "v15b_cohort"
CEILING_TESTS = REPO_ROOT / "examples" / "data" / "accuracy_ceiling" / "ceiling_tests.csv"
GOODMAN_TESTS = REPO_ROOT / "examples" / "data" / "error_budget" / "budget_goodman_tests.csv"
TUBES, BARS = "42CrMo4_FABEST", "42CrMo4_FABEST_bar"


def pipeline_errors(results: Path, material: str) -> tuple[pd.DataFrame, dict]:
    """Wide table Observation_id x Method of Error_load (assessed tests) and specimen ids."""
    wide, spec, hashes = {}, {}, {}
    for path in sorted(results.glob(f"*_{material}.csv")):
        frame = pd.read_csv(path)
        if frame.empty or "Error_load" not in frame or "Observation_id" not in frame:
            continue
        if str(frame["Material"].iloc[0]) != material:
            continue
        method = str(frame["Method"].iloc[0])
        if method.endswith("_ext"):
            continue
        hashes[path.name] = _sha256(path)
        sub = frame[frame["Flag"] == 1]
        wide[method] = pd.Series(
            pd.to_numeric(sub["Error_load"], errors="coerce").to_numpy(),
            index=sub["Observation_id"],
        )
        spec.update(zip(frame["Observation_id"], frame["Specimen_id"]))
    return pd.DataFrame(wide), dict(specimen=spec, hashes=hashes)


def ridge_residual(e_tr, Z_tr, Z_te, tau=TAU) -> np.ndarray:
    """Predicted residual beta0 + z' beta, ridge prior on standardised z, beta0 free."""
    mu, sd = Z_tr.mean(0), Z_tr.std(0)
    sd[sd == 0] = np.inf
    Ztr, Zte = (Z_tr - mu) / sd, (Z_te - mu) / sd
    D = np.column_stack([np.ones(len(Ztr)), Ztr])
    s2 = float(np.var(e_tr, ddof=1))
    P = np.diag([0.0] + [s2 / tau**2] * Ztr.shape[1])
    coef = np.linalg.solve(D.T @ D + P, D.T @ e_tr)
    return np.column_stack([np.ones(len(Zte)), Zte]) @ coef


def part_a(fb: Fabest, results: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    from examples.accuracy_ceiling import fixed_panels
    from multifat.eval.fitting import fit_power_law_with_survival_std

    ceiling = pd.read_csv(CEILING_TESTS)
    goodman = pd.read_csv(GOODMAN_TESTS).set_index("Observation_id")["S1b"]
    panel = fixed_panels(COHORT_DIR)["fatigue_life"]
    t_all = fb.tests.set_index("point")
    ra = fb.roughness[~fb.roughness["inner"]].groupby("key")["Ra_um"].mean()
    frames, hashes, check = [], {}, {}
    for mat in (TUBES, BARS):
        cz = ceiling[(ceiling["Material"] == mat) & (ceiling["Role"] == "assessed")].copy()
        wide, info = pipeline_errors(results, mat)
        hashes.update(info["hashes"])
        cz["point"] = cz["Observation_id"].map(info["specimen"])
        cz["series"] = cz["point"].str.slice(0, 6)
        cz["S1b"] = cz["Observation_id"].map(goodman)
        cols = [m for m in panel if m in wide.columns]
        cz["PANEL_MED"] = wide.reindex(cz["Observation_id"])[cols].median(axis=1).to_numpy()
        tt = t_all.loc[cz["point"]]
        cz["freq"] = tt["freq"].to_numpy(float)
        cz["N"] = tt["N"].to_numpy(float)
        cz["key"] = tt["key"].to_numpy()
        if mat == TUBES:
            # A1: VM with the pooled and with the lot-matched axial design curve
            sa, ta = tt["amp1"].to_numpy(float), tt["amp2"].to_numpy(float)
            vm = np.sqrt(sa**2 + 3 * ta**2)
            des = fb.tests[fb.tests["series"].isin(["FAB060", "FAB070"]) & fb.tests["failure"]]
            fit = fit_power_law_with_survival_std(des["N"], des["amp1"])
            cz["VM_pooled_check"] = np.log(vm / (fit["A"] * cz["N"] ** fit["b"]))
            lot_curve = {}
            for lot, design in (("06", "FAB060"), ("07", "FAB070")):
                d = des[des["series"] == design]
                f = fit_power_law_with_survival_std(d["N"], d["amp1"])
                lot_curve[lot] = (f["A"], f["b"])
            lot = cz["series"].str.slice(3, 5)
            A = lot.map(lambda k: lot_curve[k][0]).to_numpy(float)
            b = lot.map(lambda k: lot_curve[k][1]).to_numpy(float)
            cz["VM_LOT"] = np.log(vm / (A * cz["N"].to_numpy() ** b))
            check["vm_pooled_max_abs_diff"] = float(
                np.max(np.abs(cz["VM_pooled_check"] - cz["VM"]))
            )
            cz["z_lot07"] = (lot == "07").astype(float)
            cz["z_lnf"] = np.log(cz["freq"] / 20.0)
            zcols = ["z_lot07", "z_lnf"]
        else:
            cz["z_lnRa"] = np.log(cz["key"].map(ra).astype(float))
            check["bar_tests_with_Ra"] = int(cz["z_lnRa"].notna().sum())
            zcols = ["z_lnRa"]
        bases = ["VM", "S1b", "LODO", "PANEL_MED"] + (["VM_LOT"] if mat == TUBES else [])
        for base in bases:
            e = cz[base].to_numpy(float)
            pred = np.full(len(cz), np.nan)
            ok = np.isfinite(e) & cz[zcols].notna().all(axis=1).to_numpy()
            for s in cz["series"].unique():
                te = ok & (cz["series"] == s).to_numpy()
                tr = ok & ~te
                if te.any():
                    Z = cz[zcols].to_numpy(float)
                    pred[te] = ridge_residual(e[tr], Z[tr], Z[te])
            cz[f"{base}+Z"] = e - pred
            # amendment A1 (post hoc): intercept-only reference, beta0 from the other series
            b0 = np.full(len(cz), np.nan)
            for s in cz["series"].unique():
                te = ok & (cz["series"] == s).to_numpy()
                if te.any():
                    b0[te] = float(np.mean(e[ok & ~te]))
            cz[f"{base}+B0"] = e - b0
        frames.append(cz)
    tests = pd.concat(frames, ignore_index=True)
    rows, rng = [], np.random.default_rng(SEED)
    for (mat, cls), g in tests.groupby(["Material", "Class"]):
        strata = g["series"].to_numpy()
        groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
        idx_b = [
            np.concatenate([gr[rng.integers(0, gr.size, gr.size)] for gr in groups])
            for _ in range(N_BOOT)
        ]
        bases = ["VM", "S1b", "LODO", "PANEL_MED"] + (["VM_LOT"] if mat == TUBES else [])
        for base in bases + ["ORACLE"]:
            for col in (base, f"{base}+B0", f"{base}+Z") if base != "ORACLE" else (base,):
                e = g[col].to_numpy(float)
                ok = np.isfinite(e) & (
                    np.isfinite(g[f"{base}+Z"].to_numpy(float)) if base != "ORACLE" else True
                )
                boot = np.array([rms(e[i][ok[i]]) for i in idx_b])
                row = dict(Material=mat, Class=cls, baseline=base, model=col,
                           n=int(np.sum(ok)), rms=rms(e[ok]), rms_lo=_ci(boot)[0],
                           rms_hi=_ci(boot)[1])  # fmt: skip
                # registered: +Z against its baseline (and VM_LOT against VM)
                # post hoc (A1): +B0 against its baseline, +Z against +B0
                refs = {
                    f"{base}+Z": ((base, ""), (f"{base}+B0", "_posthoc")),
                    f"{base}+B0": ((base, "_posthoc"),),
                    "VM_LOT": (("VM", ""),),
                }.get(col, ())
                for ref, tag in refs:
                    r0 = g[ref].to_numpy(float)
                    d = np.array([rms(e[i][ok[i]]) - rms(r0[i][ok[i]]) for i in idx_b])
                    dd = rms(e[ok]) - rms(r0[ok])
                    row.update({f"ref{tag}": ref, f"d{tag}": dd, f"d_lo{tag}": _ci(d)[0],
                                f"d_hi{tag}": _ci(d)[1],
                                f"helps{tag}": bool(dd < -MIN_GAIN and _ci(d)[1] < 0)})  # fmt: skip
                rows.append(row)
    return pd.DataFrame(rows), tests, dict(pipeline_csv_sha256=hashes, checks=check)


# =========================================================================== figure
FIG_LABELS = {
    "L0": "L0: stress,\\\\$S_u$, other series",
    "L1": "+ geometry",
    "L2": "+ process",
    "L3": "+ $R_a$",
    "L4": "+ residual\\\\stress",
    "L5": "+ test\\\\conditions",
}


def write_figure(ladder: pd.DataFrame, lolo: pd.DataFrame, path: Path) -> None:
    """pgfplots figure: RMS against information added, with the floor and the GBM bound."""
    lad = ladder.set_index("model")
    lo = lolo.set_index("model")
    names = [n for n, _ in LADDER]

    def pts(tab, xs_shift=0.0):
        return "\n".join(
            f"      {k + xs_shift:.2f} {tab.at[n, 'rms']:.4f} "
            f"{tab.at[n, 'rms'] - tab.at[n, 'rms_lo']:.4f} {tab.at[n, 'rms_hi'] - tab.at[n, 'rms']:.4f}"
            for k, n in enumerate(names)
        )

    xt = ",".join(str(k) for k in range(len(names)))
    xl = ",".join("{" + FIG_LABELS[n] + "}" for n in names)
    fl, fl_lo, fl_hi = (lad.at["FLOOR", c] for c in ("rms", "rms_lo", "rms_hi"))
    x0, x1 = -0.5, len(names) - 0.5
    ymax = max(lad["rms_hi"].max(), lo.loc[names, "rms_hi"].max()) * 1.12
    text = f"""% Error of an unseen FABEST axial series against the information added (P1).
% Written by examples/fabest_info.py; numbers from partB_ladder.csv and partB_lolo.csv.
% Needs figures/style.tex of the P1 paper (colours ac*, styles "ac base", "est ...", "ref ...").
% Grey box: Basquin + Goodman(S_u) + additive series shift on the FABEST features (ridge).
\\begin{{tikzpicture}}
\\begin{{axis}}[ac base, width=0.78\\linewidth, height=0.40\\linewidth,
  xmin={x0}, xmax={x1}, ymin=0, ymax={ymax:.3f},
  xtick={{{xt}}}, xticklabels={{{xl}}},
  xticklabel style={{align=center, font=\\scriptsize}},
  ylabel={{RMS of $e_L$, held-out data}}, ymajorgrids,
  legend style={{at={{(0.5,1.02)}}, anchor=south, font=\\scriptsize}}, legend columns=3]
\\addlegendimage{{ref floor}}
\\addlegendentry{{floor (own-series calibration)}}
\\addplot+[est lodo, est ci, sharp plot, acLODO, line width=0.8pt]
  table[x index=0, y index=1, y error minus index=2, y error plus index=3] {{
{pts(lad)}
  }};
\\addlegendentry{{grey box, series out}}
\\addplot+[est lodo open, est ci, sharp plot, acLODO, densely dashed, line width=0.6pt]
  table[x index=0, y index=1, y error minus index=2, y error plus index=3] {{
{pts(lo, 0.12)}
  }};
\\addlegendentry{{grey box, lab out}}
\\fill[acFloor] (axis cs:{x0},{fl_lo:.4f}) rectangle (axis cs:{x1},{fl_hi:.4f});
\\draw[ref floor] (axis cs:{x0},{fl:.4f}) -- (axis cs:{x1},{fl:.4f});
"""
    for col, style, label in (
        ("GBM", "acInk2, densely dotted, line width=0.8pt", "black box, all information"),
        (
            "GBM_MS",
            "acTresca, dash dot, line width=0.8pt",
            "black box, mean stress only (post hoc)",
        ),
    ):
        if col in lad.index:
            v = lad.at[col, "rms"]
            text += f"""\\addlegendimage{{{style}}}
\\addlegendentry{{{label}}}
\\draw[{style}] (axis cs:{x0},{v:.4f}) -- (axis cs:{x1},{v:.4f});
"""
    text += "\\end{axis}\n\\end{tikzpicture}\n"
    path.write_text(text, encoding="utf-8")


# =========================================================================== run
OUTPUTS = (
    "inventory_series.csv", "partB_ladder.csv", "partB_ablation.csv", "partB_coefficients.csv",
    "partB_tests.csv", "partB_lolo.csv", "partB_series.csv", "partB_within.csv",
    "partB_features.csv", "partB_ladder_Rm1.csv", "partA.csv", "partA_tests.csv", "fig_fabest_info.tex",
)  # fmt: skip


def _versions() -> dict:
    import importlib.metadata as md

    out = {"python": sys.version.split()[0]}
    for pkg in ("numpy", "pandas", "openpyxl", "scikit-learn"):
        try:
            out[pkg] = md.version(pkg)
        except md.PackageNotFoundError:
            out[pkg] = None
    return out


def run_part_b(fb: Fabest, out: Path, gbm: bool) -> dict:
    tests = axial_population(fb)
    F = series_features(fb, tests)
    err = cross_validate(tests, F, "series", gbm)
    clusters = tests["series"].to_numpy()
    ladder = ladder_table(err, clusters)
    ladder_names = {n for n, _ in LADDER} | {"GBM", "GBM_MS", "FLOOR"}
    ladder[ladder["model"].isin(ladder_names)].to_csv(
        out / "partB_ladder.csv", index=False, float_format="%.6g"
    )
    ladder[~ladder["model"].isin(ladder_names)].to_csv(
        out / "partB_ablation.csv", index=False, float_format="%.6g"
    )
    err_lab = cross_validate(tests, F, "lab", gbm)
    lolo = ladder_table(err_lab, clusters)
    lolo[lolo["model"].isin(ladder_names)].to_csv(
        out / "partB_lolo.csv", index=False, float_format="%.6g"
    )
    # amendment A1, B-R-1 (post hoc): the same ladder on the R = -1 series only
    rm1 = tests[tests.groupby("series")["mean1"].transform(lambda m: np.all(np.abs(m) < 1.0))]
    rm1 = rm1.reset_index(drop=True)
    err_rm1 = cross_validate(rm1, F.loc[sorted(rm1["series"].unique())], "series", gbm)
    ladder_table(err_rm1, rm1["series"].to_numpy()).to_csv(
        out / "partB_ladder_Rm1.csv", index=False, float_format="%.6g"
    )
    keep = ["series", "point", "lab", "N", "amp1", "mean1", "freq", "sigma_ar"]
    pd.concat([tests[keep], err.add_prefix("e_")], axis=1).to_csv(
        out / "partB_tests.csv", index=False, float_format="%.6g"
    )
    per_series = (err**2).groupby(tests["series"]).mean().pow(0.5)
    per_series.insert(0, "n", tests.groupby("series").size())
    per_series.to_csv(out / "partB_series.csv", float_format="%.6g")
    F.to_csv(out / "partB_features.csv", float_format="%.6g")
    coef = pd.concat(
        [
            coefficient_table(tests, F, groups).assign(model=name)
            for name, groups in LADDER
            if name in ("L4", "L5")
        ]
    )
    coef.to_csv(out / "partB_coefficients.csv", index=False, float_format="%.6g")
    within_series(fb, tests, err["FLOOR"].to_numpy()).to_csv(
        out / "partB_within.csv", index=False, float_format="%.6g"
    )
    write_figure(
        ladder[ladder["model"].isin(ladder_names)],
        lolo[lolo["model"].isin(ladder_names)],
        out / "fig_fabest_info.tex",
    )
    return dict(n_tests=len(tests), n_series=int(tests["series"].nunique()))


def write_manifest(out: Path, source: Path, info: dict, pipeline: Path | None) -> Path:
    manifest = dict(
        protocol=PROTOCOL.relative_to(REPO_ROOT).as_posix(),
        protocol_sha256=_sha256(PROTOCOL),
        git_commit=_git_head(),
        source=source.name,
        source_sha256=_sha256(source),
        pipeline_dir=str(pipeline) if pipeline else None,
        inputs={
            p.relative_to(REPO_ROOT).as_posix(): _sha256(p)
            for p in (CEILING_TESTS, GOODMAN_TESTS, COHORT_DIR / "ranking_life.csv")
        },
        n_boot=N_BOOT,
        seed=SEED,
        tau=TAU,
        min_gain=MIN_GAIN,
        versions=_versions(),
        **info,
        outputs={n: _sha256(out / n) for n in OUTPUTS if (out / n).is_file()},
    )
    path = out / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2, default=str) + "\n", encoding="utf-8")
    return path


def check(out_dir: Path = OUT_DIR) -> list[str]:
    """Problems between the committed outputs, the protocol and the manifest (empty: intact)."""
    path = out_dir / "manifest.json"
    if not path.is_file():
        return [f"missing {path}"]
    m = json.loads(path.read_text(encoding="utf-8"))
    problems = [
        f"{n}: hash differs from manifest"
        for n, sha in m["outputs"].items()
        if not (out_dir / n).is_file() or _sha256(out_dir / n) != sha
    ]
    if _sha256(PROTOCOL) != m["protocol_sha256"]:
        problems.append("protocol changed since the run (record an amendment and rerun)")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("pipeline", nargs="?", type=Path, help="pipeline results directory")
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--inventory", action="store_true", help="tidy tables only, no model")
    parser.add_argument("--check", action="store_true", help="verify committed outputs")
    args = parser.parse_args(argv)
    if args.check:
        problems = check(args.out_dir)
        print("\n".join(problems) or f"outputs at {args.out_dir} are intact")
        if problems:
            raise SystemExit(1)
        return
    fb = read_fabest(args.source)
    inv = write_inventory(fb, args.out_dir)
    if args.inventory:
        with pd.option_context("display.width", 250, "display.max_rows", 200):
            print(inv.to_string(index=False))
        return
    try:
        import sklearn  # noqa: F401

        gbm = True
    except ImportError:
        gbm = False
        print("scikit-learn not installed: the black-box rung is skipped")
    out = args.out_dir
    info = run_part_b(fb, out, gbm)
    if args.pipeline:
        table, tests, extra = part_a(fb, args.pipeline)
        table.to_csv(out / "partA.csv", index=False, float_format="%.6g")
        tests.drop(columns=[c for c in tests.columns if c.startswith("P:")]).to_csv(
            out / "partA_tests.csv", index=False, float_format="%.6g"
        )
        info.update(extra)
    print(write_manifest(out, args.source, info, args.pipeline))


if __name__ == "__main__":
    main()

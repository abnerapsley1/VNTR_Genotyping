"""Phase 3, section 5 (fragment length) on deep data, part A: choose read pairs by their (repeat-corrected) fragment
length so the kept pairs have a target middle value, at the same depth as a plain-thinned twin
(pairsel.py; plan section 5 "Phase 3 run").

    python phase3_fragment.py stats  N2 N5                  fragment sample (2% of pairs)
    python phase3_fragment.py solve  N2 N5                  weights per target -> work/variables/fragment_length/phase3/plan.json
    python phase3_fragment.py make   N2 N5 [--workers 4]   selected copies (BAM) + plain-thinned twins
    python phase3_fragment.py genotype N2 N5 [--workers 4]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

import phase3 as p3

OUT = p3.VARW / "fragment_length" / "phase3"
TARGETS = [340, 320, 280, 450, 520]
PY = sys.executable


def stats_file(src: str) -> Path:
    return OUT / "stats" / f"{src}.parquet"


def stats(src: str, workers: int) -> None:
    f = stats_file(src)
    if f.exists():
        return
    f.parent.mkdir(parents=True, exist_ok=True)
    with p3.slot():
        subprocess.run([PY, str(p3.HERE / "pairsel.py"), "stats", str(p3.orig_path(src)), p3.SOURCES[src][0], str(f),
                        "--share", "0.02", "--workers", str(workers)], check=True)


def wmedian(x, w):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, c[-1] / 2)])


def weights(L, k, lref):
    return np.minimum(1.0, np.exp(-k * (L - lref)))


def solve(src: str) -> dict:
    import polars as pl
    L = pl.read_parquet(stats_file(src))["length"].to_numpy().astype(float)
    L = L[(L > 0) & (L <= 2000)]
    lo, hi = float(np.quantile(L, 0.01)), float(np.quantile(L, 0.99))
    out = {"source_median": float(np.median(L)), "source_p10": float(np.quantile(L, 0.1)),
           "source_p90": float(np.quantile(L, 0.9)), "levels": {}}
    for t in TARGETS:
        shorter = t < out["source_median"]
        lref = lo if shorter else hi
        a, b = (0.0, 0.1) if shorter else (-0.1, 0.0)
        for _ in range(60):                       # bisection on k: kept median falls as k rises
            k = (a + b) / 2
            m = wmedian(L, weights(L, k, lref))
            if m > t:
                a = k
            else:
                b = k
        w = weights(L, k, lref)
        out["levels"][str(t)] = dict(k=k, lref=lref, share=float(w.mean()), kept_median=wmedian(L, w))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["stats", "solve", "make", "genotype"])
    ap.add_argument("sources", nargs="+")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    pf = OUT / "plan.json"
    if a.stage == "stats":
        for s in a.sources:
            stats(s, a.workers)
    elif a.stage == "solve":
        plan = json.loads(pf.read_text()) if pf.exists() else {}
        for s in a.sources:
            plan[s] = solve(s)
        pf.write_text(json.dumps(plan, indent=1))
        print(json.dumps(plan, indent=1))
    elif a.stage == "make":
        plan = json.loads(pf.read_text())
        for s in a.sources:
            person, orig = p3.SOURCES[s][0], str(p3.orig_path(s))
            d = OUT / "reads" / s
            d.mkdir(parents=True, exist_ok=True)
            jobs = [(f"frag{t}", ["--mode", "length", "--k", str(v["k"]), "--lref", str(v["lref"]),
                                  "--default-share", str(round(v["share"], 4))])
                    for t, v in plan[s]["levels"].items()]
            jobs += [(f"flat{round(100 * v['share'])}", ["--mode", "flat", "--default-share", str(round(v["share"], 4))])
                     for v in plan[s]["levels"].values()]
            for name, args in jobs:
                out = d / f"{name}.bam"
                if out.exists() and Path(f"{out}.bai").exists():
                    continue
                with p3.slot():                      # shared 4-thread slot (BWA has the other 12)
                    subprocess.run([PY, str(p3.HERE / "pairsel.py"), "select", orig, person, str(out), *args,
                                    "--workers", str(a.workers)], check=True)
    else:
        plan = json.loads(pf.read_text())
        for s in a.sources:
            person = p3.SOURCES[s][0]
            d = OUT / "reads" / s
            for f in sorted(d.glob("*.bam")):
                p3.run_vntrlen("fragment_length", f"{s}.{f.stem}", f, person, 1.0, 1, a.workers)
            shares = sorted({round(v["share"], 4) for v in plan[s]["levels"].values()})
            p3.run_vntrlen("fragment_length", f"{s}.flat{round(100 * shares[0])}_s2", p3.orig_path(s), person,
                           shares[0], 2, a.workers)          # chance control: other reads, same depth


if __name__ == "__main__":
    main()

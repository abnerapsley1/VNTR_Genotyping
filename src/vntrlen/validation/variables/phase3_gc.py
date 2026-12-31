"""Phase 3, section 7 (GC bias) on deep data: keep read pairs with a probability set by the fragment's GC share
(pairsel.py --mode gc), so GC-rich (or AT-rich) DNA loses coverage, with nothing else changed.  No re-aligning.

All levels of one person are scaled to the SAME share of pairs kept (the lowest needed), so one plain-thinned twin
is the same-depth base for every level, and the levels are comparable with each other.

Levels:
  tilt105, tilt085, tilt065, tilt050   w(gc) = exp(b (gc - 0.30)), capped at 1; b set so the coverage ratio of
                                       55-65% GC vs 30-40% GC fragments falls from the person's own to the target
                                       (vntrlen's measured gc_ratio is checked afterwards)
  lab_<id>                             w(gc) = that dataset's GC depth curve / this person's own curve (vntrlen's
                                       measured curves, nuisance gc_depth_curve), flat beyond the measured range

    python phase3_gc.py solve N2 N5
    python phase3_gc.py make  N2 N5 [--workers 4]
    python phase3_gc.py genotype N2 N5 [--workers 4]        (each copy with and without --gc-correct)
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

import phase3 as p3
import phase3_fragment as pf

OUT = p3.VARW / "gc_bias" / "phase3"
TILTS = {"tilt105": 1.05, "tilt085": 0.85, "tilt065": 0.65, "tilt050": 0.50}
LABS = {"N2": ["F", "G", "A1"], "N5": ["E", "G", "C1"]}
PLAT = p3.VAL / "work" / "simulation" / "compare" / "platform" / "features"
GRID = np.round(np.arange(0, 1.0001, 0.01), 2)


def curve_of(nuis: Path) -> tuple[np.ndarray, np.ndarray]:
    c = json.loads(nuis.read_text())["gc_depth_curve"]
    x = np.array(sorted(float(k) for k in c))
    return x, np.array([c[f"{v:g}"] if f"{v:g}" in c else c[str(v)] for v in x], float)


def own_curve(src: str) -> tuple[np.ndarray, np.ndarray]:
    fs = sorted((p3.VARW / "read_length" / "phase3" / "vntrlen" / "features" / f"{src}.orig_f49").glob("*.nuisance.json"))
    return curve_of(fs[0])


def frag_ratio(gc, w):
    hi = (gc >= 0.55) & (gc < 0.65)
    lo = (gc >= 0.30) & (gc < 0.40)
    return (w[hi].sum() / hi.sum()) / (w[lo].sum() / lo.sum())


def solve(src: str) -> dict:
    import polars as pl
    gc = pl.read_parquet(pf.stats_file(src))["gc"].drop_nans().to_numpy().astype(float)
    ox, oy = own_curve(src)
    own_ratio = float(np.interp(0.60, ox, oy) / np.interp(0.35, ox, oy))
    levels = {}
    for name, target in TILTS.items():
        a, b = -40.0, 0.0
        for _ in range(60):                        # frag-level ratio falls as b gets more negative
            m = (a + b) / 2
            r = frag_ratio(gc, np.minimum(1, np.exp(m * (GRID - 0.30))[np.clip((gc * 100).round().astype(int), 0, 100)]))
            if r * own_ratio > target:
                b = m
            else:
                a = m
        levels[name] = np.minimum(1.0, np.exp(b * (GRID - 0.30)))
        levels[name + "_b"] = b
    for lab in LABS[src]:
        lx, ly = curve_of(next((PLAT / lab).glob("*.nuisance.json")))
        w = np.interp(GRID, lx, ly) / np.interp(GRID, ox, oy)
        levels[f"lab_{lab}"] = w / w.max()
    names = [k for k in levels if not k.endswith("_b")]
    idx = np.clip((gc * 100).round().astype(int), 0, 100)
    shares = {k: float(np.mean(levels[k][idx])) for k in names}
    s_common = min(shares.values())
    out = {"own_gc_ratio": own_ratio, "common_share": s_common, "levels": {}}
    for k in names:
        w = levels[k] * s_common / shares[k]
        out["levels"][k] = dict(share_before_scaling=shares[k], b=levels.get(k + "_b"),
                                expected_ratio=float(own_ratio * frag_ratio(gc, w[idx])),
                                curve={"gc": GRID.tolist(), "w": w.tolist()})
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["solve", "make", "genotype"])
    ap.add_argument("sources", nargs="+")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    pfile = OUT / "plan.json"
    plan = json.loads(pfile.read_text()) if pfile.exists() else {}
    if a.stage == "solve":
        for s in a.sources:
            plan[s] = solve(s)
        pfile.write_text(json.dumps(plan, indent=1))
        for s in a.sources:
            print(s, "own ratio", round(plan[s]["own_gc_ratio"], 3), "common share", round(plan[s]["common_share"], 3))
            for k, v in plan[s]["levels"].items():
                print("  ", k, "share before scaling", round(v["share_before_scaling"], 3), "expected ratio",
                      round(v["expected_ratio"], 3))
        return
    for s in a.sources:
        person, orig = p3.SOURCES[s][0], str(p3.orig_path(s))
        d = OUT / "reads" / s
        d.mkdir(parents=True, exist_ok=True)
        sc = round(plan[s]["common_share"], 4)
        if a.stage == "make":
            jobs = []
            for k, v in plan[s]["levels"].items():
                cf = d / f"{k}.curve.json"
                cf.write_text(json.dumps(v["curve"]))
                jobs.append((k, ["--mode", "gc", "--curve", str(cf), "--default-share", str(sc)]))
            jobs.append((f"flat{round(100 * sc)}", ["--mode", "flat", "--default-share", str(sc)]))
            for name, args in jobs:
                out = d / f"{name}.bam"
                if out.exists() and Path(f"{out}.bai").exists():
                    continue
                with p3.slot():
                    subprocess.run([sys.executable, str(p3.HERE / "pairsel.py"), "select", orig, person, str(out),
                                    *args, "--workers", str(a.workers)], check=True)
        else:
            base = d / f"flat{round(100 * sc)}.bam"
            p3.run_vntrlen("gc_bias", f"{s}.{base.stem}", base, person, 1.0, 1, a.workers)
            p3.run_vntrlen("gc_bias", f"{s}.{base.stem}_s2", p3.orig_path(s), person, sc, 2, a.workers)
            for k in plan[s]["levels"]:
                p3.run_vntrlen("gc_bias", f"{s}.{k}", d / f"{k}.bam", person, 1.0, 1, a.workers)
            p3.run_vntrlen("gc_bias", f"{s}.{base.stem}_gccorr", base, person, 1.0, 1, a.workers, gc_correct=True)
            for k in plan[s]["levels"]:
                p3.run_vntrlen("gc_bias", f"{s}.{k}_gccorr", d / f"{k}.bam", person, 1.0, 1, a.workers,
                               gc_correct=True)


if __name__ == "__main__":
    main()

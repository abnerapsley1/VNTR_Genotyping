"""Phase 3, section 6 (PCR) on deep data (plan section 6 "Phase 3 run"):
  part 1  PCR-free (N2/N5) vs PCR-plus (P2/P5) at the same measured depth, original alignments
  part 2  rebuild: PCR-plus fragment lengths and/or GC curve applied to the PCR-free reads (pairsel.py --mode curves)
  part 3  duplicates: PCR-plus with its duplicate marks removed

    python phase3_pcr.py fetch P2 P5             (download if needed, region reads + mates)
    python phase3_pcr.py run N2:P2 N5:P5         (everything else, in order; jobs in the shared slot)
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

OUT = p3.VARW / "pcr" / "phase3"
RL = p3.VARW / "read_length" / "phase3" / "vntrlen"
F0 = 0.49
PY = sys.executable


def tsv(tag):
    return OUT / "vntrlen" / f"{tag}.tsv"


def depth_of(run_info: Path) -> float:
    sc = list(json.loads(run_info.read_text())["sample_conditions"].values())[0]
    return float(sc["profile"]["depth"])


def nuis(variable_dir: Path, tag: str) -> Path:
    return next((variable_dir / "features" / tag).glob("*.nuisance.json"))


def stats(src: str) -> Path:
    f = OUT / "stats" / f"{src}.parquet"
    if not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        with p3.slot():
            subprocess.run([PY, str(p3.HERE / "pairsel.py"), "stats", str(p3.orig_path(src)), p3.SOURCES[src][0],
                            str(f), "--share", "0.02", "--workers", "4"], check=True)
    return f


def length_curve(n_src: str, p_src: str, path: Path) -> None:
    """w(L) = share of PCR-plus fragments at L / share of PCR-free fragments at L (20 bp bins, 1st-99th percentile of
    the PCR-free spread, flat beyond), scaled to max 1."""
    import polars as pl
    a = pl.read_parquet(pf.stats_file(n_src) if pf.stats_file(n_src).exists() else stats(n_src))["length"].to_numpy()
    b = pl.read_parquet(stats(p_src))["length"].to_numpy()
    lo, hi = np.quantile(a, 0.01), np.quantile(a, 0.99)
    edges = np.arange(np.floor(lo / 20) * 20, np.ceil(hi / 20) * 20 + 20, 20)
    ha = np.histogram(a, edges)[0] / len(a)
    hb = np.histogram(b, edges)[0] / len(b)
    w = np.where(ha > 0, hb / np.maximum(ha, 1e-12), 0)
    w = np.convolve(w, np.ones(3) / 3, mode="same")          # light smoothing
    mid = (edges[:-1] + edges[1:]) / 2
    path.write_text(json.dumps({"length": mid.tolist(), "w": (w / w.max()).tolist()}))


def gc_curve(n_nuis: Path, p_nuis: Path, path: Path) -> None:
    import phase3_gc as pg
    nx, ny = pg.curve_of(n_nuis)
    px, py = pg.curve_of(p_nuis)
    w = np.interp(pg.GRID, px, py) / np.interp(pg.GRID, nx, ny)
    path.write_text(json.dumps({"gc": pg.GRID.tolist(), "w": (w / w.max()).tolist()}))


def expected_share(n_src: str, lc: Path | None, gcf: Path | None) -> float:
    import polars as pl
    d = pl.read_parquet(pf.stats_file(n_src))
    L, G = d["length"].to_numpy(), d["gc"].to_numpy()
    w = np.ones(len(L))
    if lc:
        c = json.loads(lc.read_text())
        w *= np.interp(L, c["length"], c["w"])
    if gcf:
        c = json.loads(gcf.read_text())
        w *= np.interp(np.nan_to_num(G, nan=0.4), c["gc"], c["w"])
    return float(np.minimum(w, 1).mean())


def run_pair(n_src: str, p_src: str) -> None:
    person = p3.SOURCES[n_src][0]
    vd = OUT / "vntrlen"
    d = OUT / "reads" / n_src
    d.mkdir(parents=True, exist_ok=True)
    # part 1: PCR-plus at F0, then at the share that gives the PCR-free base's depth
    p3.run_vntrlen("pcr", f"{p_src}.orig_f49", p3.orig_path(p_src), person, F0, 1, 4)
    n_depth = depth_of(RL / f"{n_src}.orig_f49.run_info.json")
    p_depth = depth_of(vd / f"{p_src}.orig_f49.run_info.json")
    s_eq = round(min(1.0, F0 * n_depth / p_depth), 4)
    p3.run_vntrlen("pcr", f"{p_src}.orig_eq", p3.orig_path(p_src), person, s_eq, 1, 4)
    p3.run_vntrlen("pcr", f"{n_src}.orig_f49_s2", p3.orig_path(n_src), person, F0, 2, 4)
    # part 2: rebuild on the PCR-free reads
    lc, gcf = d / "pcr_length.curve.json", d / "pcr_gc.curve.json"
    length_curve(n_src, p_src, lc)
    gc_curve(nuis(RL, f"{n_src}.orig_f49"), nuis(vd, f"{p_src}.orig_eq"), gcf)
    parts = {"pcr_frag": (lc, None), "pcr_gc": (None, gcf), "pcr_both": (lc, gcf)}
    shares = {k: expected_share(n_src, *v) for k, v in parts.items()}
    sc = min(shares.values())
    info = dict(n_depth=n_depth, p_depth_f49=p_depth, p_share_eq=s_eq, shares_before_scaling=shares, common_share=sc)
    (d / "rebuild.json").write_text(json.dumps(info, indent=1))
    jobs = []
    for k, (l, g) in parts.items():
        scale = sc / shares[k]
        args = ["--mode", "curves", "--default-share", str(round(sc, 4))]
        if l:
            c = json.loads(l.read_text())
            if not g:
                c["w"] = (np.asarray(c["w"]) * scale).tolist()
            f = d / f"{k}.length.json"
            f.write_text(json.dumps(c))
            args += ["--length-curve", str(f)]
        if g:
            c = json.loads(g.read_text())
            c["w"] = (np.asarray(c["w"]) * scale).tolist()
            f = d / f"{k}.gc.json"
            f.write_text(json.dumps(c))
            args += ["--curve", str(f)]
        jobs.append((k, args))
    jobs.append((f"flat{round(100 * sc)}", ["--mode", "flat", "--default-share", str(round(sc, 4))]))
    for name, args in jobs:
        out = d / f"{name}.bam"
        if not (out.exists() and Path(f"{out}.bai").exists()):
            with p3.slot():
                subprocess.run([PY, str(p3.HERE / "pairsel.py"), "select", str(p3.orig_path(n_src)), person, str(out),
                                *args, "--workers", "4"], check=True)
        p3.run_vntrlen("pcr", f"{n_src}.{name}", out, person, 1.0, 1, 4)
    # part 3: duplicates (counts on the region reads; then PCR-plus with the marks removed)
    dup = OUT / "duplicates.tsv"
    if not dup.exists() or p_src not in dup.read_text():
        with open(dup, "a") as fh:
            for s in (n_src, p_src):
                fs = subprocess.run([p3.SAMTOOLS, "flagstat", "-@4", "-O", "json", str(p3.orig_path(s))],
                                    capture_output=True, text=True, check=True).stdout
                q = json.loads(fs)["QC-passed reads"]
                fh.write(f"{s}\t{q['primary']}\t{q['primary duplicates']}\t{q['primary duplicates'] / q['primary']:.4f}\n")
    um = OUT / "reads" / p_src / "unmarked.cram"
    if not Path(f"{um}.crai").exists():
        um.parent.mkdir(parents=True, exist_ok=True)
        with p3.slot():
            p3.sh(f"{p3.SAMTOOLS} view -@4 --remove-flags 0x400 -C -T {p3.REF} -o {um}.part {p3.orig_path(p_src)}")
            Path(f"{um}.part").rename(um)
            p3.sh(f"{p3.SAMTOOLS} index -@4 {um}")
    p3.run_vntrlen("pcr", f"{p_src}.unmarked_eq", um, person, s_eq, 1, 4)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["fetch", "run"])
    ap.add_argument("items", nargs="+")
    a = ap.parse_args()
    p3.ensure_models()
    if a.stage == "fetch":
        for s in a.items:
            p3.fetch(s)
    else:
        for it in a.items:
            n, p = it.split(":")
            run_pair(n, p)


if __name__ == "__main__":
    main()

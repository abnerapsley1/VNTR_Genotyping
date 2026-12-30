"""Phase 1b: the exact depth factor that NEAT 4.8.1's low-precision running sum gives every repeat.

NEAT (generate_reads.cover_dataset) places fragment starts inside each work chunk with probability given by a
running sum of per-position GC weights kept in 32-bit floats.  When the running sum is large, adding a weight
below the number spacing is rounded, so the real share of fragments starting at a position is
(prefix32[p] - prefix32[p-1]) instead of the intended weight w[p].  The simulated depth at a spot is therefore
multiplied by  sum(effective) / sum(intended)  over the fragment starts that cover it.

Step 1 (weights): replays NEAT's split (chunk size = copy length // (threads x 8), 300 bp overlap, read 1 starts
only in the chunk's own part) and weights (person's GC model, window from the model) for both genome copies of
HG00514, and stores effective and intended weight sums per 1 kb of each contig.
Step 2 (repeats): for every catalogue repeat, the fragments of each copy that cover it are read from the
simulated CRAM (the NEAT read name holds the copy, contig and fragment start); their start range gives the
weight sums -> factor per copy; also the copy's simulated read count.

    python neat_bug.py weights            (vntr_analysis env; ~20-40 min)
    python neat_bug.py repeats [--workers 12]
-> work/simulation/compare/neat_bug/HG00514.<h>.weights.parquet, neat_bug_factors.parquet
"""
from __future__ import annotations

import argparse
import gzip
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import REF, WORK, haplotypes  # noqa: E402

OUT = WORK / "compare" / "neat_bug"
SID = "HG00514"
THREADS = 20            # NEAT threads used for HG00514 (reads/standard/HG00514/*.neat_config.yml)
READ_LEN = 150
CRAMS = {"sim4": WORK / "cram" / "seq4" / f"{SID}.cram", "sim1": WORK / "cram" / "standard" / f"{SID}.cram"}


def gc_model():
    m = pickle.load(gzip.open(WORK / "models" / SID / "gc.pickle.gz"))
    return np.asarray(m[1], dtype=np.float32), int(m[0][-1])


def chunk_bins(seq: bytes, w_model: np.ndarray, window: int, resp: int):
    """Effective and intended weight per fragment-start position of one chunk (NEAT's own arithmetic)."""
    span = len(seq)
    max_start = min(resp - 1, span - READ_LEN)
    if max_start < 0 or span <= window:
        return None
    n_pos = max_start + 1
    a = np.frombuffer(seq, dtype=np.uint8)
    gcm, nm = (a == 71) | (a == 67), a == 78
    gcc = np.empty(span + 1, dtype=np.int32); gcc[0] = 0; np.cumsum(gcm, out=gcc[1:])
    nc = np.empty(span + 1, dtype=np.int32); nc[0] = 0; np.cumsum(nm, out=nc[1:])
    pos = np.arange(n_pos, dtype=np.int32)
    ends = np.minimum(pos + window, span)
    g = (gcc[ends] - gcc[pos]).astype(np.float32)
    n = (nc[ends] - nc[pos]).astype(np.float32)
    called = np.maximum((ends - pos).astype(np.float32) - n, 1.0)
    idx = np.clip(np.rint(g / called * 100).astype(np.int16), 0, 100)
    w = w_model[idx]
    p32 = np.cumsum(w)                                  # float32, as NEAT
    eff = np.diff(np.concatenate([[np.float32(0)], p32])).astype(np.float64)
    return w.astype(np.float64), eff


def weights() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    w_model, window = gc_model()
    for h, fa_path in enumerate(haplotypes(SID)):
        dest = OUT / f"{SID}.{h}.weights.parquet"
        if dest.exists():
            continue
        fa = pysam.FastaFile(str(fa_path))
        total = sum(fa.get_reference_length(c) for c in fa.references)
        B = max(100_000, min(50_000_000, total // (THREADS * 8)))
        parts = []
        for contig in fa.references:
            s = fa.fetch(contig).upper().encode()
            L = len(s)
            starts = []
            st = 0
            while st < L:
                end = min(st + B, L)
                starts.append((st, end))
                if end == L:
                    break
                st = end - 2 * READ_LEN
            for i, (cs, ce) in enumerate(starts):
                resp = (starts[i + 1][0] - cs) if i + 1 < len(starts) else ce - cs
                r = chunk_bins(s[cs:ce], w_model, window, resp)
                if r is None:
                    continue
                w, eff = r
                gpos = cs + np.arange(len(w))
                b = gpos // 1000
                ub, inv = np.unique(b, return_inverse=True)
                parts.append(pl.DataFrame({"contig": contig, "bin": ub.astype(np.int64),
                                           "w": np.bincount(inv, weights=w), "eff": np.bincount(inv, weights=eff),
                                           "inchunk_mb": (ub * 1000 - cs) / 1e6}))
        d = pl.concat(parts).group_by("contig", "bin").agg(pl.col("w").sum(), pl.col("eff").sum(),
                                                         pl.col("inchunk_mb").min())
        d.write_parquet(dest)
        print(h, "chunk size", B, "bins", d.height, "overall eff/w", float(d["eff"].sum() / d["w"].sum()), flush=True)


def _repeat_worker(args):
    path, rows = args
    out = []
    with pysam.AlignmentFile(str(path), reference_filename=str(REF)) as f:
        for lid, c, s, e in rows:
            per = {}
            for a in f.fetch(c, max(0, s - 1), e + 1):
                if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality < 20:
                    continue
                fl = a.query_name.split("_")
                if len(fl) < 7 or not fl[0] == "NEAT":
                    continue
                contig, fs = fl[2], int(fl[4]) - 1
                hap = 0 if contig.startswith("haplotype1") else 1
                per.setdefault(hap, {}).setdefault(contig, []).append(fs)
            for hap, by in per.items():
                contig, starts = max(by.items(), key=lambda kv: len(kv[1]))
                st = np.asarray(starts)
                out.append((lid, hap, contig, int(np.percentile(st, 5)), int(np.percentile(st, 95)),
                            int(sum(len(v) for v in by.values()))))
    return out


def repeats(workers: int) -> None:
    L = pl.read_parquet(WORK / "compare" / "repeat_traits.parquet", columns=["locus_id", "chrom", "start", "end"])
    L = L.filter(pl.col("chrom").str.contains(r"^chr[0-9]+$")).sort("chrom", "start")
    rows = list(L.iter_rows())
    chunks = [rows[i::workers * 4] for i in range(workers * 4)]
    with ProcessPoolExecutor(workers) as ex:
        res = [r for part in ex.map(_repeat_worker, [(CRAMS["sim1"], ch) for ch in chunks]) for r in part]
    d = pl.DataFrame(res, schema=["locus_id", "hap", "contig", "s_lo", "s_hi", "n_reads"], orient="row")
    W = {h: pl.read_parquet(OUT / f"{SID}.{h}.weights.parquet") for h in (0, 1)}
    outs = []
    for h in (0, 1):
        x = d.filter(pl.col("hap") == h).with_columns(b_lo=pl.col("s_lo") // 1000, b_hi=pl.col("s_hi") // 1000)
        w = W[h]
        # weight sums over the bins between b_lo and b_hi (inclusive), per contig, via cumulative sums
        w = w.sort("contig", "bin").with_columns(cw=pl.col("w").cum_sum().over("contig"),
                                                 ce=pl.col("eff").cum_sum().over("contig"))
        lo = x.join(w.select("contig", b_lo=pl.col("bin"), cw_lo=pl.col("cw") - pl.col("w"),
                             ce_lo=pl.col("ce") - pl.col("eff"), inchunk_mb="inchunk_mb"),
                    on=["contig", "b_lo"], how="left")
        hi = lo.join(w.select("contig", b_hi=pl.col("bin"), cw_hi="cw", ce_hi="ce"), on=["contig", "b_hi"], how="left")
        outs.append(hi.with_columns(factor=(pl.col("ce_hi") - pl.col("ce_lo")) / (pl.col("cw_hi") - pl.col("cw_lo")))
                    .select("locus_id", "hap", "contig", "inchunk_mb", "n_reads", "factor"))
    f = pl.concat(outs)
    wide = (L.select("locus_id")
            .join(f.filter(pl.col("hap") == 0).select("locus_id", f0="factor", n0="n_reads", pos0="inchunk_mb"),
                  on="locus_id", how="left")
            .join(f.filter(pl.col("hap") == 1).select("locus_id", f1="factor", n1="n_reads", pos1="inchunk_mb"),
                  on="locus_id", how="left")
            .with_columns(pl.col("n0", "n1").fill_null(0))
            .with_columns(neat_factor=(pl.col("f0").fill_null(0) * (pl.col("n0") > 0)
                                       + pl.col("f1").fill_null(0) * (pl.col("n1") > 0))
                          / ((pl.col("n0") > 0).cast(pl.Int32) + (pl.col("n1") > 0).cast(pl.Int32)),
                          copies_simulated=(pl.col("n0") > 0).cast(pl.Int32) + (pl.col("n1") > 0).cast(pl.Int32)))
    wide.write_parquet(WORK / "compare" / "neat_bug_factors.parquet")
    print(wide.describe())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["weights", "repeats"])
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    weights() if a.step == "weights" else repeats(a.workers)


if __name__ == "__main__":
    main()

"""Phase 3 (sections 5 and 7): keep read pairs with a probability that depends on the pair's fragment, without
re-aligning.  Used for fragment length (keep shorter or longer fragments) and GC (keep fewer GC-rich or AT-rich
fragments).

Each read pair gets one number u = crc32("1" + read name) / 2^32, exactly vntrlen's own thinning hash with seed 1
(extract._Downsampled).  A pair is kept when u < w(pair).  The base copy is vntrlen's hash thinning at the same
average share s (u < s), so base and changed copy share the same random numbers: where w >= s the changed copy keeps
every base pair, where w < s it keeps a subset of them.

w(pair) is computed only for properly paired primary records on one chromosome with 0 < |TLEN| <= 2000.  Both mates
then see the same fragment (start = min(pos, mate pos), length = |TLEN|) and get the same decision.  Every other
record (mate unmapped, mates on two chromosomes, supplementary and secondary pieces) is kept with probability s, like
plain thinning.

Fragment features:
  length  |TLEN| corrected for catalogue repeats lying fully inside the fragment: + (the person's long-read mean
          allele length - the reference length) for each such repeat (plan section 5: a repeat longer in the person
          than in GRCh38 makes TLEN shorter than the real fragment).
  gc      GC share of the reference over the fragment span (catalogue repeats in the reference are copies of the
          same motif, so their GC is close to the motif GC used in the plan).

    python pairsel.py stats  <in.bam|cram> <person> <out.parquet> [--share 0.02]      fragment length/GC sample
    python pairsel.py select <in> <person> <out.bam> --mode length --k K --lref L --default-share S
    python pairsel.py select <in> <person> <out.bam> --mode gc --curve curve.json --default-share S
    python pairsel.py select <in> <person> <out.bam> --mode flat --default-share S   (plain thinning, same tool:
       the same-depth base twin, made by the same steps as the changed copy)
       (curve.json: {"gc": [...], "w": [...]}, linear interpolation, flat beyond the ends; w is clipped to [0, 1])
"""
from __future__ import annotations

import argparse
import bisect
import json
import os
import subprocess
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
LOCI = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
GT = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work" / "ground_truth" / "gt_long.parquet"
P3 = HERE.parent / "work" / "variables" / "phase3"
GCDIR = P3 / "gc_cumsum"                         # per-chromosome cumulative G+C counts (uint32 .npy, memory-mapped)
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
SALT = b"1"
CUT = 4294967296.0
MAXLEN = 2000


def gc_cumsum(chrom: str) -> np.ndarray:
    f = GCDIR / f"{chrom}.npy"
    if not f.exists():
        import pysam
        GCDIR.mkdir(parents=True, exist_ok=True)
        s = np.frombuffer(pysam.FastaFile(str(REF)).fetch(chrom).upper().encode(), dtype=np.uint8)
        c = np.zeros(len(s) + 1, dtype=np.uint32)
        np.cumsum((s == ord("G")) | (s == ord("C")), out=c[1:])
        tmp = f"{f}.{os.getpid()}.part.npy"
        np.save(tmp, c)
        os.replace(tmp, f)
    return np.load(f, mmap_mode="r")


def repeat_table(person: str) -> dict[str, tuple[list, list, np.ndarray]]:
    """chrom -> (starts, ends, prefix sums of (person's mean allele bp - reference bp)), repeats sorted by start."""
    import polars as pl
    l = pl.read_parquet(LOCI, columns=["locus_id", "chrom", "start", "end"])
    g = (pl.scan_parquet(GT).filter(pl.col("n_haps_called") == 2)
         .filter(pl.col("vamos_sample").str.split("__").list.get(1).str.replace(r"_(mat|pat|h1|h2)$", "") == person)
         .select("locus_id", allele=(pl.col("a1_bp") + pl.col("a2_bp")) / 2).collect().unique("locus_id"))
    d = l.join(g, on="locus_id", how="left").with_columns(
        delta=(pl.col("allele") - (pl.col("end") - pl.col("start"))).fill_null(0.0)).sort("chrom", "start")
    out = {}
    for (c,), x in d.group_by("chrom"):
        x = x.sort("start")
        out[c] = (x["start"].to_list(), np.maximum.accumulate(x["end"].to_numpy()).tolist(),
                  np.concatenate([[0.0], np.cumsum(x["delta"].to_numpy())]))
    return out


def _frag(r, reps, gcs):
    """(corrected length, gc) of a proper pair's fragment, or None."""
    if (not r.is_proper_pair or r.is_secondary or r.is_supplementary or r.is_unmapped or r.mate_is_unmapped
            or r.reference_id != r.next_reference_id):
        return None
    t = abs(r.template_length)
    if t == 0 or t > MAXLEN:
        return None
    s = min(r.reference_start, r.next_reference_start)
    e = s + t
    corr = 0.0
    rp = reps.get(r.reference_name)
    if rp is not None:
        starts, ends, pre = rp
        i = bisect.bisect_left(starts, s)
        j = bisect.bisect_right(ends, e)
        if j > i:
            corr = pre[j] - pre[i]
    gc = None
    if gcs is not None:
        e2 = min(e, len(gcs) - 1)
        gc = (int(gcs[e2]) - int(gcs[s])) / max(1, e2 - s)
    return t + corr, gc


def _regions(path: str) -> list[tuple[str, int, int]]:
    """Chunks of ~20 Mb over the main chromosomes, in file order, plus the rest of the contigs whole."""
    import pysam
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        out = []
        for name, ln in zip(a.references, a.lengths):
            step = 20_000_000 if name in CHROMS else ln
            out += [(name, s, min(ln, s + step)) for s in range(0, ln, step)]
    return out


def _stats_chunk(args):
    import pysam
    path, person, region, share = args
    reps = repeat_table(person) if not hasattr(_stats_chunk, "reps") else _stats_chunk.reps
    _stats_chunk.reps = reps
    c, s, e = region
    gcs = gc_cumsum(c) if c in CHROMS else None
    cut = share * CUT
    L, G, T = [], [], []
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a:
        for r in a.fetch(c, s, e):
            if r.reference_start < s or r.template_length <= 0 or r.is_duplicate:   # each fragment once
                continue
            if zlib.crc32(SALT + r.query_name.encode()) >= cut:
                continue
            f = _frag(r, reps, gcs)
            if f is not None:
                L.append(f[0]); G.append(f[1] if f[1] is not None else np.nan); T.append(abs(r.template_length))
    return np.array(L, dtype=np.float32), np.array(G, dtype=np.float32), np.array(T, dtype=np.float32)


def weight_fn(mode: str, a):
    if mode == "length":
        k, lref = a.k, a.lref
        return lambda L, gc: min(1.0, float(np.exp(-k * (L - lref))))
    if mode == "flat":
        return None
    if mode == "curves":                         # product of a length curve and a GC curve (either may be absent)
        lc = json.loads(Path(a.length_curve).read_text()) if a.length_curve else None
        gc_ = json.loads(Path(a.curve).read_text()) if a.curve else None
        lx, ly = (np.asarray(lc["length"], float), np.asarray(lc["w"], float)) if lc else (None, None)
        gx, gy = (np.asarray(gc_["gc"], float), np.asarray(gc_["w"], float)) if gc_ else (None, None)
        return lambda L, gc: float(min(1.0, (np.interp(L, lx, ly) if lc else 1.0)
                                       * (np.interp(gc, gx, gy) if gc_ and gc is not None else 1.0)))
    if mode == "gc":
        cv = json.loads(Path(a.curve).read_text())
        x, y = np.asarray(cv["gc"], float), np.clip(np.asarray(cv["w"], float), 0, 1)
        return lambda L, gc: float(np.interp(gc, x, y))
    raise ValueError(mode)


def _select_chunk(args):
    import pysam
    path, person, region, mode, ns, default_share, out = args
    if not hasattr(_select_chunk, "reps"):
        _select_chunk.reps = repeat_table(person)
    reps = _select_chunk.reps
    w = weight_fn(mode, ns)
    c, s, e = region
    gcs = gc_cumsum(c) if (c in CHROMS and mode in ("gc", "curves")) else None
    dcut = default_share * CUT
    n_in = n_out = n_frag = 0
    with pysam.AlignmentFile(path, reference_filename=str(REF)) as a, \
            pysam.AlignmentFile(out, "wb", template=a, threads=1) as o:
        for r in a.fetch(c, s, e):
            if r.reference_start < s:                            # written by the chunk where it starts
                continue
            n_in += 1
            u = zlib.crc32(SALT + r.query_name.encode())
            f = _frag(r, reps, gcs) if mode in ("length", "curves") or gcs is not None else None   # flat: None
            if f is None:
                keep = u < dcut
            else:
                n_frag += 1
                keep = u < w(f[0], f[1]) * CUT
            if keep:
                o.write(r)
                n_out += 1
    return n_in, n_out, n_frag


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["stats", "select"])
    ap.add_argument("inp")
    ap.add_argument("person")
    ap.add_argument("out")
    ap.add_argument("--share", type=float, default=0.02)
    ap.add_argument("--mode", choices=["length", "gc", "flat", "curves"])
    ap.add_argument("--length-curve", help='curves mode: {"length": [...], "w": [...]}')
    ap.add_argument("--k", type=float, default=0.0)
    ap.add_argument("--lref", type=float, default=0.0)
    ap.add_argument("--curve")
    ap.add_argument("--default-share", type=float, default=1.0)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    regs = _regions(a.inp)
    t0 = time.time()
    if a.action == "stats" or a.mode in ("gc", "curves"):
        for c in CHROMS:                           # build once, before the workers read them
            gc_cumsum(c)
    if a.action == "stats":
        import polars as pl
        regs = [r for r in regs if r[0] in CHROMS]
        with ProcessPoolExecutor(a.workers) as ex:
            res = list(ex.map(_stats_chunk, [(a.inp, a.person, r, a.share) for r in regs]))
        pl.DataFrame({"length": np.concatenate([x[0] for x in res]), "gc": np.concatenate([x[1] for x in res]),
                      "tlen": np.concatenate([x[2] for x in res])}).write_parquet(a.out)
        print(f"stats {a.inp}: {sum(len(x[0]) for x in res):,} fragments in {time.time() - t0:.0f}s", flush=True)
        return
    out = Path(a.out)
    tmp = out.parent / f"{out.name}.chunks"
    tmp.mkdir(parents=True, exist_ok=True)
    ns = argparse.Namespace(k=a.k, lref=a.lref, curve=a.curve, length_curve=a.length_curve)
    jobs = [(a.inp, a.person, r, a.mode, ns, a.default_share, str(tmp / f"{i:05d}.bam")) for i, r in enumerate(regs)]
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(_select_chunk, jobs))
    files = [j[-1] for j in jobs]
    subprocess.run(["samtools", "cat", "-o", f"{out}.part", *files], check=True)
    os.replace(f"{out}.part", out)
    subprocess.run(["samtools", "index", "-@4", str(out)], check=True)
    for f in files:
        os.unlink(f)
    tmp.rmdir()
    n_in, n_out, n_frag = (sum(x[i] for x in res) for i in range(3))
    info = dict(inp=a.inp, mode=a.mode, k=a.k, lref=a.lref, curve=a.curve, default_share=a.default_share,
                records_in=n_in, records_out=n_out, share_out=n_out / max(1, n_in), proper_records=n_frag,
                seconds=round(time.time() - t0))
    Path(f"{out}.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), flush=True)


if __name__ == "__main__":
    sys.exit(main())

"""Plan 10b-4: count in-repeat reads (IRR) per catalogue repeat with the shipped rule and the experimental
error-tolerant rules (vntrlen/features/irr_rules.py), on the SAME reads, in one pass.

Reads: those overlapping each repeat, with vntrlen's own filters (no unmapped / secondary / supplementary /
duplicate) and, if --frac is given, vntrlen's own pair thinning (extract._Downsampled).  So the "kmer" counts must
equal vntrlen's saved irr_count / partial_repeat_count / anchored_irr_count for the same file (checked by
compare.py).  Only reads inside the repeats are read (no flank depth): minutes per file, not the ~13 min of a full
vntrlen run.

    python count_irr.py <alignment> <out.parquet> [--frac F --seed S] [--workers 6]

Columns per repeat: n_arr (reads overlapping it) and, per rule/cut-off, irr_<tag>, part_<tag>, anch_<tag>.
Also mc_* motif-composition features for the rules in MC_TAGS (same code as signals.py, gated by each rule).
"""
from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
PKG = HERE.parents[1]
ROOT = PKG.parents[1]
sys.path.insert(0, str(PKG))
from vntrlen import bed as bedmod, contigs, extract  # noqa: E402
from vntrlen.features import irr_rules as ir  # noqa: E402
from vntrlen.features.signals import _best_motif, build_motif_kmers  # noqa: E402

REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
LOCI = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1" / "loci.parquet"
K = 5
# tag: (score name, in-repeat cut, partial cut)
TAGS = {
    "kmer": ("kmer", 0.80, 0.30),
    "kcovq80": ("kcovq", 0.80, 0.30), "kcovq85": ("kcovq", 0.85, 0.30), "kcovq90": ("kcovq", 0.90, 0.30),
    "kcovq95": ("kcovq", 0.95, 0.30),
    "kcov85": ("kcov", 0.85, 0.30), "kcov90": ("kcov", 0.90, 0.30),
    "eh95": ("eh", 0.95, 0.70), "eh90": ("eh", 0.90, 0.70),
}
MC_TAGS = ["kmer", "kcovq85", "kcovq90"]

_ALN = _NAMES = None


def targets() -> list[dict]:
    loci = pl.read_parquet(LOCI, columns=["locus_id", "chrom", "start", "end", "period", "motifs"])
    return bedmod.to_targets(loci)


def _init(path: str, frac: float | None, seed: int):
    global _ALN, _NAMES
    import os
    if frac:
        os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{seed}"
    else:
        os.environ.pop(extract.DOWNSAMPLE_ENV, None)
    _ALN = extract._open(path, str(REF))
    _NAMES = contigs.ContigNames(_ALN.references)


class _MotifMatch:
    """signals._best_motif for every period-long window of a read at once (numpy; the same answers: the first
    motif with the fewest differences among motifs of the window's length)."""

    def __init__(self, motifs: list[str], period: int):
        self.p = period
        idx = [i for i, m in enumerate(motifs) if len(m) == period]
        self.idx = np.asarray(idx, dtype=np.int64)
        self.M = (np.frombuffer("".join(motifs[i] for i in idx).encode(), dtype=np.uint8).reshape(len(idx), period)
                  if idx else None)

    def read(self, seq: str) -> list[tuple[int, float]]:
        p = self.p
        nw = (len(seq) - p) // p + 1 if len(seq) >= p else 0
        if self.M is None or nw <= 0:
            return []
        W = np.frombuffer(seq[:nw * p].encode(), dtype=np.uint8).reshape(nw, p)
        D = (W[:, None, :] != self.M[None, :, :]).sum(2)
        j = D.argmin(1)
        d = D[np.arange(nw), j]
        return list(zip(self.idx[j].tolist(), (d / p).tolist()))


def _mc_read(seq, period, motifs):
    res = []
    for i in range(0, len(seq) - period + 1, period):
        mi, d = _best_motif(seq[i:i + period], motifs)
        if mi >= 0:
            res.append((mi, d / period))
    return res


def _mc(acc, res):
    acc["used"] += 1
    for mi, d in res:
        acc["idx"].append(mi)
        acc["mis"].append(d)


def _mc_out(row, tag, acc, motifs, consensus):
    if not acc["idx"]:
        return
    counts = np.bincount(np.asarray(acc["idx"]), minlength=len(motifs)).astype(float)
    p = counts / counts.sum()
    nz = p[p > 0]
    cons_i = motifs.index(consensus) if consensus in motifs else 0
    unif = np.full_like(p, 1.0 / len(p))
    row.update({f"mc_n_reads_used_{tag}": acc["used"], f"mc_n_motifs_observed_{tag}": int((counts > 0).sum()),
                f"mc_entropy_{tag}": float(-(nz * np.log2(nz)).sum()), f"mc_frac_top_motif_{tag}": float(p.max()),
                f"mc_frac_ref_consensus_{tag}": float(p[cons_i]) if cons_i < len(p) else None,
                f"mc_divergence_from_ref_{tag}": float(0.5 * np.abs(p - unif).sum()),
                f"mc_mean_unit_mismatch_{tag}": float(np.mean(acc["mis"])) if acc["mis"] else None})


def _work(chunk):
    rows = []
    t_read = 0
    for lc in chunk:
        row = {"locus_id": lc["locus_id"], "n_arr": 0}
        for t in TAGS:
            row[f"irr_{t}"] = row[f"part_{t}"] = row[f"anch_{t}"] = 0
        rows.append(row)
        c = _NAMES.get(lc["chrom"])
        motifs = [m for m in (lc.get("motifs") or []) if m]
        consensus = lc.get("consensus") or (motifs[0] if motifs else "")
        if c is None or not (motifs or consensus):
            row["ok"] = False
            continue
        row["ok"] = True
        a0, a1, period = int(lc["array_start0"]), int(lc["array_end0"]), int(lc["period"] or 0)
        kmers = build_motif_kmers(motifs or [consensus], K)
        eh = ir.EHPurity(motifs or [consensus])
        mc = {t: {"used": 0, "idx": [], "mis": []} for t in MC_TAGS}
        mm = _MotifMatch(motifs, period) if period and motifs else None
        for r in _ALN.fetch(c, max(0, a0 - 1), a1 + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            rs, re = r.reference_start, r.reference_end
            if re is None or not (rs < a1 and re > a0):
                continue
            row["n_arr"] += 1
            t_read += 1
            seq = r.query_sequence or ""
            L = len(seq)
            hit, n, unc = ir.kmer_hits_and_cover(seq, kmers, K)
            q = r.query_qualities
            s = {"kmer": hit / n if n else 0.0,
                 "kcov": (L - len(unc)) / L if L else 0.0,
                 "kcovq": ir.kcov_score(seq, q, kmers, K, unc=unc) if L else 0.0,
                 "eh": eh.score01(seq, q) if n and hit >= 0.2 * n else 0.0}
            mcres = None
            anch = r.is_paired and (r.mate_is_unmapped or r.next_reference_id != r.reference_id)
            for t, (nm, cut, pc) in TAGS.items():
                v = s[nm]
                if v >= cut:
                    row[f"irr_{t}"] += 1
                    if anch:
                        row[f"anch_{t}"] += 1
                elif v >= pc:
                    row[f"part_{t}"] += 1
                if t in mc and v >= pc and period and L >= period and motifs:
                    if mcres is None:
                        mcres = mm.read(seq)
                    _mc(mc[t], mcres)
        for t in MC_TAGS:
            _mc_out(row, t, mc[t], motifs, consensus)
    return rows


def run(path: str, out: Path, frac: float | None, seed: int, workers: int, loci: set | None = None) -> pl.DataFrame:
    tg = targets()
    if loci:
        tg = [t for t in tg if t["locus_id"] in loci]
    # interleave so long repeats spread over workers
    n = workers * 40
    chunks = [tg[i::n] for i in range(n)]
    t0 = time.time()
    rows = []
    with ProcessPoolExecutor(workers, initializer=_init, initargs=(path, frac, seed)) as ex:
        for part in ex.map(_work, chunks):
            rows.extend(part)
    df = pl.DataFrame(rows, infer_schema_length=None)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.write_parquet(out)
    print(f"{path}: {df.height:,} repeats, {int(df['n_arr'].sum()):,} reads in {time.time() - t0:.0f}s", flush=True)
    return df


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("alignment")
    ap.add_argument("out")
    ap.add_argument("--frac", type=float)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--n-loci", type=int, help="first N repeats only (speed test)")
    a = ap.parse_args()
    loci = None
    if a.n_loci:
        loci = {t["locus_id"] for t in targets()[::max(1, 60504 // a.n_loci)]}
    run(a.alignment, Path(a.out), a.frac, a.seed, a.workers, loci)


if __name__ == "__main__":
    main()

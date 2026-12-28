"""Learn a person's sequencing traits from their real 1000 Genomes CRAM, as NEAT 4.8.1 model files.

  fragment lengths  histogram of fragment lengths of proper, primary, non-duplicate pairs (one count per
                    pair, the leftmost mate's TLEN) in 600 random 100 kb autosomal windows
                    -> fraglen.pickle.gz (empirical_models.EmpiricalFragmentLengthModel)
  GC coverage       NEAT places fragments with a weight set by the GC share of the window
                    [start, start + W).  W = the person's middle fragment length, so the window is
                    the fragment.  weight(g) = share of real fragments whose window has GC g
                    / share of genome positions (same windows, no N) with GC g; scaled to max 1;
                    GC levels with too little data take the nearest reliable value.
                    -> gc.pickle.gz (NEAT GCBiasModel format)
  errors/qualities  NEAT model-seq-err on 2 M read pairs of chr20 (primary, non-duplicate), with the
                    data's own quality levels -> seqerr.p.gz
  extras            duplicate share and quality levels, for the record -> traits.json

    python learn_models.py HG00514 [...]      (sim env)
-> work/simulation/models/<sample>/
"""
from __future__ import annotations

import argparse
import gzip
import json
import pickle
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pysam

from common import CRAM, REF, SIM, WORK, log, sh

sys.path.insert(0, str(Path(__file__).resolve().parent))
from empirical_models import EmpiricalFragmentLengthModel  # noqa: E402

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
N_WIN, WIN = 600, 100_000
MAX_TLEN = 2000
SEED = 20261228
SEG, PILEUP = 1000, 3.0
MIN_OBS = 200          # GC levels with fewer real fragments than this take the nearest reliable weight


def fragments(sid: str) -> dict:
    ref = pysam.FastaFile(str(REF))
    lens = {c: ref.get_reference_length(c) for c in AUTOSOMES}
    rng = random.Random(SEED)
    tot = sum(lens.values())
    wins = []
    for _ in range(N_WIN):
        x = rng.uniform(0, tot)
        for c in AUTOSOMES:
            if x < lens[c]:
                s = int(x) - int(x) % 1000
                wins.append((c, s, min(lens[c], s + WIN)))
                break
            x -= lens[c]
    wins.sort()
    tl = Counter()
    starts: list[tuple[int, int, int]] = []     # (window index, start offset in window seq, tlen)
    n_reads = n_dup = 0
    with pysam.AlignmentFile(str(CRAM / f"{sid}.cram"), "rc", reference_filename=str(REF)) as aln:
        for wi, (c, s, e) in enumerate(wins):
            for r in aln.fetch(c, s, e):
                if r.is_secondary or r.is_supplementary or r.is_unmapped:
                    continue
                if r.reference_start < s or r.reference_start >= e:
                    continue
                n_reads += 1
                if r.is_duplicate:
                    n_dup += 1
                    continue
                if r.is_qcfail or not r.is_proper_pair or r.template_length <= 0:
                    continue
                t = r.template_length
                if t < MAX_TLEN:
                    tl[t] += 1
                    starts.append((wi, r.reference_start - s, t))
    lengths = np.array(sorted(tl))
    counts = np.array([tl[x] for x in lengths], dtype=float)
    cum = np.cumsum(counts) / counts.sum()
    median = int(lengths[np.searchsorted(cum, 0.5)])
    W = int(round(median / 10) * 10)
    # GC of [start, start + W) for real fragments vs all positions of the same windows.  1 kb segments
    # with more than PILEUP x the median number of fragment starts are left out of both counts: those are
    # collapsed repeats (e.g. satellite arrays) where reads from many genome copies pile onto one
    # reference copy; the simulation gets those reads from the assembly's own copies instead.
    by_win: dict[int, np.ndarray] = {}
    for wi, off, _t in starts:
        by_win.setdefault(wi, []).append(off)
    by_win = {k: np.array(v) for k, v in by_win.items()}
    seg_counts = {wi: np.bincount(by_win.get(wi, np.array([], int)) // SEG, minlength=(e - s) // SEG + 1)
                  for wi, (c, s, e) in enumerate(wins)}
    allc = np.concatenate([v[:-1] for v in seg_counts.values()])
    cap = PILEUP * float(np.median(allc[allc > 0]))
    obs = np.zeros(101)
    exp = np.zeros(101)
    n_seg_dropped = 0
    for wi, (c, s, e) in enumerate(wins):
        seq = np.frombuffer(ref.fetch(c, s, min(lens[c], e + W)).upper().encode(), dtype=np.uint8)
        gc = np.concatenate([[0], np.cumsum((seq == 67) | (seq == 71))])
        nn = np.concatenate([[0], np.cumsum(seq == 78)])
        npos = min(e - s, len(seq) - W)
        if npos <= 0:
            continue
        p = np.arange(npos)
        g = gc[p + W] - gc[p]
        ok = (nn[p + W] - nn[p]) == 0
        high = seg_counts[wi] > cap
        n_seg_dropped += int(high.sum())
        ok &= ~high[p // SEG]
        exp += np.bincount(np.rint(g[ok] * 100 / W).astype(int), minlength=101)[:101]
        if wi in by_win:
            o = by_win[wi][by_win[wi] < npos]
            if len(o):
                o = o[ok[o]]
                obs += np.bincount(np.rint(g[o] * 100 / W).astype(int), minlength=101)[:101]
    with np.errstate(divide="ignore", invalid="ignore"):
        w = (obs / obs.sum()) / (exp / exp.sum())
    good = (obs >= MIN_OBS) & (exp > 0)
    idx = np.where(good)[0]
    for i in range(101):
        if not good[i]:
            w[i] = w[idx[np.argmin(np.abs(idx - i))]]
    w = w / w.max()
    return dict(lengths=lengths, counts=counts, median=median, W=W, gc_weights=w, gc_obs=obs, gc_exp=exp,
                n_windows=len(wins), n_seg_dropped=n_seg_dropped, n_reads=n_reads, dup_share=n_dup / max(1, n_reads), n_pairs=int(counts.sum()))


def seq_errors(sid: str, out: Path) -> list[int]:
    fq1, fq2 = out / "chr20_r1.fq.gz", out / "chr20_r2.fq.gz"
    if not fq1.exists():
        sh(f"{SIM}/samtools view -u -F 0xF0C -f 1 -T {REF} {CRAM / (sid + '.cram')} chr20 | "
           f"{SIM}/samtools collate -u -O -@4 - {out}/collate | "
           f"{SIM}/samtools fastq -@4 -1 {fq1} -2 {fq2} -0 /dev/null -s /dev/null -n - 2>/dev/null")
    quals = Counter()
    with pysam.FastxFile(str(fq1)) as fh:
        for i, rec in enumerate(fh):
            quals.update(rec.quality)
            if i >= 200_000:
                break
    levels = sorted(ord(q) - 33 for q in quals)
    if not (out / "seqerr.p.gz").exists():
        sh(f"{SIM}/neat --no-log model-seq-err -i {fq1} {fq2} -Q {' '.join(map(str, levels))} -m 2000000 "
           f"-o {out} -p seqerr > {out}/model_seq_err.log 2>&1")
    return levels


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    a = ap.parse_args()
    from neat.models import GCBiasModel
    for sid in a.people:
        out = WORK / "models" / sid
        out.mkdir(parents=True, exist_ok=True)
        if (out / "traits.json").exists():
            continue
        log(f"{sid}: fragments and GC")
        f = fragments(sid)
        with gzip.open(out / "fraglen.pickle.gz", "wb") as fh:
            pickle.dump(EmpiricalFragmentLengthModel(f["lengths"], f["counts"]), fh)
        GCBiasModel(f["gc_weights"], f["W"]).save(out / "gc.pickle.gz")
        np.savez(out / "fragments.npz", lengths=f["lengths"], counts=f["counts"], gc_obs=f["gc_obs"],
                 gc_exp=f["gc_exp"], gc_weights=f["gc_weights"])
        log(f"{sid}: sequencing errors (NEAT model-seq-err)")
        levels = seq_errors(sid, out)
        m = pickle.load(gzip.open(out / "seqerr.p.gz"))
        traits = dict(sample_id=sid, fragment_median=f["median"], fragment_mean=float(
            (f["lengths"] * f["counts"]).sum() / f["counts"].sum()), gc_window=f["W"], n_pairs=f["n_pairs"],
            duplicate_share=round(f["dup_share"], 4), gc_pileup_segments_dropped=f["n_seg_dropped"], quality_levels=levels,
            avg_seq_error=float(m["error_model1"].average_error),
            gc_weight_at=dict((str(g), round(float(f["gc_weights"][g]), 3)) for g in (20, 30, 40, 50, 60, 70)))
        (out / "traits.json").write_text(json.dumps(traits, indent=1))
        log(f"{sid}: {traits}")


if __name__ == "__main__":
    main()

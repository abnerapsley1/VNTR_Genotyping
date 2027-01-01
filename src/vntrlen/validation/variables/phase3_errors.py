"""Phase 3, section 8 step 1 of docs/variable_decomposition_plan.md: measure each real dataset's reading-error
pattern and read traits OUTSIDE repeats, from read copies we already have.  Nothing is changed or re-aligned.

Windows: the same N_WIN windows of WBP bases for every dataset, picked at random (fixed seed) among autosomal
catalogue repeats: the window starts FLANK_GAP bases after the repeat's end, and no catalogue repeat lies within
1 kb of it.  All of them sit inside regions.bed, so every read copy (even the region-only ones) covers them.

Per dataset, primary mapped reads starting in the window, MAPQ >= 30 for the error measures:
  * wrong bases per aligned base, overall and by sequencing cycle (reverse reads counted from their own start);
    reference positions where >= 20% of reads (>= 4 reads) disagree are the person's own variants and are left out;
  * extra/missing base events per 1,000 aligned bases, inside runs of one letter (>= 4) and outside them
    (again leaving out sites where >= 20% of reads carry the same event);
  * read length spread (full length incl. clipped bases), soft-clipped share, MAPQ-0 share, duplicate flag share,
    middle fragment length (proper pairs).
Different files were aligned by different tools (Google bwa, NIST novoalign, GIAB v3 pipeline, Ultima); the
N2/N5 files are also measured after re-alignment with vntrlen's BWA (rl150) as an aligner check.

    python phase3_errors.py [ids ...] [--procs 4]       (vntrlen env python; runs inside the shared job slot)
-> work/variables/machine/phase3/errors.tsv  and  errors_by_cycle.tsv
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import random
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase3 as p3  # noqa: E402

OUT = p3.VARW / "machine" / "phase3"
KEEP = p3.VAL / "work" / "platform" / "reads" / "keep"
N_WIN, WBP, FLANK_GAP, SEED = 800, 2000, 3000, 11
MAXC = 320

# id: (person, what, path)
def datasets() -> dict:
    d = {}
    for k, what in [("A0", "NovaSeq PCR-free (Google 30x)"), ("A1", "NovaSeq PCR-plus (Google 30x)"),
                    ("A2", "HiSeq X PCR-free (Google 30x)"), ("A3", "HiSeq X PCR-plus (Google 30x)"),
                    ("C0", "NovaSeq PCR-free (Google 30x)"), ("C1", "NovaSeq PCR-plus (Google 30x)"),
                    ("C2", "HiSeq X PCR-free (Google 30x)"), ("C3", "HiSeq X PCR-plus (Google 30x)"),
                    ("D", "Ultima UG100 single-end"), ("G", "HiSeq 2500 PCR-free 2x126 (HGSVC)")]:
        person = {"A": "HG002", "C": "HG005", "D": "HG002", "G": "HG00514"}[k[0]]
        d[k] = (person, what, KEEP / f"{k}.cram")
    for s in ("N2", "N5", "P2", "P5", "W2", "ES2", "EL2", "ES5", "EL5"):
        d[s] = (p3.SOURCES[s][0], p3.SOURCES[s][1], p3.P3 / "reads" / s)
    for s in ("N2", "N5"):
        d[f"{s}.bwa"] = (p3.SOURCES[s][0], "same reads as " + s + ", re-aligned by vntrlen's BWA (cut to 150)",
                         p3.P3 / "reads" / s / "rl150.cram")
    return d


def path_of(p: Path) -> Path | None:
    if p.is_dir():
        try:
            return p3.orig_path(p.name)
        except FileNotFoundError:
            return None
    return p if p.exists() else None


def windows() -> list[tuple[str, int, int]]:
    loci = pl.read_csv(p3.VARW / "read_length" / "phase3" / "vntrlen" / "N5.orig_f49.tsv", separator="\t",
                       columns=["chrom", "start", "end"])
    auto = {f"chr{i}" for i in range(1, 23)}
    loci = loci.filter(pl.col("chrom").is_in(list(auto))).sort("chrom", "start")
    by = {}
    for c, s, e in loci.iter_rows():
        by.setdefault(c, []).append((s, e))
    cand = []
    for c, iv in by.items():
        ss = np.array([s for s, _ in iv])
        ee = np.array([e for _, e in iv])
        for s, e in iv:
            ws, we = e + FLANK_GAP, e + FLANK_GAP + WBP
            if not ((ss < we + 1000) & (ee > ws - 1000)).any():
                cand.append((c, ws, we))
    rng = random.Random(SEED)
    return sorted(rng.sample(cand, N_WIN))


def homopolymer_mask(seq: str, k: int = 4) -> np.ndarray:
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    m = np.zeros(len(a), bool)
    i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and a[j + 1] == a[i]:
            j += 1
        if j - i + 1 >= k and a[i] != ord("N"):
            m[i:j + 1] = True
        i = j + 1
    return m


def measure(did: str) -> tuple[dict, np.ndarray, np.ndarray]:
    person, what, p = datasets()[did]
    path = path_of(p)
    ref = pysam.FastaFile(str(p3.REF))
    cyc_n = np.zeros(MAXC)
    cyc_mm = np.zeros(MAXC)
    n = n_q = dup = mq0 = clip = 0
    alb = mm = 0
    ind_in = ind_out = hp_b = nhp_b = 0
    lens, frag = [], []
    t0 = time.time()
    mode = "rc" if str(path).endswith(".cram") else "rb"
    with pysam.AlignmentFile(str(path), mode, reference_filename=str(p3.REF)) as a:
        for c, s, e in windows():
            pad = 400
            off = s - pad
            ws = ref.fetch(c, off, e + pad).upper()
            wa = np.frombuffer(ws.encode(), dtype=np.uint8)
            hp = homopolymer_mask(ws)
            L = len(ws)
            cov = np.zeros(L, np.int32)
            mmc = np.zeros(L, np.int32)
            reads = []                                # (ref idx array of mismatches, cycles, indel list, aligned idx)
            indc: dict[tuple, int] = {}
            for r in a.fetch(c, s, e):
                if r.is_unmapped or r.is_secondary or r.is_supplementary or r.reference_start < s:
                    continue
                n += 1
                if r.is_duplicate:
                    dup += 1
                    continue
                mq0 += r.mapping_quality == 0
                ct = r.cigartuples or []
                clip += any(op == 4 for op, _ in ct)
                rl = r.infer_read_length() or 0
                lens.append(rl)
                if r.is_paired and r.is_proper_pair and r.is_read1 and r.template_length:
                    frag.append(abs(r.template_length))
                if r.mapping_quality < 30 or not r.query_sequence:
                    continue
                n_q += 1
                pairs = np.array(r.get_aligned_pairs(matches_only=True), dtype=np.int64)
                if len(pairs) == 0:
                    continue
                k = pairs[:, 1] - off
                ok = (k >= 0) & (k < L)
                qp, k = pairs[ok, 0], k[ok]
                q = np.frombuffer(r.query_sequence.encode(), dtype=np.uint8)
                bad = (q[qp] != wa[k]) & (wa[k] != ord("N")) & (q[qp] != ord("N"))
                lead = ct[0][1] if ct and ct[0][0] == 5 else 0          # hard clip before the read
                full = rl
                cyc = (full - 1 - (qp + lead)) if r.is_reverse else (qp + lead)
                np.add.at(cov, k, 1)
                np.add.at(mmc, k[bad], 1)
                ev = []
                rp = r.reference_start
                for op, ln in ct:
                    if op in (0, 7, 8):
                        rp += ln
                    elif op == 2:
                        ev.append((rp - off, "D", ln))
                        rp += ln
                    elif op == 1:
                        ev.append((rp - off, "I", ln))
                    elif op == 3:
                        rp += ln
                for x in ev:
                    indc[x] = indc.get(x, 0) + 1
                reads.append((k, bad, cyc, ev))
            var = (cov >= 4) & (mmc >= 0.2 * np.maximum(cov, 1))
            for k, bad, cyc, ev in reads:
                keep = ~var[k] & (wa[k] != ord("N"))
                kk, bb, cc = k[keep], bad[keep], np.clip(cyc[keep], 0, MAXC - 1)
                alb += len(kk)
                mm += int(bb.sum())
                np.add.at(cyc_n, cc, 1)
                np.add.at(cyc_mm, cc[bb], 1)
                hp_b += int(hp[kk].sum())
                nhp_b += int((~hp[kk]).sum())
                for x in ev:
                    i = x[0]
                    if i < 0 or i >= L or (cov[i] >= 4 and indc[x] >= 0.2 * cov[i]):
                        continue
                    inhp = hp[i] or (i > 0 and hp[i - 1])
                    ind_in += inhp
                    ind_out += not inhp
    lens = np.array(lens) if lens else np.zeros(1)
    frag = np.array(frag) if frag else np.zeros(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        pr = cyc_mm / cyc_n
    top = int(np.percentile(lens, 50))
    first10 = float(np.nansum(cyc_mm[:10]) / max(1, cyc_n[:10].sum()))
    last10 = float(cyc_mm[max(0, top - 10):top].sum() / max(1, cyc_n[max(0, top - 10):top].sum()))
    row = dict(id=did, person=person, what=what, file=str(path), reads=n, reads_mapq30=n_q,
               wrong_base_per_1000=1000 * mm / max(1, alb), wrong_first10_per_1000=1000 * first10,
               wrong_last10_per_1000=1000 * last10,
               indel_per_1000_in_runs=1000 * ind_in / max(1, hp_b), indel_per_1000_outside_runs=1000 * ind_out / max(1, nhp_b),
               read_len_p5=float(np.percentile(lens, 5)), read_len_median=float(np.median(lens)),
               read_len_p95=float(np.percentile(lens, 95)),
               share_reads_shorter_than_median_minus_10=float((lens < np.median(lens) - 10).mean()),
               soft_clipped_share=clip / max(1, n - dup), mapq0_share=mq0 / max(1, n - dup),
               duplicate_flag_share=dup / max(1, n), fragment_median=float(np.median(frag)),
               minutes=round((time.time() - t0) / 60, 1))
    return row, cyc_n, cyc_mm


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="*")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--no-slot", action="store_true", help="for a tiny test only")
    a = ap.parse_args()
    ds = datasets()
    ids = [i for i in (a.ids or ds) if path_of(ds[i][2]) is not None]
    missing = [i for i in (a.ids or ds) if i not in ids]
    if missing:
        p3.log(f"errors: not available yet, skipped: {missing}")
    OUT.mkdir(parents=True, exist_ok=True)
    windows()                                             # fail early
    ctx = p3.slot() if not a.no_slot else __import__("contextlib").nullcontext()
    with ctx:
        with mp.get_context("spawn").Pool(a.procs) as pool:
            res = pool.map(measure, ids, chunksize=1)
    rows = [r for r, _, _ in res]
    cyc = pl.DataFrame([dict(id=i, cycle=c + 1, bases=int(n), wrong=int(m)) for i, (_, cn, cm) in zip(ids, res)
                        for c, (n, m) in enumerate(zip(cn, cm)) if n > 0])
    t = OUT / "errors.tsv"
    new = pl.DataFrame(rows)
    if t.exists():                                         # add / replace rows, never drop other ids
        old = pl.read_csv(t, separator="\t")
        new = pl.concat([old.filter(~pl.col("id").is_in(ids)), new], how="diagonal_relaxed")
        oc = pl.read_csv(OUT / "errors_by_cycle.tsv", separator="\t")
        cyc = pl.concat([oc.filter(~pl.col("id").is_in(ids)), cyc])
    new.write_csv(t, separator="\t", float_precision=4)
    cyc.write_csv(OUT / "errors_by_cycle.tsv", separator="\t")
    for r in rows:
        p3.log(f"errors {r['id']}: {r}")


if __name__ == "__main__":
    main()

"""Regions-only simulation (plan decision 2): simulate only the parts of each haplotype that correspond to
what vntrlen reads (catalogue repeats +/- the 11 kb extraction padding, plus vntrlen's depth windows:
validation/run_platform.regions_bed, 918 Mb of GRCh38 in 32,172 merged intervals), then process them
exactly like the whole-genome simulation and compare.

The GRCh38 intervals are carried to each haplotype through the haplotype's own alignment to GRCh38
(truth.py: minimap2 asm20), +/- 1 kb so fragments at the edges are whole.  NEAT's GC weights average to 1
over whatever it simulates, so the coverage setting is scaled by (mean GC weight over the segments /
mean GC weight over the whole haplotype) to give the segments the coverage they get in the whole genome.

    python regions_only.py HG00514 ... [--threads 24]          (vntrlen env python; NEAT from the sim env)
-> work/simulation/regions/<sample>.<h>.fa (segments), work/simulation/reads/regions/..., cram/regions/...
"""
from __future__ import annotations

import argparse
import bisect
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pysam

from common import SIM, WORK, haplotypes, log, real_depth, sh
from simulate import align, record, simulate_hap

HERE = Path(__file__).resolve().parent
BED = WORK / "meta" / "regions_grch38.bed"
EDGE = 1000
TAG = "regions"


def lift(sid: str, h: int) -> list[tuple[str, int, int]]:
    """GRCh38 intervals -> (contig, start, end) segments of haplotype h (original contig orientation)."""
    bam = WORK / "truth" / f"{sid}.{h}.bam"
    fa = haplotypes(sid)[h]
    if not Path(f"{fa}.fai").exists():
        sh(f"{SIM}/samtools faidx {fa}")
    clen = dict(l.split("\t")[:2] for l in open(f"{fa}.fai"))
    regions: dict[str, list[tuple[int, int]]] = {}
    for line in open(BED):
        c, s, e = line.split("\t")[:3]
        regions.setdefault(c, []).append((int(s), int(e)))
    segs: dict[str, list[list[int]]] = {}
    with pysam.AlignmentFile(str(bam)) as a:
        for r in a.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.reference_name not in regions:
                continue
            rs, re_ = r.reference_start, r.reference_end
            regs = regions[r.reference_name]
            i = bisect.bisect_left(regs, (rs - 10_000_000, 0))
            hits = []
            for s, e in regs[i:]:
                if s >= re_:
                    break
                if e > rs:
                    hits.append((max(s, rs), min(e, re_)))
            if not hits:
                continue
            ct = r.cigartuples
            lead_hard = ct[0][1] if ct[0][0] == 5 else 0
            # ref/query position at the start of each op
            rpos, qpos, rp, qp = [], [], rs, lead_hard
            for op, n in ct:
                rpos.append(rp)
                qpos.append(qp)
                if op in (0, 7, 8):
                    rp += n
                    qp += n
                elif op in (2, 3):
                    rp += n
                elif op in (1, 4):
                    qp += n
            rpos, qpos = np.array(rpos), np.array(qpos)
            ops = np.array([op for op, _ in ct])
            L = int(clen[r.query_name])

            def q_at(x: int) -> int:
                k = int(np.searchsorted(rpos, x, side="right") - 1)
                return int(qpos[k] + (x - rpos[k] if ops[k] in (0, 7, 8) else 0))
            for s, e in hits:
                qs, qe = q_at(s), q_at(e)
                if r.is_reverse:
                    qs, qe = L - qe, L - qs
                segs.setdefault(r.query_name, []).append([max(0, qs - EDGE), min(L, qe + EDGE)])
    out = []
    for c, v in segs.items():
        v.sort()
        m = [v[0]]
        for s, e in v[1:]:
            if s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out += [(c, s, e) for s, e in m if e > s]
    return out


def mean_gc_weight(fa: Path, gc_model_path: Path) -> float:
    r = subprocess.run([f"{SIM}/python", "-c",
                        "import sys; from neat.models import GCBiasModel; "
                        "from neat.model_gc_bias import compute_genome_wide_gc_mean_weight as f; "
                        "print(f(sys.argv[1], GCBiasModel.from_file(sys.argv[2])))", str(fa), str(gc_model_path)],
                       capture_output=True, text=True, check=True)
    return float(r.stdout.strip().splitlines()[-1])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="+")
    ap.add_argument("--threads", type=int, default=24)
    a = ap.parse_args()
    for sid in a.people:
        models = WORK / "models" / sid
        fqs = []
        for h, fa_gz in enumerate(haplotypes(sid)):
            seg_fa = WORK / "regions" / f"{sid}.{h}.fa"
            meta = WORK / "regions" / f"{sid}.{h}.json"
            if not meta.exists():
                t0 = time.time()
                seg_fa.parent.mkdir(parents=True, exist_ok=True)
                segs = lift(sid, h)
                with pysam.FastaFile(str(fa_gz)) as src, open(seg_fa, "w") as fo:
                    for c, s, e in segs:
                        fo.write(f">{c}:{s}-{e}\n{src.fetch(c, s, e).upper()}\n")
                sh(f"{SIM}/samtools faidx {seg_fa}")
                tmp_full = WORK / "tmp" / f"{sid}.{h}.gcw.fa"
                sh(f"zcat -f {fa_gz} > {tmp_full}")
                w_all = mean_gc_weight(tmp_full, models / "gc.pickle.gz")
                tmp_full.unlink()
                w_seg = mean_gc_weight(seg_fa, models / "gc.pickle.gz")
                bp = sum(e - s for _, s, e in segs)
                meta.write_text(json.dumps(dict(n_segments=len(segs), bp=bp, mean_gc_weight_segments=w_seg,
                                                mean_gc_weight_haplotype=w_all, coverage_scale=w_seg / w_all), indent=1))
                record(sid, TAG, f"lift_hap{h}", time.time() - t0, n_segments=len(segs), bp=bp)
                log(f"{sid}.{h}: {len(segs):,} segments, {bp / 1e6:.0f} Mb, GC weight scale {w_seg / w_all:.4f}")
            m = json.loads(meta.read_text())
            cov = m["coverage_scale"] * real_depth(sid) / 2
            fqs += simulate_hap(sid, h, seg_fa, cov, TAG, a.threads, models)
        align(sid, TAG, fqs, a.threads)


if __name__ == "__main__":
    main()

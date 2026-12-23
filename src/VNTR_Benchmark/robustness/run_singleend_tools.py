"""Single-end check for GangSTR: the same reads with the pairing removed, exactly as
src/vntrlen/validation/run_singleend.py made them for vntrlen (pairing flags cleared, mate fields
blanked, MC/MQ/ms tags dropped, reads of a pair renamed <name>_1 / <name>_2; secondary and
supplementary records dropped), but over GangSTR's region set (repeats +/- 20 kb, common.PAD) so
that GangSTR's coverage estimate sees the same neighbourhood as in its original run.
danbing-tk: n/a (it pairs reads by name and never uses unpaired reads).

The repeat-regions-only single-end copy vntrlen used (validation/work/singleend/<s>.se.cram) is
hard-linked into validation/work/platform/reads/keep/ as singleend_<s>.se.cram for later work.

    python run_singleend_tools.py [HG00099] [--jobs 8]
-> work/robustness/gangstr/singleend/<sample>.tsv
"""
from __future__ import annotations

import argparse
import os
import shutil
import time

import pysam

from common import REF, CRAM, ROOT, SAMTOOLS, W, infer_sex, log, padded_bed, run_gangstr_fallback, sh, write_json

VAL = ROOT / "src" / "vntrlen" / "validation"
KEEP = VAL / "work" / "platform" / "reads" / "keep"
PAIR_BITS = 0x1 | 0x2 | 0x8 | 0x20 | 0x40 | 0x80


def unpaired_bam(sample: str, tmp):
    tmp.mkdir(parents=True, exist_ok=True)
    sub, dest = tmp / "regions.bam", tmp / "se.bam"
    sh(f"{SAMTOOLS} view -@8 -b -M -L {padded_bed()} -T {REF} -o {sub} {CRAM / (sample + '.cram')}")
    n = 0
    with pysam.AlignmentFile(str(sub), "rb", threads=4) as fin, \
            pysam.AlignmentFile(str(dest), "wb", template=fin, threads=4) as fout:
        for r in fin:
            if r.is_secondary or r.is_supplementary:
                continue
            if r.is_paired:
                r.query_name = f"{r.query_name}_{1 if r.is_read1 else 2}"
            r.flag = r.flag & ~PAIR_BITS
            r.next_reference_id, r.next_reference_start, r.template_length = -1, -1, 0
            for t in ("MC", "MQ", "ms"):
                if r.has_tag(t):
                    r.set_tag(t, None)
            fout.write(r)
            n += 1
    sub.unlink()
    pysam.index(str(dest))
    log(f"singleend {sample}: {n:,} reads unpaired")
    return dest


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("people", nargs="*", default=["HG00099"])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    for s in a.people:
        se = VAL / "work" / "singleend" / f"{s}.se.cram"
        KEEP.mkdir(parents=True, exist_ok=True)
        for src, name in ((se, f"singleend_{s}.se.cram"), (f"{se}.crai", f"singleend_{s}.se.cram.crai")):
            if os.path.exists(src) and not (KEEP / name).exists():
                os.link(src, KEEP / name)
        dest = W / "gangstr" / "singleend" / f"{s}.tsv"
        if dest.exists():
            continue
        t0 = time.time()
        tmp = W / "reads" / f"singleend_{s}"
        bam = unpaired_bam(s, tmp)
        sex = infer_sex(str(CRAM / f"{s}.cram"))
        dest.parent.mkdir(parents=True, exist_ok=True)
        n, how = run_gangstr_fallback(bam, s, sex, dest, a.jobs, read_length=150)
        write_json(dest.with_suffix(".settings.json"), dict(settings=how))
        shutil.rmtree(tmp)
        log(f"singleend gangstr {s}: {n:,} records ({how}) in {(time.time() - t0) / 60:.0f} min")


if __name__ == "__main__":
    main()

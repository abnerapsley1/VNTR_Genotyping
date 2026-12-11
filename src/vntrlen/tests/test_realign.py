"""Realignment of a BAM from another build (needs bwa and samtools; skipped without them)."""
import random
import shutil
import subprocess

import pysam
import pytest

from vntrlen import align
from vntrlen.samples import Sample

pytestmark = pytest.mark.skipif(not (shutil.which("bwa") and shutil.which("samtools")),
                                reason="bwa/samtools not on PATH")


def _write_fa(path, name, seq):
    path.write_text(f">{name}\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")
    pysam.faidx(str(path))
    return path


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_realign_bam_to_another_build(tmp_path):
    rng = random.Random(1)
    genome = "".join(rng.choice("ACGT") for _ in range(30000))
    old = _write_fa(tmp_path / "old.fa", "chr1", genome)               # "hg19"
    new = _write_fa(tmp_path / "new.fa", "chr1", "A" * 0 + "".join(rng.choice("ACGT") for _ in range(700)) + genome)
    # 200 read pairs from the genome, aligned to the old build
    with open(tmp_path / "r1.fq", "w") as f1, open(tmp_path / "r2.fq", "w") as f2:
        for i in range(200):
            s = rng.randint(0, len(genome) - 400)
            frag = genome[s:s + 400]
            f1.write(f"@p{i}\n{frag[:100]}\n+\n{'I' * 100}\n")
            f2.write(f"@p{i}\n{_rc(frag)[:100]}\n+\n{'I' * 100}\n")
    old_bam = tmp_path / "old.bam"
    subprocess.run(["bwa", "index", str(old)], check=True, capture_output=True)
    subprocess.run(f"bwa mem {old} {tmp_path}/r1.fq {tmp_path}/r2.fq 2>/dev/null | samtools sort -o {old_bam} - "
                   f"&& samtools index {old_bam}", shell=True, check=True)
    out = align.realign_sample(Sample("s1", alignment=str(old_bam)), new, tmp_path / "work", threads=2)
    with pysam.AlignmentFile(str(old_bam)) as a, pysam.AlignmentFile(out, reference_filename=str(new)) as b:
        before = {(r.query_name, r.is_read1): r.reference_start for r in a if not r.is_unmapped}
        after = {(r.query_name, r.is_read1): r.reference_start for r in b if not r.is_unmapped}
        assert b.header.to_dict()["RG"][0]["SM"] == "s1"
    assert len(after) == len(before) == 400
    assert all(after[k] == v + 700 for k, v in before.items())       # same reads, new coordinates
    # cached: a second call returns the same file without realigning
    assert align.realign_sample(Sample("s1", alignment=str(old_bam)), new, tmp_path / "work", threads=2) == out

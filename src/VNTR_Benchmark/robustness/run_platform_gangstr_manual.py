"""GangSTR on a platform dataset whose reads it cannot size by itself (D, Ultima: single-end,
variable-length reads -> "Error extracting read length", no calls with default settings).
Re-downloads the file, makes the same +/-20 kb region BAM as run_platform_tools.gangstr and reruns
GangSTR with the read length vntrlen measured for the file (run_info.json profile.read_length) and
a typical fragment size (common.SE_FRAGMENT). The default-settings result is kept as
<person>.default_settings.tsv (0 calls).

    python run_platform_gangstr_manual.py D
-> work/robustness/gangstr/platform/<id>/<person>.tsv (+ .settings.json)
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

from common import SAMTOOLS, REF, SE_FRAGMENT, W, bam_read_group_sample, log, padded_bed, run_gangstr, sh, write_json
import run_platform_tools as rp


def main() -> None:
    for did in sys.argv[1:]:
        person = rp.DATASETS[did][0]
        dest = W / "gangstr" / "platform" / did / f"{person}.tsv"
        asis = dest.with_suffix(".default_settings.tsv")
        if dest.exists() and not asis.exists():
            dest.replace(asis)
        if dest.exists():
            continue
        rl = json.loads((rp.VAL / "work" / "platform" / f"{did}.run_info.json").read_text())[
            "sample_conditions"][person]["profile"]["read_length"]
        p = rp.download(did)
        tmp = rp.TMP.parent / "robust_gs" / f"platform_{did}"
        tmp.mkdir(parents=True, exist_ok=True)
        bam = tmp / "regions.bam"
        sh(f"{SAMTOOLS} view -@8 -b -M -L {padded_bed()} {rp.sub_args(rp.DATASETS[did][3])} --reference {REF} "
           f"-o {bam} {p} && {SAMTOOLS} index {bam}")
        extra = ["--readlength", str(rl)] + SE_FRAGMENT
        n = run_gangstr(bam, person, "M" if person == "HG002" else rp.infer_sex(str(bam)), dest, 8,
                        read_group_sample=bam_read_group_sample(str(bam)) or person, n_chunks=64, extra=extra)
        write_json(dest.with_suffix(".settings.json"), dict(settings="manual: " + " ".join(extra)))
        shutil.rmtree(tmp)
        p.unlink()
        rp.index_of(p).unlink(missing_ok=True)
        log(f"{did}: gangstr (manual {' '.join(extra)}) {n:,} records")


if __name__ == "__main__":
    main()

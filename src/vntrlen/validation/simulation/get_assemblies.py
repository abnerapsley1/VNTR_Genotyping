"""Download the two haplotype assemblies of each phase 1 pilot person.

data/Benchmark/assemblies/assemblies.tsv lists only the 48 TRAINING people (it was made for
danbing-tk's graph, which must not see test people), so the test people's sources are worked out
here with the same rules as src/VNTR_Benchmark/fetch_assemblies.py (the assembly set matching the
vamos call set each person came from: HPRC phase 2 -> HPRC release 2 hifiasm; HGSVC phase 3 ->
HGSVC3 Verkko).  That script and its table are not changed.

    python get_assemblies.py          (vntr_benchmark env: needs the research pipeline's helpers)
-> data/Benchmark/assemblies/<sample>/<sample>.<0|1>.fa.gz   (as published, not re-compressed)
   work/simulation/meta/pilot_assemblies.tsv                 sample, hap, url, bytes
"""
from __future__ import annotations

import csv
import sys
import urllib.request

from common import ASM, PEOPLE, ROOT, WORK, log

sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))
import fetch_assemblies as fa  # noqa: E402
from pipeline.run.remote import fetch_parallel  # noqa: E402


def main() -> None:
    with urllib.request.urlopen(fa.HPRC_R2_INDEX) as r:  # noqa: S310
        rows = list(csv.DictReader(r.read().decode().splitlines()))
    r2 = {}
    for row in rows:
        name = row["assembly_name"]
        hap = ("pat" if "_pat_" in name or "_hap1_" in name else
               "mat" if "_mat_" in name or "_hap2_" in name else None)
        if hap:
            r2[(row["sample_id"], hap)] = row["assembly"].replace("s3://human-pangenomics/", fa.S3)
    batch = fa.hgsvc3_batches()
    plan = []
    for sid, (_pop, _sex, cohort) in PEOPLE.items():
        plan += [(sid, h, u) for h, u in enumerate(fa.sources(sid, cohort, r2, batch))]
    meta = WORK / "meta" / "pilot_assemblies.tsv"
    meta.parent.mkdir(parents=True, exist_ok=True)
    out_rows = []
    for sid, h, url in plan:
        dest = ASM / sid / f"{sid}.{h}.fa.gz"
        if not url.endswith(".gz"):
            raise SystemExit(f"unexpected uncompressed source {url}")
        fetch_parallel(url, dest, n_streams=8)
        out_rows.append((sid, h, url, dest.stat().st_size))
        log(f"{sid}.{h} {dest.stat().st_size / 1e9:.2f} GB <- {url}")
    with open(meta, "w") as fh:
        fh.write("sample\thap\turl\tbytes\n")
        fh.writelines(f"{a}\t{b}\t{c}\t{d}\n" for a, b, c, d in out_rows)


if __name__ == "__main__":
    main()

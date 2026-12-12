"""Build vntrlen/data/alt_regions.json from the GRCh38 analysis set's .alt file.

regions: where each ALT contig aligns on the primary chromosomes (padded by 1 kb, merged).
  A repeat there is affected when reads were aligned without ALT-awareness.
sites:   60 positions inside long (>= 20 kb) aligned blocks, used to test whether a BAM/CRAM was
  aligned ALT-aware (VALIDATION.md, Test 2 F): at these sites about 5-11% of reads have mapping
  quality 0 in ALT-aware alignments and all of them otherwise.

    python scripts/make_alt_regions.py <GRCh38_full_analysis_set_plus_decoy_hla.fa.alt>
"""
import json
import random
import re
import sys
from pathlib import Path

PAD = 1000
regions, sites = [], []
for line in open(sys.argv[1]):
    if line.startswith("@"):
        continue
    f = line.split("\t")
    if f[2] == "*" or not f[0].endswith("_alt"):      # HLA and decoys: not ALT contigs of the build
        continue
    pos = int(f[3])                                    # 1-based
    span = 0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
        n = int(n)
        if op in "M=X" and n >= 20000:
            sites.append((f[2], pos + span + n // 2))
        if op in "MDN=X":
            span += n
    regions.append([f[2], max(0, pos - 1 - PAD), pos - 1 + span + PAD])
regions.sort()
merged = []
for c, s, e in regions:
    if merged and merged[-1][0] == c and s <= merged[-1][2]:
        merged[-1][2] = max(merged[-1][2], e)
    else:
        merged.append([c, s, e])
random.seed(1)
sites = sorted(random.sample(sites, 60))
out = Path(__file__).resolve().parents[1] / "vntrlen" / "data" / "alt_regions.json"
out.write_text(json.dumps(dict(source="GRCh38_full_analysis_set_plus_decoy_hla.fa.alt", pad_bp=PAD,
                               regions=merged, sites=[list(s) for s in sites])))
print(f"{len(merged)} regions ({sum(e - s for _, s, e in merged) / 1e6:.1f} Mb), {len(sites)} sites -> {out}")

"""Build vntrlen/data/chrY_shared_GRCh38.json: chrY repeats whose sequence women also carry.

Most chrY repeats exist only in men, one copy each, so vntrlen halves male chrY calls and gives women
no chrY call (genotype.sex_adjust).  A few chrY repeats (near the chrY centromere, 11.18-11.45 Mb, and
just before PAR2, 56.857-56.887 Mb) sit in sequence that is also present elsewhere in the genome and in
women: the long-read truth has two copies there in most men AND most women.  For these, halving (men)
and removing the call (women) is wrong; they are treated like autosomes (still never PASS: chrY is
untrained).

Rule, from the long-read truth panel (gt_long.parquet, 416 people):
  - sex of each panel person from chrY truth: called at more than half of the chrY repeats that are
    two-copy in fewer than 20 people -> male, else female (216 male, 200 female);
  - a repeat is "shared" when at least 85% of women have truth there (any copy) and at least half
    of men have two-copy truth there.

    python scripts/make_chry_shared.py <gt_long.parquet>
"""
import json
import sys
from pathlib import Path

import polars as pl

F_ANY_MIN, M_TWO_MIN = 0.85, 0.5

g = (pl.scan_parquet(sys.argv[1]).filter(pl.col("locus_id").str.starts_with("chrY:"))
     .select("locus_id", "vamos_sample", "n_haps_called").collect())
n2 = g.group_by("locus_id").agg(n2=(pl.col("n_haps_called") == 2).sum())
y_only = n2.filter(pl.col("n2") < 20).select("locus_id")
sex = (g.join(y_only, on="locus_id").group_by("vamos_sample")
       .agg(male=(pl.col("n_haps_called") >= 1).mean() > 0.5))
d = g.join(sex, on="vamos_sample")
fem, mal = ~pl.col("male"), pl.col("male")
stat = d.group_by("locus_id").agg(
    f_any=(fem & (pl.col("n_haps_called") >= 1)).sum() / fem.sum(),
    m_two=(mal & (pl.col("n_haps_called") == 2)).sum() / mal.sum())
shared = stat.filter((pl.col("f_any") >= F_ANY_MIN) & (pl.col("m_two") >= M_TWO_MIN)).sort("locus_id")

loci = []
for lid in shared["locus_id"].to_list():
    s, e = lid.split(":")[1].split("-")
    loci.append([lid, int(s), int(e)])
loci.sort(key=lambda r: r[1])
out = Path(__file__).resolve().parents[1] / "vntrlen" / "data" / "chrY_shared_GRCh38.json"
out.write_text(json.dumps(dict(
    description="chrY repeats also carried by women (two-copy long-read truth in most men and women); "
                "sex_adjust treats them like autosomes. Made by scripts/make_chry_shared.py.",
    rule=dict(women_with_truth_min=F_ANY_MIN, men_two_copy_min=M_TWO_MIN,
              panel_people=int(sex.height), panel_men=int(sex["male"].sum())),
    loci=loci), indent=1) + "\n")
print(f"{len(loci)} shared chrY repeats -> {out}")

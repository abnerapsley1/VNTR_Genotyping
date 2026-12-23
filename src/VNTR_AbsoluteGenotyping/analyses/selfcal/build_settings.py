"""Idea 2, step 2b: build the self-calibration reference and tolerances for the shipped models.

  reference  the 212 training people's median signals at the ruler repeats (core spread 0 bp in the
             long-read panel, autosomes, >= 100 training people with signals)
  tolerance  per family and bin: |median gap| + 3 x SD of the gap over the 26 people of the 90%
             prediction-interval group (same platform as training, never used for training), so that
             data like the training data is left (almost) unchanged
  warn_score the largest mismatch score among those 26 people x 1.5 (idea 6)

    python build_settings.py   (needs results/reference_medians.parquet, results/rulers.parquet and the
                                26 people's signals in validation/work/selfcal/features/pi_*)
-> src/vntrlen/vntrlen/data/selfcal_shipped_GRCh38_v1.{parquet,json}, results/pi_gaps.tsv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src/vntrlen"))
from vntrlen import selfcal  # noqa: E402

FEAT = ROOT / "src/vntrlen/validation/work/selfcal/features"
DATA = ROOT / "src/vntrlen/vntrlen/data"
NAME = "selfcal_shipped_GRCh38_v1"

SHIPPED = ["fragment", "depth", "depth_len"]     # fragment_shift is a validation variant (same key signal)
sigs = sorted({selfcal.FAMILIES[f]["key"] for f in SHIPPED})   # gaps are measured on each family's key signal
med = pl.read_parquet(HERE / "results/reference_medians.parquet")
rul = pl.read_parquet(HERE / "results/rulers.parquet")
ref = (med.join(rul, on="locus_id").filter(pl.col("n_train") >= 100)
       .filter(pl.col("locus_id").str.contains(r"^chr\d+:"))
       .select("locus_id", *[pl.col(f"{s}_med").alias(s) for s in sigs]))
ref.write_parquet(DATA / f"{NAME}.parquet")
print(f"{ref.height:,} ruler repeats in the reference")

pi = sorted(p for p in FEAT.glob("pi_*") if any(p.glob("*.features.parquet")))
rows = []
for p in pi:
    feat = pl.read_parquet(next(p.glob("*.features.parquet")))
    for fam in SHIPPED:
        g = selfcal.gaps(feat, ref, fam)
        for b, (c, v, n) in enumerate(zip(g["centres"], g["gap"], g["n"])):
            rows.append(dict(person=p.name[3:], family=fam, bin=b, centre=c, gap=v, n=n))
t = pl.DataFrame(rows)
t.write_csv(HERE / "results/pi_gaps.tsv", separator="\t", float_precision=5)
tol = {}
for fam in SHIPPED:
    s = (t.filter(pl.col("family") == fam).group_by("bin")
         .agg(c=pl.col("centre").median(), m=pl.col("gap").median(), sd=pl.col("gap").std()).sort("bin"))
    tol[fam] = dict(centres=s["c"].round(4).to_list(),
                    tol=(s["m"].abs() + 3 * s["sd"]).round(4).to_list())
    print(fam, list(zip(tol[fam]["centres"], tol[fam]["tol"])))
settings = dict(version=1, tolerance=tol, reference=None)
settings["reference"] = ref
scores = [selfcal.score(pl.read_parquet(next(p.glob("*.features.parquet"))), settings) for p in pi]
warn = round(1.5 * max(scores), 3)
print("interval-group scores:", [round(x, 2) for x in scores], "-> warn_score", warn)
(DATA / f"{NAME}.json").write_text(json.dumps(dict(
    version=1, built_from="212 training people (reference); 26 interval-group people (tolerance, warn_score)",
    tolerance=tol, warn_score=warn, interval_group_scores=[round(x, 3) for x in scores]), indent=1))

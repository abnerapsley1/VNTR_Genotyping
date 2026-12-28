"""Diagnostic: which read signals make vntrlen's simulated calls differ from its real calls?

Starts from a person's simulated signals (features dumped by genotype_runs.py) and puts back the
real values for one family of signals at a time (or for every family but one), then predicts with the
shipped models exactly as `vntrlen genotype` does (genotype.predict_rows, defaults: depth check at the
sample's depth).  Each hybrid is written as a vntrlen-style table that score_sim.py can score:

    python swap_features.py HG00514 [--tag standard]        (vntrlen env python)
-> work/simulation/vntrlen/swap_<tag>_<name>/full/<sample>.tsv
"""
from __future__ import annotations

import argparse
import os
import sys

import polars as pl

from common import PKG, WORK

sys.path.insert(0, str(PKG))
os.environ["VNTRLEN_HOME"] = str(WORK / "home")
from vntrlen import depthcheck, genotype, store  # noqa: E402

FAMILIES = {
    "depth": lambda c: c.startswith(("array_depth", "flank_depth", "depth_ratio", "array_reads")),
    "inrepeat": lambda c: c.startswith(("irr_", "partial_repeat", "anchored_irr")),
    "pairs": lambda c: c.startswith(("n_spanning", "spanning_", "pa_", "n_anchored_pairs")),
    "clips": lambda c: c.startswith(("clip_", "discordant", "mate_unmapped")),
    "motif": lambda c: c.startswith("mc_"),
    "other": lambda c: c.startswith("nuis_") or c in ("mapq0_frac", "n_reads_fetched"),
}


def predict(feat: pl.DataFrame, ms, depth: float) -> pl.DataFrame:
    dset = depthcheck.choose(depthcheck.load(ms.dir, ms.name), depth)
    return genotype.predict_rows(feat, ms, False, [], False, dset)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sample")
    ap.add_argument("--tag", default="standard")
    a = ap.parse_args()
    ms = [s for s in store.all_sets() if s.source == "shipped"][0]
    fd = WORK / "features"
    real = pl.read_parquet(fd / "real" / f"{a.sample}.{ms.name}.features.parquet")
    sim = pl.read_parquet(fd / a.tag / f"{a.sample}.{ms.name}.features.parquet")
    sim = sim.join(real.select("locus_id"), on="locus_id", how="semi").sort("locus_id")
    real = real.join(sim.select("locus_id"), on="locus_id", how="semi").sort("locus_id")
    depth = float(sim["nuis_depth_median"].drop_nulls().median())
    cols = sim.columns
    fam = {k: [c for c in cols if f(c)] for k, f in FAMILIES.items()}
    runs = {"sim_all": [], "real_all": cols[1:]}
    for k, cs in fam.items():
        runs[f"real_{k}"] = cs                                       # sim, with this family real
        runs[f"sim_{k}"] = [c for c in cols if c not in cs and c not in ("sample_id", "locus_id")]  # only it sim
    for name, take in runs.items():
        f = sim.with_columns([real[c] for c in take if c in real.columns])
        out = WORK / "vntrlen" / f"swap_{a.tag}_{name}" / "full" / f"{a.sample}.tsv"
        out.parent.mkdir(parents=True, exist_ok=True)
        p = predict(f, ms, depth).select("locus_id", "est_units", "tier", "ci90_lo_units", "ci90_hi_units")
        p.write_csv(out, separator="\t", float_precision=4)
        print(name, len(take), "columns from real ->", out, flush=True)


if __name__ == "__main__":
    main()

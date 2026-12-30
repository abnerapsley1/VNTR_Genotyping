"""Phase 1b: real vs simulated, split by where each repeat lies inside NEAT's work chunks (both genome copies).
Zones (Mb into the ~19 Mb chunk; the worse of the two copies): a <1.5 and b 1.5-3 (GC weights applied almost
exactly), c 3-5.8 (rounded to steps of 0.25), d 5.8-14 (rounded to 0.5 or 1: GC effect distorted), e >14 (every
weight rounded to 1: no GC effect at all).  Repeats with only one or no simulated copy are left out.

    python zone_check.py        (vntr_analysis env)
-> work/simulation/compare/neat_zone.parquet, zone_spread.tsv, zone_score.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import score_sim as ss  # noqa: E402
import sigs  # noqa: E402


def zone(p):
    return (pl.when(p < 1.5).then(pl.lit("a <1.5")).when(p < 3).then(pl.lit("b 1.5-3")).when(p < 5.8)
            .then(pl.lit("c 3-5.8")).when(p < 14).then(pl.lit("d 5.8-14")).otherwise(pl.lit("e >14")))


def main() -> None:
    nb = pl.read_parquet(sigs.CMP / "neat_bug_factors.parquet").select("locus_id", "pos0", "pos1", "copies_simulated")
    nb = nb.with_columns(z0=zone(pl.col("pos0")), z1=zone(pl.col("pos1"))).with_columns(
        zz=pl.when(pl.col("z0") < pl.col("z1")).then(pl.col("z1")).otherwise(pl.col("z0")))
    nb.write_parquet(sigs.CMP / "neat_zone.parquet")
    r = sigs.signals(sigs.features_file("sim", "real", "HG00514"))
    c = sigs.compare(r, sigs.signals(sigs.features_file("sim", "seq4", "HG00514")))
    o = sigs.compare(r, sigs.signals(sigs.features_file("sim", "real", "HG00128")))
    rows = []
    for k in ["depth20", "arr_vs_flank", "inrep_vs_flank"]:
        for lab, cc in (("sim4", c), ("real_HG00128", o)):
            x = cc.filter(pl.col("signal") == k).join(nb, on="locus_id").filter(pl.col("copies_simulated") == 2)
            rows.append(x.with_columns(yc=pl.col("y").clip(-2, 2)).group_by("zz").agg(
                n=pl.len(), spread=pl.col("yc").var(), chance=pl.col("noise").mean())
                .with_columns(signal=pl.lit(k), comparison=pl.lit(lab)))
    pl.concat(rows).sort("signal", "comparison", "zz").write_csv(sigs.CMP / "zone_spread.tsv", separator="\t",
                                                                  float_precision=4)
    sr, W = ss.sr, ss.WORK
    base = sr.assemble(None, None, None, {"HG00514"})
    out = []
    for name, f in {"real": W / "vntrlen" / "real" / "full" / "HG00514.tsv",
                    "sim4": W / "compare" / "vntrlen" / "sim4" / "full" / "HG00514.tsv"}.items():
        d = base.join(sr.vntrlen_calls({"HG00514": f}), on=["sample_id", "locus_id"], how="left").join(
            nb, on="locus_id").filter(pl.col("copies_simulated") == 2)
        for (zz,), g in d.group_by(["zz"]):
            s = sr.gm.score(g.filter(pl.col("vntrlen").is_finite()), "vntrlen")
            out.append(s.with_columns(zone=pl.lit(zz), run=pl.lit(name)))
    t = pl.concat(out, how="diagonal_relaxed")
    t.write_csv(sigs.CMP / "zone_score.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=60, float_precision=3):
        print(t.filter(pl.col("spread") == "all").pivot(on="run", index="zone", values="improvement").sort("zone"))


if __name__ == "__main__":
    main()

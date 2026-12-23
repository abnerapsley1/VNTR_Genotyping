"""Depth-aware check, step D: 90% interval shifts re-calibrated at each depth.

The shipped 90% intervals were calibrated once, at full depth, on the 26 people of the 90%
prediction-interval group (sample_split fold 'val'): stack.conformal_shifts on the raw log1p
interval, one shift per core-spread group (make_shipped_bundle.py, lines ~205-211).

Here the same procedure is repeated on vntrlen runs of those 26 people at full, 20x, 15x, 10x
and 5x (src/vntrlen/validation/run_pi_depth.py, VNTRLEN_KEEP_RAW=1 so raw_lp/lo/hi are kept).
Truth: vamos combined units, both haplotypes called, as in the shipped calibration.
Test people are not used.

    (vntr_analysis env) python src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_d_shifts.py
    -> results/step_d_shifts.tsv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

ROOT = Path(__file__).resolve().parents[4]
RESEARCH = ROOT / "src" / "VNTR_AbsoluteGenotyping"
sys.path.insert(0, str(ROOT / "src" / "vntrlen"))
sys.path.insert(0, str(RESEARCH))
from vntrlen import stack  # noqa: E402
from pipeline.model.assemble import _clean_vamos_col  # noqa: E402
from pipeline.paths import load_config  # noqa: E402
from pipeline.run.manifest import load_samples  # noqa: E402

W = RESEARCH / "work"
RUNS = ROOT / "src" / "vntrlen" / "validation" / "work" / "depth_pi"
SHIPPED = (ROOT / "src" / "vntrlen" / "validation" / "work" / "home" / "models" / "52ec291b8f70"
           / "shipped_GRCh38_v1" / "stack" / "stack.json")
OUT = Path(__file__).resolve().parent / "results" / "step_d_shifts.tsv"
DEPTHS = ["full", "20", "15", "10", "5"]
GROUPS = ["0", "1", "2-4", "5-19", "20-99", ">=100"]


def truth() -> pl.DataFrame:
    smap = {s["sample_id"]: _clean_vamos_col(s["vamos_column"])
            for s in load_samples(load_config(None)) if s.get("vamos_column")}
    return (pl.read_parquet(W / "ground_truth" / "gt_long.parquet",
                            columns=["locus_id", "vamos_sample", "combined_units", "n_haps_called"])
            .filter(pl.col("n_haps_called") == 2)
            .join(pl.DataFrame({"sample_id": list(smap), "vamos_sample": list(smap.values())}), on="vamos_sample")
            .select("sample_id", pl.col("locus_id").alias("model_locus_id"), "combined_units"))


def load(depth: str, gt: pl.DataFrame) -> pl.DataFrame:
    parts = [pl.read_csv(f, separator="\t", infer_schema_length=0,
                         columns=["sample_id", "model_locus_id", "raw_lp", "raw_lo", "raw_hi", "interval_group"])
             for f in sorted((RUNS / depth).glob("*.tsv"))]
    d = pl.concat(parts).unique(["sample_id", "model_locus_id"])
    d = d.with_columns([pl.col(c).cast(pl.Float64) for c in ("raw_lp", "raw_lo", "raw_hi")])
    return d.join(gt, on=["sample_id", "model_locus_id"]).filter(pl.col("raw_lp").is_finite())


def coverage(d: pl.DataFrame, t_all: float, shifts: dict) -> np.ndarray:
    g = d["interval_group"].to_numpy()
    t = np.array([shifts.get(x, t_all) for x in g])
    a, b = stack.interval(d["raw_lo"].to_numpy(), d["raw_hi"].to_numpy(), t, d["raw_lp"].to_numpy())
    y = d["combined_units"].to_numpy()
    return (y >= a) & (y <= b), b - a


def main():
    meta = json.loads(SHIPPED.read_text())
    ship_all, ship = meta["conformal_shift"], meta["conformal_shift_by_group"]
    gt = truth()
    rows = []
    for depth in DEPTHS:
        d = load(depth, gt)
        g = d["interval_group"].to_numpy()
        t_all, own = stack.conformal_shifts(d["raw_lo"].to_numpy(), d["raw_hi"].to_numpy(),
                                            d["combined_units"].to_numpy(), d["raw_lp"].to_numpy(), g)
        cov_s, w_s = coverage(d, ship_all, ship)
        cov_o, w_o = coverage(d, t_all, own)
        for grp in GROUPS + ["all"]:
            m = np.ones(len(g), bool) if grp == "all" else g == grp
            rows.append(dict(depth=depth, group=grp, n_calls=int(m.sum()), n_people=d["sample_id"].n_unique(),
                             shipped_shift=ship_all if grp == "all" else ship.get(grp, ship_all),
                             own_shift=t_all if grp == "all" else own.get(grp, t_all),
                             coverage_shipped=float(cov_s[m].mean()), coverage_own=float(cov_o[m].mean()),
                             median_width_shipped=float(np.median(w_s[m])), median_width_own=float(np.median(w_o[m]))))
        print(depth, d.height, f"overall {t_all:+.3f}", own, flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(rows).write_csv(OUT, separator="\t", float_precision=4)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()

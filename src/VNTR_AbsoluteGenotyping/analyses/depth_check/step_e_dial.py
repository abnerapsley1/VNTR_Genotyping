"""Depth-aware check, step E: choose the dial at each depth on the 26 people of the 90%
prediction-interval group (sample_split fold 'val').  Test people are not used.

The check (decisions 1b, 2b, 3a; robustness_plan.md):
  1. take the call's 90% interval before the conformal shift (raw_lo, raw_hi, log1p scale);
  2. widen it by that depth's own shift for the call's interval group (step D) plus the dial t;
  3. if the widened interval still overlaps the training people's usual range at the repeat,
     [P5 - 0.5, P95 + 0.5] units, the estimate is pulled to the nearest point of [P5, P95]
     ("held at the usual range"; no change when it is already inside);
     otherwise the evidence clearly says "unusual" and the estimate is left alone.
  chrX / chrY calls are never held (their lengths are halved later for one-copy samples).

Dial choice (decisions E, 2026-12-22): at each depth, the t with the best improvement over
guessing the training average on all calls (pooled; estimates rounded to whole units, floored
at 0); tie-break: the least cautious t (smallest; 'off' is least cautious) within 0.01 of the best.

    (vntr_analysis env) python src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_e_dial.py
    -> results/step_e_grid.tsv   every t, pooled improvement and share held, per depth
       results/step_e_groups.tsv off vs chosen, per bp spread group (paper metrics)
       results/step_e_dial.tsv   chosen t per depth (+ the step-D shifts): the settings
       results/step_e_derive.tsv how well intervals rebuilt from written outputs (3 decimals)
                                 reproduce the hold decisions (not used: step G re-ran vntrlen)
       src/vntrlen/vntrlen/data/depth_check_shipped_GRCh38_v1.json   the settings vntrlen reads
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import step_d_shifts as sd  # noqa: E402  (paths, truth)

ROOT = sd.ROOT
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))
import group_metrics as gm  # noqa: E402

RES = HERE / "results"
LOCI = sorted((ROOT / "data" / "vntrlen_bundle").glob("*/shipped_GRCh38_v1/loci.parquet"))[0]
TS = [None, -0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2, 2.0]   # None = off
TIE = 0.01
SETTINGS = ROOT / "src" / "vntrlen" / "vntrlen" / "data" / "depth_check_shipped_GRCh38_v1.json"


def loci() -> pl.DataFrame:
    l = pl.read_parquet(LOCI, columns=["locus_id", "cov_mean_combined_units", "bp_per_unit", "cov_panel_p5_units",
                                       "cov_panel_p95_units"])
    l = l.rename({"cov_mean_combined_units": "baseline", "cov_panel_p5_units": "p5", "cov_panel_p95_units": "p95"})
    return gm.add_spread(l)


def shifts() -> dict:
    s = pl.read_csv(RES / "step_d_shifts.tsv", separator="\t")
    return {d: {r["group"]: r["own_shift"] for r in s.filter(pl.col("depth") == d).iter_rows(named=True)}
            for d in s["depth"].unique()}


def held_mask(lo, hi, groups, chrom_sex, p5, p95, sh: dict, t: float | None) -> np.ndarray:
    """True where the call is held at the usual range (the vntrlen rule; see depthcheck.py)."""
    if t is None:
        return np.zeros(len(lo), bool)
    s = np.array([sh.get(g, sh["all"]) for g in groups]) + t
    a = np.expm1(lo - s)
    b = np.expm1(hi + s)
    ok = np.isfinite(p5) & np.isfinite(p95) & np.isfinite(lo) & np.isfinite(hi) & ~chrom_sex
    return ok & (a <= p95 + 0.5) & (b >= p5 - 0.5)


def apply(est, held, p5, p95):
    return np.where(held, np.clip(est, p5, p95), est)


def improvement(est, y, base_err):
    return 1 - np.abs(np.round(np.clip(est, 0, None)) - y).mean() / base_err


def load_pi(depth: str, gt: pl.DataFrame, L: pl.DataFrame) -> pl.DataFrame:
    parts = [pl.read_csv(f, separator="\t", infer_schema_length=0,
                         columns=["sample_id", "model_locus_id", "est_units", "ci90_lo_units", "ci90_hi_units",
                                  "tier", "raw_lp", "raw_lo", "raw_hi", "interval_group"])
             for f in sorted((sd.RUNS / depth).glob("*.tsv"))]
    d = pl.concat(parts).unique(["sample_id", "model_locus_id"]).filter(pl.col("tier") != "NA")
    d = d.with_columns([pl.col(c).cast(pl.Float64) for c in ("est_units", "ci90_lo_units", "ci90_hi_units",
                                                             "raw_lp", "raw_lo", "raw_hi")])
    d = (d.join(gt, on=["sample_id", "model_locus_id"]).rename({"model_locus_id": "locus_id",
                                                                 "combined_units": "truth"})
         .join(L, on="locus_id").filter(pl.col("spread").is_not_null() & pl.col("est_units").is_finite()))
    return d.with_columns(sex=pl.col("locus_id").str.contains(r"^chr[XY]:"))


def derive(d: pl.DataFrame, ship_all: float, ship: dict) -> tuple[np.ndarray, np.ndarray]:
    """Raw log1p interval rebuilt from a written call (est, ci90 bounds, 3 decimals) and the
    shipped shifts: each written bound is a whole number, so the raw bound lies within one unit
    of it; take the middle of that unit."""
    g = d["interval_group"].to_numpy()
    s = np.array([ship.get(x, ship_all) for x in g])
    lo_u = np.round(d["ci90_lo_units"].to_numpy())
    hi_u = np.round(d["ci90_hi_units"].to_numpy())
    lo = np.log1p(np.clip(lo_u + 0.5, 0, None)) + s
    hi = np.log1p(np.clip(hi_u - 0.5, 0, None)) - s
    return lo, hi


def main() -> None:
    import json
    meta = json.loads(sd.SHIPPED.read_text())
    ship_all, ship = meta["conformal_shift"], meta["conformal_shift_by_group"]
    gt, L, SH = sd.truth(), loci(), shifts()
    grid, groups, dial, deriv = [], [], [], []
    for depth in sd.DEPTHS:
        d = load_pi(depth, gt, L)
        est, y = d["est_units"].to_numpy(), d["truth"].to_numpy().astype(float)
        p5, p95 = d["p5"].to_numpy(), d["p95"].to_numpy()
        lo, hi, g, sex = (d["raw_lo"].to_numpy(), d["raw_hi"].to_numpy(), d["interval_group"].to_numpy(),
                          d["sex"].to_numpy())
        base_err = np.abs(np.round(d["baseline"].to_numpy()) - y).mean()
        sh = SH[depth]
        res = {}
        for t in TS:
            h = held_mask(lo, hi, g, sex, p5, p95, sh, t)
            new = apply(est, h, p5, p95)
            res[t] = improvement(new, y, base_err)
            grid.append(dict(depth=depth, t="off" if t is None else t, improvement=res[t], held=h.mean(),
                             changed=(np.round(new) != np.round(est)).mean()))
        best = max(res.values())
        chosen = next(t for t in TS if res[t] >= best - TIE)    # TS is ordered least -> most cautious
        print(depth, d["sample_id"].n_unique(), d.height, {("off" if k is None else k): round(v, 4)
                                                           for k, v in res.items()}, "->", chosen, flush=True)
        dial.append(dict(depth=depth, dial="off" if chosen is None else chosen, improvement_off=res[None],
                         improvement_on=res[chosen], best_improvement=best, **{f"shift_{k}": v for k, v in sh.items()}))
        h = held_mask(lo, hi, g, sex, p5, p95, sh, chosen)
        d2 = d.with_columns(est_on=pl.Series(apply(est, h, p5, p95)), held=pl.Series(h))
        off, on = gm.score(d2, "est_units"), gm.score(d2, "est_on")
        hs = d2.group_by("spread").agg(held=pl.col("held").mean())
        hs = pl.concat([hs, pl.DataFrame({"spread": ["all"], "held": [float(h.mean())]})])
        groups.append(off.select("spread", "n_calls", improvement_off="improvement", repeat_r_off="repeat_r")
                      .join(on.select("spread", improvement_on="improvement", repeat_r_on="repeat_r"), on="spread")
                      .join(hs, on="spread").with_columns(depth=pl.lit(depth)))
        # the rebuilt intervals (step G) against the exact ones, at the chosen dial and a range of dials
        lo2, hi2 = derive(d, ship_all, ship)
        for t in [chosen] + [x for x in (0.0, 0.2, 0.4) if x != chosen]:
            if t is None:
                continue
            he = held_mask(lo, hi, g, sex, p5, p95, sh, t)
            hd = held_mask(lo2, hi2, g, sex, p5, p95, sh, t)
            deriv.append(dict(depth=depth, t=t, agree=float((he == hd).mean()),
                              improvement_exact=improvement(apply(est, he, p5, p95), y, base_err),
                              improvement_rebuilt=improvement(apply(est, hd, p5, p95), y, base_err)))
    pl.DataFrame(grid).write_csv(RES / "step_e_grid.tsv", separator="\t", float_precision=4)
    pl.concat(groups).write_csv(RES / "step_e_groups.tsv", separator="\t", float_precision=4)
    pl.DataFrame(dial).write_csv(RES / "step_e_dial.tsv", separator="\t", float_precision=4)
    pl.DataFrame(deriv).write_csv(RES / "step_e_derive.tsv", separator="\t", float_precision=4)
    print(pl.DataFrame(deriv))
    write_settings(dial)


def write_settings(dial: list[dict]) -> None:
    """Tuned depths for vntrlen: thinned depths at their target; 'full' at the lowest measured
    depth of the 26 people at full depth (vntrlen picks the nearest tuned depth on a log scale)."""
    import json
    log = pl.read_csv(sd.RUNS / "run_log.tsv", separator="\t")
    full = float(log.filter(pl.col("depth") == "full")["measured_depth"].min())
    out = []
    for r in dial:
        sh = {k[len("shift_"):]: v for k, v in r.items() if k.startswith("shift_")}
        out.append(dict(depth=full if r["depth"] == "full" else float(r["depth"]), label=r["depth"],
                        dial=None if r["dial"] == "off" else float(r["dial"]),
                        shift_all=sh.pop("all"), shift_by_group=sh))
    SETTINGS.write_text(json.dumps(dict(
        model_set="shipped_GRCh38_v1",
        made_by="src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_e_dial.py",
        source="26 people of the 90% prediction-interval group thinned to each depth (steps D-E, "
               "VALIDATION.md); dial = most accurate calls overall, least cautious within 0.01; "
               "dial null = no estimates held",
        settings=sorted(out, key=lambda s: s["depth"])), indent=1))
    print(f"wrote {SETTINGS}")


if __name__ == "__main__":
    main()

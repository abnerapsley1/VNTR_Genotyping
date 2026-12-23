"""Depth-aware check, step E2: a separate dial for stable repeats, chosen on the 26 people of the
90% prediction-interval group (sample_split fold 'val').  Test people are not used.

Why: with one dial for all repeats (step E), the dial chosen at 10-20x is too gentle to hold the
stable repeats, whose intervals are already as narrow as the method allows; at 10x the 0 bp group
stayed at -0.37 on the test people (step G).  Decision 2026-12-23: a second dial, for stable
repeats only; all other repeats keep the step-E dial.

Stable repeat (what vntrlen can compute from the bundle): training spread
cov_panel_core90_units x bp_per_unit < 25 bp.  This matches the paper's 0 and 1-24 bp groups
(panel_core_bp.parquet) at 97% of repeats; the paper groups are still used for reporting.

Stable dial choice: at each depth, the t with the best improvement over guessing the training
average on stable-repeat calls (estimates rounded to whole units, floored at 0); tie-break: the
least cautious t (off is least cautious) within 0.01 of the best.

    (vntr_analysis env) python src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_e2_stable.py
    -> results/step_e2_grid.tsv    every stable dial: improvement on stable calls / all calls, share held
       results/step_e2_groups.tsv  previous (one dial) vs new (two dials), per bp spread group
       results/step_e2_dial.tsv    chosen dials per depth
       src/vntrlen/vntrlen/data/depth_check_shipped_GRCh38_v1.json  (version 2: adds dial_stable)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import step_d_shifts as sd  # noqa: E402
import step_e_dial as se  # noqa: E402

gm = se.gm
RES = se.RES
STABLE_MAX_BP = 25.0
TS = [None, -0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0]


def loci() -> pl.DataFrame:
    l = pl.read_parquet(se.LOCI, columns=["locus_id", "cov_mean_combined_units", "bp_per_unit", "cov_panel_p5_units",
                                          "cov_panel_p95_units", "cov_panel_core90_units"])
    l = l.rename({"cov_mean_combined_units": "baseline", "cov_panel_p5_units": "p5", "cov_panel_p95_units": "p95"})
    l = l.with_columns(stable=(pl.col("cov_panel_core90_units") * pl.col("bp_per_unit")) < STABLE_MAX_BP)
    return gm.add_spread(l)


def main() -> None:
    old = {s["label"]: s for s in json.loads(se.SETTINGS.read_text())["settings"]}
    gt, L, SH = sd.truth(), loci(), se.shifts()
    grid, groups, dial = [], [], []
    for depth in sd.DEPTHS:
        d = se.load_pi(depth, gt, L)
        est, y = d["est_units"].to_numpy(), d["truth"].to_numpy().astype(float)
        p5, p95 = d["p5"].to_numpy(), d["p95"].to_numpy()
        lo, hi, g, sex = (d["raw_lo"].to_numpy(), d["raw_hi"].to_numpy(), d["interval_group"].to_numpy(),
                          d["sex"].to_numpy())
        st = d["stable"].fill_null(False).to_numpy()
        base = np.abs(np.round(d["baseline"].to_numpy()) - y)
        sh = SH[depth]
        t_other = old[depth]["dial"]
        h_other = se.held_mask(lo, hi, g, sex, p5, p95, sh, t_other) & ~st
        res = {}
        for t in TS:
            h = h_other | (se.held_mask(lo, hi, g, sex, p5, p95, sh, t) & st)
            new = se.apply(est, h, p5, p95)
            err = np.abs(np.round(np.clip(new, 0, None)) - y)
            res[t] = 1 - err[st].mean() / base[st].mean()
            grid.append(dict(depth=depth, t_stable="off" if t is None else t, improvement_stable=res[t],
                             improvement_all=1 - err.mean() / base.mean(), held_stable=h[st].mean(), held_all=h.mean()))
        best = max(res.values())
        chosen = next(t for t in TS if res[t] >= best - se.TIE)   # TS: least -> most cautious
        print(depth, d.height, int(st.sum()), {("off" if k is None else k): round(v, 4) for k, v in res.items()},
              "->", chosen, flush=True)
        dial.append(dict(depth=depth, dial_other="off" if t_other is None else t_other,
                         dial_stable="off" if chosen is None else chosen, improvement_stable_off=res[None],
                         improvement_stable_on=res[chosen]))
        h_prev = se.held_mask(lo, hi, g, sex, p5, p95, sh, t_other)
        h_new = h_other | (se.held_mask(lo, hi, g, sex, p5, p95, sh, chosen) & st)
        d2 = d.with_columns(est_prev=pl.Series(se.apply(est, h_prev, p5, p95)),
                            est_new=pl.Series(se.apply(est, h_new, p5, p95)))
        off, prev, new = (gm.score(d2, c) for c in ("est_units", "est_prev", "est_new"))
        groups.append(off.select("spread", "n_calls", improvement_off="improvement")
                      .join(prev.select("spread", improvement_prev="improvement"), on="spread")
                      .join(new.select("spread", improvement_new="improvement", repeat_r_new="repeat_r"), on="spread")
                      .with_columns(depth=pl.lit(depth)))
    pl.DataFrame(grid).write_csv(RES / "step_e2_grid.tsv", separator="\t", float_precision=4)
    pl.concat(groups).write_csv(RES / "step_e2_groups.tsv", separator="\t", float_precision=4)
    pl.DataFrame(dial).write_csv(RES / "step_e2_dial.tsv", separator="\t", float_precision=4)
    print(pl.concat(groups))
    write_settings(dial)


def write_settings(dial: list[dict]) -> None:
    s = json.loads(se.SETTINGS.read_text())
    by = {r["depth"]: r for r in dial}
    for x in s["settings"]:
        v = by[x["label"]]["dial_stable"]
        x["dial_stable"] = None if v == "off" else float(v)
    s["version"] = 2
    s["made_by"] = ("src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_e_dial.py (dial, shifts); "
                    "step_e2_stable.py (dial_stable)")
    s["source"] = ("26 people of the 90% prediction-interval group thinned to each depth (steps D-E, E2; "
                   "VALIDATION.md). dial: all repeats except stable ones, most accurate calls overall; "
                   "dial_stable: stable repeats (training spread core90_units x bp_per_unit < stable_max_bp), "
                   "most accurate stable-repeat calls; both least cautious within 0.01; null = no estimates held")
    s["stable_max_bp"] = STABLE_MAX_BP
    se.SETTINGS.write_text(json.dumps(s, indent=1))
    print(f"wrote {se.SETTINGS}")


if __name__ == "__main__":
    main()

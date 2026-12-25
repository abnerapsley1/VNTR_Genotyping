"""Re-tune the depth check's dials for an experimental model set, by the shipped procedure
(analyses/depth_check/step_e_dial.py then step_e2_stable.py), on the 26 interval-group people only.

At each thinned depth (20, 15, 10, 5x), with the check off and this model set's own per-depth
interval shifts (retrain.calibrate, already in the set's depth_check.json):
  step E   one dial for all repeats: the t (grid step_e_dial.TS) with the best improvement over
           guessing on all calls, least cautious within 0.01 ('off' least cautious);
  step E2  with that dial kept for non-stable repeats, a dial for stable repeats
           ((P95 - P5) x bp per unit < 25 bp, as vntrlen computes it), grid step_e2_stable.TS, chosen
           the same way on stable-repeat calls.
Full depth: both dials null (decision 2026-12-23, "nothing held at full depth"); the values the
procedure would pick there are recorded but not used.

The model set's depth_check.json is rewritten in place (it lives in this experiment's own
VNTRLEN_HOME); the grids go to <WORK>/dials/<set>.tsv.

    python dials.py SET [SET ...]
"""
from __future__ import annotations

import json
import sys

import numpy as np
import polars as pl

import common as c
import evalcore as ev
import scoring
from vntrlen import depthcheck

TS_E = [None, -0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2, 2.0]
TS_E2 = [None, -0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0]
TIE = 0.01
STABLE_MAX_BP = 25.0


def _loci() -> pl.DataFrame:
    L = pl.read_parquet(c.SHIPPED / "loci.parquet", columns=["locus_id", "cov_mean_combined_units", "bp_per_unit",
                                                             "cov_panel_p5_units", "cov_panel_p95_units"])
    return L.rename({"cov_mean_combined_units": "baseline", "cov_panel_p5_units": "p5", "cov_panel_p95_units": "p95"})


def _pick(res: dict, grid: list):
    best = max(res.values())
    return next(t for t in grid if res[t] >= best - TIE)       # grid: least -> most cautious


def retune(name: str) -> dict:
    d = c.WORK / "home" / "models" / "52ec291b8f70" / name
    ms = ev.model_set(d)
    s = json.loads((d / "depth_check.json").read_text())
    tr, L, pi = scoring.truth(), _loci(), c.people("val")
    rows, chosen = [], {}
    for x in s["settings"]:
        lab = x["label"]
        calls = ev.genotype_batch(ev.load_items("pi", pi, lab), ms, settings=None, keep_raw=True, flags=False)
        j = (calls.filter(pl.col("tier") != "NA").join(tr, on=["sample_id", "locus_id"]).join(L, on="locus_id")
             .filter(pl.col("est_units").is_finite() & pl.col("baseline").is_finite() & pl.col("truth").is_finite()))
        est, y = j["est_units"].to_numpy(), j["truth"].to_numpy()
        lo, hi = j["raw_lo"].cast(pl.Float64).to_numpy(), j["raw_hi"].cast(pl.Float64).to_numpy()
        g = j["interval_group"].to_numpy()
        sex = j["locus_id"].str.contains(r"^chr[XY]:").to_numpy()
        p5, p95 = j["p5"].to_numpy(), j["p95"].to_numpy()
        st = ((p95 - p5) * j["bp_per_unit"].cast(pl.Float64).fill_null(np.nan).to_numpy()) < STABLE_MAX_BP
        base = np.abs(np.round(j["baseline"].to_numpy()) - y)

        def held(t):
            return depthcheck.held_mask(lo, hi, g, sex, p5, p95, x["shift_all"], x["shift_by_group"], t)

        def err(h):
            return np.abs(np.round(np.clip(np.where(h, np.clip(est, p5, p95), est), 0, None)) - y)

        res_e = {}
        for t in TS_E:
            res_e[t] = 1 - err(held(t)).mean() / base.mean()
            rows.append(dict(depth=lab, step="E", t="off" if t is None else t, improvement=res_e[t],
                             held=float(held(t).mean())))
        t_other = _pick(res_e, TS_E)
        h_other = held(t_other) & ~st
        res_s = {}
        for t in TS_E2:
            h = h_other | (held(t) & st)
            e = err(h)
            res_s[t] = 1 - e[st].mean() / base[st].mean()
            rows.append(dict(depth=lab, step="E2", t="off" if t is None else t, improvement=res_s[t],
                             improvement_all=1 - e.mean() / base.mean(), held=float(h[st].mean())))
        t_st = _pick(res_s, TS_E2)
        chosen[lab] = (t_other, t_st)
        if lab == "full":                       # nothing held at full depth
            x["dial"], x["dial_stable"] = None, None
            x["procedure_would_pick"] = dict(dial=t_other, dial_stable=t_st)
        else:
            x["dial"], x["dial_stable"] = t_other, t_st
        print(f"{name} {lab}: dial {t_other} (off {res_e[None]:.4f} -> {res_e[t_other]:.4f}); stable dial {t_st} "
              f"(stable off {res_s[None]:.4f} -> {res_s[t_st]:.4f})", flush=True)
    s.update(version=2, stable_max_bp=STABLE_MAX_BP,
             made_by=s.get("made_by", "") + "; dials re-tuned by robust_retrain/dials.py (step E + E2 procedure on "
             "the 26 interval-group people; full depth null)")
    (d / "depth_check.json").write_text(json.dumps(s, indent=1))
    out = c.WORK / "dials"
    out.mkdir(exist_ok=True)
    pl.DataFrame(rows).write_csv(out / f"{name}.tsv", separator="\t", float_precision=4)
    return chosen


if __name__ == "__main__":
    for n in sys.argv[1:]:
        print(retune(n))

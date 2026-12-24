"""Idea 4, step 1: which read signals are fragile?  Retrain all three stages without one group of
signals at a time (and once with everything, R0, to measure retraining noise against the shipped
models), then score on the design data only (26 interval-group people at full/20/15/10/5x,
platform datasets A0-A3 and G).

Signal groups (stages 2-3 inputs; a group's members in the curve shortlist are dropped from the
curves too):
  frag    fragment length: spanning-pair insert sizes, the per-allele insert mixture, sample insert size
  pair    read-pair counts: spanning / anchored / mate-unmapped / discordant pairs
  abs     absolute depth and raw counts (scale with sequencing depth), sample depth
  clip    soft-clipping and read length
  motif   base-level motif composition of in-repeat reads (error-profile dependent)
  mapq    mapping-quality-0 share and the MAPQ>=0 / >=60 depth ratios
  shape   depth shape along the repeat (CV, end/middle ratio)

    python idea4_drop.py ARM [ARM ...]
        ARM: R0 | drop_<g>[+<g>...]       (groups dropped from curves and stages 2-3)
                | dropstack_<g>[+<g>...]  (dropped from stages 2-3 only; curves keep every signal)
                | dropcurve_<g>[+<g>...]  (dropped from the curves only)
"""
from __future__ import annotations

import sys

import retrain as R

T = ["w500", "w1000", "w2000", "w5000"]
GROUPS = {
    "frag": ["spanning_tlen_median", "spanning_tlen_mad", "spanning_tlen_shift", "spanning_tlen_p10",
             "spanning_tlen_p90", "spanning_tlen_bimodality", "spanning_len_gap", "pa_spanning_n",
             "pa_bp_shift_a1", "pa_bp_shift_a2", "pa_units_a1", "pa_units_a2", "pa_mix_separation",
             "pa_confidence", "nuis_insert_median", "nuis_insert_mad", "nuis_insert_p10", "nuis_insert_p90"],
    "pair": ["n_spanning", "n_spanning_norm", "n_anchored_pairs", "n_anchored_pairs_norm", "anchored_irr_count",
             "anchored_irr_count_norm", "mate_unmapped_count", "mate_unmapped_count_norm", "discordant_count",
             "discordant_count_norm"],
    "abs": ([f"array_depth_d{t}" for t in (0, 1, 20, 60)] + [f"array_reads_d{t}" for t in (0, 1, 20, 60)]
            + [f"flank_depth_d{t}_{w}" for t in (0, 1, 20, 60) for w in T]
            + ["irr_count", "partial_repeat_count", "clip_left_count", "clip_right_count", "mc_n_reads_used",
               "nuis_depth_mean", "nuis_depth_median", "nuis_depth_sd", "nuis_n_windows_used", "nuis_n_reads_sampled"]),
    "clip": ["clip_count_norm", "clip_left_bp_mean", "clip_right_bp_mean", "nuis_read_length_mode"],
    "motif": ["mc_n_motifs_observed", "mc_entropy", "mc_frac_top_motif", "mc_frac_ref_consensus",
              "mc_divergence_from_ref", "mc_mean_unit_mismatch"],
    "mapq": (["mapq0_frac", "nuis_mapq0_frac_global"] + [f"depth_ratio_d0_{w}" for w in T]
             + [f"depth_ratio_d60_{w}" for w in T]),
    "shape": ["array_depth_cv", "array_depth_end_mid_ratio"],
}


def members(spec: str) -> list[str]:
    return [x for g in spec.split("+") for x in GROUPS[g]]


def arm(name: str):
    from vntrlen import curves
    if name == "R0":
        return R.build("R0", [], info=dict(idea=4, what="all signals (reproduction of the shipped design)"))
    kind, spec = name.split("_", 1)
    drop = members(spec)
    if kind == "drop":
        return R.build(name, drop, info=dict(idea=4, what=f"without signal group(s) {spec}"))
    if kind == "dropstack":
        return R.build(name, drop, shortlist=list(curves.SIGNAL_SHORTLIST),
                       info=dict(idea=4, what=f"without {spec} in stages 2-3 (curves unchanged)"))
    if kind == "dropcurve":
        return R.build(name, [], shortlist=[x for x in curves.SIGNAL_SHORTLIST if x not in drop],
                       info=dict(idea=4, what=f"without {spec} in the curves only"))
    raise SystemExit(f"unknown arm {name}")


if __name__ == "__main__":
    for a in sys.argv[1:]:
        arm(a)

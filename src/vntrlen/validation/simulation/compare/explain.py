"""Phase 1b: how much of the repeat-by-repeat difference between two runs can measurable things explain?

Target, per repeat and signal (sigs.py): y = log ratio of run b vs run a, centred.  Comparisons:
  sim4      HG00514 real (a) vs attempt-4 simulation (b)
  sim1      HG00514 real vs attempt-1 simulation
  realrealX HG00514 real vs another real pilot person X (same 1000 Genomes NovaSeq data type)
  platform  (platform_compare.py) one real platform vs another for the same person

Explaining things ("trait sets"):
  S  sequence and position traits of the repeat (annotate.py, regional_gc.py), plus the person's repeat length
     relative to the reference (for sim comparisons: HG00514's)
  N  the simulator bug factor (neat_bug.py): exact depth factor per repeat and number of genome copies simulated
  H  the usual real pattern at the repeat: the average, over the 7 other real pilot people, of the signal's
     depth-scaled log value (how real 1000 Genomes reads usually behave there), and run b's own value

Learned on odd-numbered chromosomes and tested on even ones, and the other way round; every repeat gets a
prediction from the half it was not learned on (gradient-boosted trees, sklearn HistGradientBoostingRegressor).
explained share = 1 - mean squared error / spread of y; chance share = expected counting-chance spread / spread.
y is capped at +/- 2 (7.4-fold) so a few repeats with almost no reads in one run do not dominate.

    python explain.py              (vntr_analysis env)
-> work/simulation/compare/explain_by_signal.tsv, explain_predictions.parquet, explain_inputs.parquet
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from sklearn.ensemble import HistGradientBoostingRegressor

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sigs  # noqa: E402

CMP = sigs.CMP
OTHERS = ["HG00128", "HG01167", "HG02818", "HG03704", "NA18940", "HG02011", "NA19776"]
CAP = 2.0
S_COLS = ["period", "ref_span", "arr_gc", "flank150_gc", "flank500_gc", "gc_2kb", "gc_10kb", "gc_50kb", "gc_200kb",
          "arr_grun_per100", "arr_crun_per100", "arr_gcrun_per100", "wide_gcrun_per100", "arr_cpg_per100",
          "arr_longest_homopolymer", "arr_homopolymer6_share", "arr_lowgc_window_share", "arr_highgc_window_share",
          "arr_purity", "motif_gc", "motif_class_code", "look_flank_primary", "look_flank_altdecoy",
          "look_array_primary", "look_array_altdecoy", "cov_mr_segdup_identity", "cov_is_segdup",
          "cov_mr_te_frac_locus", "cov_mr_motif_entropy", "cov_mr_dist_to_recomb", "cov_n_motifs",
          "cov_mean_combined_bp", "cen_dist_mb", "end_dist_mb", "len_minus_ref", "longer_copy_bp"]
N_COLS = ["log_neat_factor", "copies_simulated", "pos0", "pos1"]
H_COLS = ["usual_real", "b_value"]


def traits(person: str = "HG00514") -> pl.DataFrame:
    t = pl.read_parquet(CMP / "repeat_traits.parquet").join(pl.read_parquet(CMP / "regional_gc.parquet"), on="locus_id")
    t = t.with_columns(motif_class_code=pl.col("motif_class").replace_strict(
        {"AT-rich motif": 0, "mixed motif": 1, "GC-rich motif": 2, "unknown": -1}, return_dtype=pl.Int32),
        len_minus_ref=pl.col(f"{person}_len_minus_ref"), longer_copy_bp=pl.col(f"{person}_longer_copy_bp"))
    nb = CMP / "neat_bug_factors.parquet"
    if nb.exists():
        n = pl.read_parquet(nb).select("locus_id", log_neat_factor=(pl.col("neat_factor") * pl.col("copies_simulated") / 2)
                                       .log(), copies_simulated="copies_simulated", pos0="pos0", pos1="pos1")
        t = t.join(n, on="locus_id", how="left")
    return t


def _add_derived(d: pl.DataFrame) -> pl.DataFrame:
    return d.with_columns(arr_vs_flank=pl.col("depth20") - pl.col("flank20"),
                          inrep_vs_flank=pl.col("inrepeat") - pl.col("flank20"))


def usual_real(people=OTHERS) -> pl.DataFrame:
    """Per repeat and signal: mean over people of log(value / depth + small), centred per person."""
    parts = []
    for p in people:
        s = sigs.signals(sigs.features_file("sim", "real", p))
        cols = []
        for k in sigs.SIGNALS:
            v = np.log(s[k].to_numpy() / s["depth"][0] + 0.02)
            cols.append(pl.Series(k, v - np.nanmedian(v)))
        parts.append(pl.DataFrame([s["locus_id"], *cols]))
    d = pl.concat(parts).group_by("locus_id").agg([pl.col(k).mean() for k in sigs.SIGNALS])
    return _add_derived(d)


def zval(s: pl.DataFrame) -> pl.DataFrame:
    cols = []
    for k in sigs.SIGNALS:
        v = np.log(s[k].to_numpy() / s["depth"][0] + 0.02)
        cols.append(pl.Series(k, v - np.nanmedian(v)))
    return _add_derived(pl.DataFrame([s["locus_id"], *cols]))


def fit_halves(d: pl.DataFrame, cols: list[str], target: str = "yc") -> np.ndarray:
    odd = d["chrom"].str.replace("chr", "").cast(pl.Int32).to_numpy() % 2 == 1
    X = d.select(cols).to_numpy().astype(float)
    y = d[target].to_numpy()
    pred = np.full(len(y), np.nan)
    for train in (odd, ~odd):
        m = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, min_samples_leaf=50,
                                          l2_regularization=1.0, random_state=1)
        m.fit(X[train], y[train])
        pred[~train] = m.predict(X[~train])
    return pred


def explain(c: pl.DataFrame, t: pl.DataFrame, ur: pl.DataFrame, bz: pl.DataFrame, label: str, sets: dict) -> tuple:
    rows, preds = [], []
    for k in list(sigs.SIGNALS) + sigs.DERIVED:
        g = c.filter(pl.col("signal") == k).join(t, on=["locus_id", "chrom"], how="inner")
        g = g.join(ur.select("locus_id", usual_real=pl.col(k)), on="locus_id", how="left")
        g = g.join(bz.select("locus_id", b_value=pl.col(k)), on="locus_id", how="left")
        g = g.with_columns(yc=pl.col("y").clip(-CAP, CAP))
        tot = float(g["yc"].var())
        base = dict(comparison=label, signal=k, n_repeats=g.height, total_spread=tot,
                    capped=int((g["y"].abs() > CAP).sum()), chance_share=min(1.0, float(g["noise"].mean()) / tot))
        out = g.select("locus_id", "chrom", "yc", "noise")
        for name, cols in sets.items():
            cols = [x for x in cols if x in g.columns]
            p = fit_halves(g, cols)
            mse = float(np.mean((g["yc"].to_numpy() - p) ** 2))
            rows.append({**base, "traits": name, "explained_share": 1 - mse / tot})
            out = out.with_columns(pl.Series(f"pred_{name}", p))
        preds.append(out.with_columns(signal=pl.lit(k), comparison=pl.lit(label)))
    return pl.DataFrame(rows), pl.concat(preds)


def main() -> None:
    t = traits("HG00514")
    ur = usual_real()
    real = sigs.signals(sigs.features_file("sim", "real", "HG00514"))
    res, preds = [], []
    sim_sets = {"S": S_COLS, "N": N_COLS, "S+N": S_COLS + N_COLS, "S+N+H": S_COLS + N_COLS + H_COLS}
    for lab, tag in (("sim4", "seq4"), ("sim1", "standard")):
        b = sigs.signals(sigs.features_file("sim", tag, "HG00514"))
        r, p = explain(sigs.compare(real, b), t, ur, zval(b), lab, sim_sets)
        res.append(r)
        preds.append(p)
        print(r, flush=True)
    for x in OTHERS[:3]:
        others = [o for o in OTHERS if o != x]
        b = sigs.signals(sigs.features_file("sim", "real", x))
        tx = t.drop("len_minus_ref")   # X lengths not used here
        r, p = explain(sigs.compare(real, b), tx, usual_real(others), zval(b), f"real_{x}",
                       {"S": S_COLS, "S+H": S_COLS + H_COLS})
        res.append(r)
        preds.append(p)
        print(r, flush=True)
    out = pl.concat(res)
    out.write_csv(CMP / "explain_by_signal.tsv", separator="\t", float_precision=4)
    pl.concat(preds, how="diagonal_relaxed").write_parquet(CMP / "explain_predictions.parquet")
    with pl.Config(tbl_rows=200, tbl_width_chars=200):
        print(out.pivot(on="traits", index=["comparison", "signal", "total_spread", "chance_share"],
                        values="explained_share"))


if __name__ == "__main__":
    main()

"""Phase 1b step 4: do repeats fall into a few plain groups with different real-vs-simulated behaviour?

For three signals that matter to vntrlen (sigs.py):
  depth20         depth in the repeat (with the NEAT bug's exact factor taken out first)
  arr_vs_flank    depth in the repeat relative to depth beside it
  inrep_vs_flank  reads fully inside the repeat relative to depth beside it
a small decision tree (at most 6 groups, each at least 1,500 repeats) is grown on the odd-numbered chromosomes
from plain DNA traits only, and checked on the even-numbered ones: per group, the typical simulated / real ratio,
the spread inside the group, and the share of the difference the groups explain on the held-out half.
The same groups are then applied to other comparisons (real HG00514 vs other real people; platforms, platform_compare.py)
to see whether they behave the same way.

    python groups.py         (vntr_analysis env)
-> work/simulation/compare/groups_rules.txt, groups_by_signal.tsv, group_of_repeat.parquet
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from sklearn.tree import DecisionTreeRegressor, export_text

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import explain as ex  # noqa: E402
import sigs  # noqa: E402

CMP = sigs.CMP
TREE_COLS = ["arr_gc", "gc_10kb", "flank500_gc", "wide_gcrun_per100", "period", "ref_span", "arr_purity",
             "look_array_primary", "look_flank_primary", "cov_is_segdup", "arr_homopolymer6_share",
             "arr_lowgc_window_share", "cen_dist_mb", "motif_gc", "len_minus_ref"]
PLAIN = {"arr_gc": "GC of the repeat", "gc_10kb": "GC of the 20 kb around", "flank500_gc": "GC beside the repeat",
         "wide_gcrun_per100": "G/C runs per 100 bp", "period": "motif length", "ref_span": "repeat length in GRCh38",
         "arr_purity": "purity", "look_array_primary": "look-alike copies of the repeat elsewhere",
         "look_flank_primary": "look-alike copies of the flanks elsewhere", "cov_is_segdup": "in a segmental duplication",
         "arr_homopolymer6_share": "share in single-letter runs", "arr_lowgc_window_share": "share of very AT-rich 50 bp",
         "cen_dist_mb": "Mb to centromere", "motif_gc": "motif GC", "len_minus_ref": "person's length minus GRCh38"}
TARGETS = ["depth20", "arr_vs_flank", "inrep_vs_flank"]


def comparison_table(label: str) -> pl.DataFrame:
    real = sigs.signals(sigs.features_file("sim", "real", "HG00514"))
    tag = {"sim4": "seq4", "sim1": "standard"}.get(label)
    b = sigs.signals(sigs.features_file("sim", tag, "HG00514")) if tag else \
        sigs.signals(sigs.features_file("sim", "real", label))
    return sigs.compare(real, b)


def grow(d: pl.DataFrame, target: str) -> tuple[DecisionTreeRegressor, np.ndarray]:
    odd = d["chrom"].str.replace("chr", "").cast(pl.Int32).to_numpy() % 2 == 1
    X = d.select(TREE_COLS).fill_null(0).fill_nan(0).to_numpy()
    y = d["yc"].to_numpy()
    t = DecisionTreeRegressor(max_leaf_nodes=6, min_samples_leaf=1500, random_state=1).fit(X[odd], y[odd])
    return t, odd


def main() -> None:
    tr = ex.traits("HG00514")
    out_rules, rows, assign = [], [], []
    sim = comparison_table("sim4")
    for target in TARGETS:
        d = sim.filter(pl.col("signal") == target).join(tr, on=["locus_id", "chrom"])
        if target == "depth20":       # take the simulator bug's exact factor out first
            d = d.with_columns(pl.col("y") - (pl.col("log_neat_factor") - pl.col("log_neat_factor").median()))
        d = d.with_columns(yc=pl.col("y").clip(-ex.CAP, ex.CAP)).filter(pl.col("yc").is_finite())
        t, odd = grow(d, target)
        X = d.select(TREE_COLS).fill_null(0).fill_nan(0).to_numpy()
        leaf = t.apply(X)
        ids = {v: i + 1 for i, v in enumerate(sorted(set(leaf), key=lambda v: t.tree_.value[v][0][0]))}
        g = np.array([ids[v] for v in leaf])
        y = d["yc"].to_numpy()
        test = ~odd
        pred = t.predict(X)
        expl = 1 - np.mean((y[test] - pred[test]) ** 2) / np.var(y[test])
        out_rules.append(f"== {target} ({sigs.PLAIN[target]}): groups explain {expl:.1%} of the held-out "
                         f"difference\n" + export_text(t, feature_names=[PLAIN[c] for c in TREE_COLS], decimals=2)
                         + "leaf ids (low -> high sim/real): " + str({int(k): v for k, v in ids.items()}) + "\n")
        dd = d.select("locus_id", "chrom", "yc", "noise").with_columns(group=pl.Series(g), test=pl.Series(test))
        assign.append(dd.select("locus_id", "group").with_columns(signal=pl.lit(target)))
        for (grp,), gg in dd.filter(pl.col("test")).group_by(["group"]):
            rows.append(dict(signal=target, group=int(grp), n_heldout=gg.height,
                             sim_over_real=float(np.exp(gg["yc"].median())),
                             spread_in_group=float(gg["yc"].var()), chance_in_group=float(gg["noise"].mean()),
                             explained_heldout=expl))
        print(out_rules[-1], flush=True)
    (CMP / "groups_rules.txt").write_text("\n".join(out_rules))
    pl.DataFrame(rows).sort("signal", "group").write_csv(CMP / "groups_by_signal.tsv", separator="\t",
                                                          float_precision=4)
    ga = pl.concat(assign)
    ga.write_parquet(CMP / "group_of_repeat.parquet")
    # the same groups in real-vs-real comparisons (HG00514 real vs other real people)
    st = []
    for lab in ["sim4", "sim1"] + ex.OTHERS:
        c = comparison_table(lab)
        for target in TARGETS:
            x = c.filter(pl.col("signal") == target).join(ga.filter(pl.col("signal") == target).drop("signal"),
                                                          on="locus_id")
            st.append(x.with_columns(yc=pl.col("y").clip(-ex.CAP, ex.CAP)).group_by("group").agg(
                n=pl.len(), ratio=pl.col("yc").median().exp(), spread=pl.col("yc").var())
                .with_columns(signal=pl.lit(target), comparison=pl.lit(lab)))
    s = pl.concat(st)
    s.write_csv(CMP / "groups_in_other_comparisons.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=200, tbl_width_chars=200, float_precision=3):
        print(pl.read_csv(CMP / "groups_by_signal.tsv", separator="\t"))
        print(s.pivot(on="comparison", index=["signal", "group"], values="ratio").sort("signal", "group"))


if __name__ == "__main__":
    main()

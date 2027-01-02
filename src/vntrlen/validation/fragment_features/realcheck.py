"""Section 10a step 1b: does a REAL shorter-fragment library show the same feature changes as the chosen-pairs
copies?  Same person, same lab, same depth: Google NovaSeq PCR-plus (P2/P5, middle fragment ~303 bp) vs PCR-free
(N2/N5, 380/366 bp), both thinned to ~25x (section 6 copies `P?.orig_eq` and `N?.orig_f49`).  PCR-plus also
changes PCR itself (duplicates, GC curve, slippage), so this is a real library but not a pure fragment change.
Side by side: the section 6 chosen-pairs rebuild of the PCR-plus fragment spread (`N?.pcr_frag` vs its twin).

Part 1: median changed/base ratio of the main signals (all autosomal repeats, and by the person's repeat length).
Part 2: swap-back, as analyze.py (share of the score difference recovered when a feature group is put back).

    python realcheck.py      (vntr_analysis env)
-> src/VNTR_Benchmark/figures/fragment_features_real_{signals,swap}.tsv  (new)
"""
from __future__ import annotations

import json

import numpy as np
import polars as pl

import analyze as a

VARW = a.WORK
PCR = VARW / "pcr" / "phase3" / "vntrlen" / "features"
RL = VARW / "read_length" / "phase3" / "vntrlen" / "features"
SIG = ["n_spanning_norm", "irr_count_norm", "anchored_irr_count_norm", "array_depth_d20_norm",
       "depth_ratio_d20_w1000", "depth_ratio_d20_w2000", "partial_repeat_frac", "spanning_tlen_shift",
       "flank_depth_d20_w1000", "mapq0_frac"]


def load(path_dir, person):
    return pl.read_parquet(path_dir / f"{person}.shipped_GRCh38_v1.features.parquet").sort("locus_id")


def comparisons():
    out = []
    for n, p, person in (("N2", "P2", "HG002"), ("N5", "P5", "HG005")):
        rb = json.loads((VARW / "pcr" / "phase3" / "reads" / n / "rebuild.json").read_text())
        flat = f"flat{round(100 * rb['common_share'])}"
        out.append((f"{person} real PCR-plus vs PCR-free", person, PCR / f"{p}.orig_eq", RL / f"{n}.orig_f49"))
        out.append((f"{person} chosen-pairs copy of PCR-plus fragments", person, PCR / f"{n}.pcr_frag",
                    VARW / "pcr" / "phase3" / "vntrlen" / "features" / f"{n}.{flat}"
                    if (PCR / f"{n}.{flat}").exists() else VARW / "fragment_length" / "phase3" / "vntrlen" /
                    "features" / f"{n}.{flat}"))
        out.append((f"{person} chance control", person, PCR / f"{n}.orig_f49_s2", RL / f"{n}.orig_f49"))
    return out


def main():
    ms = a.store.all_sets()[0]
    L = a.sr.loci().select("locus_id", "bp_per_unit")
    rows, srows = [], []
    for lab, person, cdir, bdir in comparisons():
        C, B = load(cdir, person), load(bdir, person)
        assert C["locus_id"].equals(B["locus_id"])
        tr = a.sr.truth({person}).join(L, on="locus_id").select("locus_id", bp=pl.col("truth") * pl.col("bp_per_unit") / 2)
        keep = B["chrom"].cast(pl.Utf8).is_in(a.AUTO).fill_null(False)
        d = B.select("locus_id").with_columns(keep=keep).join(tr, on="locus_id", how="left")
        for s in SIG:
            b, c = B[s].cast(pl.Float64).to_numpy(), C[s].cast(pl.Float64).to_numpy()
            for band, lo, hi in (("all", 0, 1e12), ("<100 bp", 0, 100), ("100-299 bp", 100, 300),
                                 ("300-999 bp", 300, 1000), (">=1000 bp", 1000, 1e12)):
                bp = d["bp"].fill_null(-1).to_numpy()
                m = d["keep"].to_numpy() & np.isfinite(b) & np.isfinite(c) & (np.abs(b) > 0)
                if band != "all":
                    m &= (bp >= lo) & (bp < hi)
                rows.append(dict(comparison=lab, signal=s, band=band, n=int(m.sum()),
                                 median_ratio=float(np.median(c[m] / b[m])) if m.any() else np.nan))
        if "chance" in lab:
            continue
        cols = a.model_features(ms)
        G = {g: [x for x in cols if f(x)] for g, f in a.GROUPS.items()}
        tests = {"nothing": [], "everything": cols, "pairs crossing only": G["pairs crossing the repeat"],
                 "all except pairs crossing": [x for x in cols if x not in G["pairs crossing the repeat"]],
                 "reads inside + depth": G["reads inside / anchored"] + G["depth in and beside"],
                 "n_spanning_norm only": ["n_spanning_norm"], "sample-level only": G["sample-level (nuis_*)"]}
        sc = {}
        for name, grp in tests.items():
            s = a.score(C.with_columns([B[x] for x in grp]) if grp else C, ms, person)
            sc[name] = s
            for r in s.iter_rows(named=True):
                srows.append(dict(comparison=lab, test=name, **r))
            print(lab, name, s.filter(pl.col("spread") == "all")["improvement"].item(), flush=True)
    sw = pl.DataFrame(srows)
    ref = sw.filter(pl.col("test") == "nothing").select("comparison", "spread", changed=pl.col("improvement"))
    base = sw.filter(pl.col("test") == "everything").select("comparison", "spread", base_score=pl.col("improvement"))
    sw = sw.join(ref, on=["comparison", "spread"]).join(base, on=["comparison", "spread"]).with_columns(
        recovered=(pl.col("improvement") - pl.col("changed")) / (pl.col("base_score") - pl.col("changed")))
    pl.DataFrame(rows).write_csv(a.FIG / "fragment_features_real_signals.tsv", separator="\t", float_precision=4)
    sw.write_csv(a.FIG / "fragment_features_real_swap.tsv", separator="\t", float_precision=4)


if __name__ == "__main__":
    main()

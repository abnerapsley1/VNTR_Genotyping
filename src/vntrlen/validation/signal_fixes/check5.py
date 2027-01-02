"""Fix 5 check (before any scoring): does the read-length geometry of fixes.readlen_fix predict how the
reads-inside signals change with read length, and does the conversion bring the cut copies back to the base?

Comparisons (section 4 copies, same depth): N2/N5 cut to 126 / 100 / 75 bases vs the uncut re-aligned base
(rl150_f49); W2 cut 250 -> 150 (rl150_eq vs rl250_f55).  Per band of the person's true mean allele length:
observed ratio (sum over repeats, copy / base), the geometric prediction, and the ratio after converting both
to 150 bases.  No setting is fitted (0.8 = vntrlen's own 80% rule).

    python check5.py      (vntr_analysis env)
-> src/VNTR_Benchmark/figures/signal_fix5_check.tsv (new)
"""
from __future__ import annotations

import sys

import numpy as np
import polars as pl

import fixes as fx

sys.path.insert(0, str(fx.ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402

RL = fx.WORK / "variables" / "read_length" / "phase3" / "vntrlen" / "features"
FIG = fx.ROOT / "src" / "VNTR_Benchmark" / "figures"
AUTO = [f"chr{i}" for i in range(1, 23)]
BANDS = [0, 100, 150, 200, 300, 500, 1000, 1e9]
SIG = ["irr_count_norm", "irr_frac", "partial_repeat_frac", "anchored_irr_count_norm"]


def load(tag, person):
    return pl.read_parquet(RL / tag / f"{person}.shipped_GRCh38_v1.features.parquet")


def main():
    from vntrlen import store
    import os
    os.environ.setdefault("VNTRLEN_HOME", str(fx.WORK / "variables" / "phase3" / "home"))
    loci = store.all_sets()[0].loci
    comps = []
    for p, person in (("2", "HG002"), ("5", "HG005")):
        for c in ("rl126_eq", "rl100_eq", "rl75_eq"):
            comps.append((f"{person} {c} vs 150", person, f"N{p}.rl150_f49", f"N{p}.{c}"))
    comps.append(("HG002 W2 150 (cut) vs 250", "HG002", "W2.rl250_f55", "W2.rl150_eq"))
    comps.append(("HG002 W2 250 vs 150 (cut)", "HG002", "W2.rl150_eq", "W2.rl250_f55"))
    L = sr.loci().select("locus_id", "bp_per_unit")
    rows = []
    for lab, person, tb, tc in comps:
        tr = sr.truth({person}).join(L, on="locus_id").select("locus_id", Lt=pl.col("truth") * pl.col("bp_per_unit") / 2)
        b, c = load(tb, person), load(tc, person)
        rb, rc = fx.read_length(b), fx.read_length(c)
        bf, cf = fx.readlen_fix(b, loci), fx.readlen_fix(c, loci)
        keep = ["locus_id", "chrom"] + SIG
        d = (b.select(keep).join(c.select("locus_id", *[pl.col(s).alias(f"{s}_c") for s in SIG]), on="locus_id")
             .join(bf.select("locus_id", *[pl.col(s).alias(f"{s}_bf") for s in SIG]), on="locus_id")
             .join(cf.select("locus_id", *[pl.col(s).alias(f"{s}_cf") for s in SIG]), on="locus_id")
             .join(tr, on="locus_id").filter(pl.col("chrom").is_in(AUTO)))
        Lt = d["Lt"].to_numpy()
        for lo, hi in zip(BANDS[:-1], BANDS[1:]):
            m = (Lt >= lo) & (Lt < hi)
            g = d.filter(pl.Series(m))
            for s in SIG:
                x, y = g[s].cast(pl.Float64).to_numpy(), g[f"{s}_c"].cast(pl.Float64).to_numpy()
                xf, yf = g[f"{s}_bf"].cast(pl.Float64).to_numpy(), g[f"{s}_cf"].cast(pl.Float64).to_numpy()
                ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(xf) & np.isfinite(yf)
                if ok.sum() < 30 or x[ok].sum() <= 0:
                    continue
                Lb = Lt[m][ok]
                if s == "irr_count_norm":
                    pe = fx.expected_reads_inside(Lb, rc).sum() / max(fx.expected_reads_inside(Lb, rb).sum(), 1e-9)
                elif s == "irr_frac":
                    sh = lambda r: (fx._n_pos(Lb, r, 0.8) / np.maximum(fx._n_pos(Lb, r, 1e-6), 1e-9))  # noqa: E731
                    pe = sh(rc).mean() / max(sh(rb).mean(), 1e-9)
                elif s == "partial_repeat_frac":
                    sh = lambda r: ((fx._n_pos(Lb, r, 0.3) - fx._n_pos(Lb, r, 0.8))  # noqa: E731
                                    / np.maximum(fx._n_pos(Lb, r, 1e-6), 1e-9))
                    pe = sh(rc).mean() / max(sh(rb).mean(), 1e-9)
                else:
                    pe = np.nan
                rows.append(dict(comparison=lab, band=f"{lo:g}-{hi:g}", signal=s, n=int(ok.sum()),
                                 observed=float(y[ok].sum() / x[ok].sum()), predicted=float(pe),
                                 after_fix=float(yf[ok].sum() / xf[ok].sum()) if xf[ok].sum() > 0 else np.nan))
    t = pl.DataFrame(rows)
    t.write_csv(FIG / "signal_fix5_check.tsv", separator="\t", float_precision=3)
    pl.Config.set_tbl_rows(400)
    pl.Config.set_tbl_width_chars(200)
    print(t.filter(pl.col("signal") != "anchored_irr_count_norm").with_columns(pl.col("observed", "predicted", "after_fix").round(2)))
    print(t.filter(pl.col("signal") == "anchored_irr_count_norm").with_columns(pl.col("observed", "after_fix").round(2)))


if __name__ == "__main__":
    main()

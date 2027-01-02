"""Plan 10b-4 step 2: how much each in-repeat-read rule's count moves between two libraries of the same person, and
whether it still tells repeat lengths apart.  Reads count_irr.py outputs (work/irr_rule/counts/) and the flank depth
from each read set's own vntrlen signals (jobs.feat_path).

    python compare.py        -> src/VNTR_Benchmark/figures/irr_rule_stability.tsv, irr_rule_separation.tsv

stability (per pair, rule, spread group): the model's irr_count_norm (reads inside / flank depth at MAPQ>=20, 2 kb)
  shift_pct    = 100 * (middle (median) per-repeat ratio X/Y - 1)       systematic change
  typical_pct  = middle (median) of 100 * |X/Y - 1| per repeat             systematic + random change
  both on repeats with >= 5 old-rule reads in Y (the same repeats for every rule, so rules are compared like for
  like); pooled_pct = 100 * (sum of X / sum of Y - 1) over all repeats (dominated by a few very deep repeats)
separation: Spearman correlation (across repeats of a group) between the count and the long-read length in bp, per
  read set with truth (column corr_truth); for the 35 training people (read_set train35_within_repeat) the mean
  within-repeat Pearson correlation across people.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import jobs as J  # noqa: E402

ROOT = J.ROOT
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402

FIG = ROOT / "src" / "VNTR_Benchmark" / "figures"
RULES = {"kmer": "old (80% of 5-mers)", "kcovq80": "kcov 0.80", "kcovq85": "kcov 0.85", "kcovq90": "kcov 0.90",
         "kcovq95": "kcov 0.95", "kcov85": "kcov 0.85 no quality", "kcov90": "kcov 0.90 no quality",
         "eh95": "ExpansionHunter 0.90", "eh90": "ExpansionHunter 0.80"}
GROUPS = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000"]
# label, X, Y, kind, used for the choice (design) or reported after it (held)
PAIRS = [
    ("noise floor: other half, HG002", "N2.orig_f49_s2", "N2.orig_f49", "noise", "held"),
    ("noise floor: other half, HG005", "N5.orig_f49_s2", "N5.orig_f49", "noise", "held"),
] + [(f"errors {lv}, {p}", f"{s}.err_{lv}", f"{s}.err_none", "errors", "held")
     for s, p in (("N2", "HG002"), ("N5", "HG005")) for lv in J.LEVELS[1:]] + [
    ("PCR-plus vs PCR-free, HG002 (P2/N2)", "P2.orig_f49", "N2.orig_f49", "pcr", "held"),
    ("PCR-plus vs PCR-free, HG005 (P5/N5)", "P5.orig_f49", "N5.orig_f49", "pcr", "held"),
    ("Element vs NovaSeq, HG002 (ES2/N2)", "ES2.eq", "N2.orig_f49", "element", "held"),
    ("Element vs NovaSeq, HG005 (ES5/N5)", "ES5.eq", "N5.orig_f49", "element", "held"),
    ("Element long vs standard insert, HG002", "EL2.eq", "ES2.eq", "element", "held"),
    ("Element long vs standard insert, HG005", "EL5.eq", "ES5.eq", "element", "held"),
    ("A1 PCR-plus vs A0", "A1", "A0", "platform", "design"),
    ("A2 HiSeq X vs A0", "A2", "A0", "platform", "design"),
    ("A3 HiSeq X PCR-plus vs A0", "A3", "A0", "platform", "design"),
    ("G HiSeq 2500 vs 1000 Genomes HG00514", "G", "HG00514", "platform", "design"),
    ("C1 PCR-plus vs C0", "C1", "C0", "platform", "held"),
    ("C2 HiSeq X vs C0", "C2", "C0", "platform", "held"),
    ("C3 HiSeq X PCR-plus vs C0", "C3", "C0", "platform", "held"),
    ("D Ultima vs A0", "D", "A0", "platform", "held"),
    ("E Element vs C0", "E", "C0", "platform", "held"),
    ("F MGI vs A0", "F", "A0", "platform", "held"),
]


def loci() -> pl.DataFrame:
    return sr.loci().select("locus_id", "bp_per_unit", "spread")


_ALL = {x["tag"]: x for g in J.jobs().values() for x in g}
_CACHE: dict[str, pl.DataFrame | None] = {}


def table(tag: str) -> pl.DataFrame | None:
    """Per repeat: norm_<rule> = irr_<rule> / flank depth, raw irr_<rule>, n_arr."""
    if tag in _CACHE:
        return _CACHE[tag]
    f = J.OUT / f"{tag}.parquet"
    if not f.exists() and tag in J.TRAIN35:           # counted by step3_counts.py (shipped rule + kcov only)
        f = J.VAL / "work" / "irr_rule" / "step3" / "train" / f"{tag}.full.parquet"
    fp = J.feat_path(_ALL[tag]) if tag in _ALL else None
    if not f.exists() or fp is None:
        _CACHE[tag] = None
        return None
    c = pl.read_parquet(f).filter(pl.col("ok"))
    d = pl.read_parquet(fp, columns=["locus_id", "flank_depth_d20_w2000"]).rename({"flank_depth_d20_w2000": "flank"})
    t = c.join(d, on="locus_id").filter(pl.col("flank") > 0)
    t = t.with_columns([(pl.col(f"irr_{r}") / pl.col("flank")).alias(f"norm_{r}") if f"irr_{r}" in t.columns
                        else pl.lit(None, dtype=pl.Float64).alias(f"norm_{r}") for r in RULES])
    _CACHE[tag] = t
    return t


def stability(lc: pl.DataFrame) -> pl.DataFrame:
    rows = []
    for label, x, y, kind, use in PAIRS:
        tx, ty = table(x), table(y)
        if tx is None or ty is None:
            continue
        j = tx.select("locus_id", *[f"norm_{r}" for r in RULES]).join(
            ty.select("locus_id", "irr_kmer", *[f"norm_{r}" for r in RULES]), on="locus_id", suffix="_y").join(
            lc, on="locus_id")
        for g in GROUPS + ["all"]:
            s = j if g == "all" else j.filter(pl.col("spread") == g)
            sub = s.filter(pl.col("irr_kmer") >= 5)
            for r in RULES:
                sx, sy = s[f"norm_{r}"].sum(), s[f"norm_{r}_y"].sum()
                ratio = sub[f"norm_{r}"] / sub[f"norm_{r}_y"]
                ratio = ratio.filter(ratio.is_finite() & (ratio > 0))
                rows.append(dict(pair=label, x=x, y=y, kind=kind, use=use, spread=g, rule=r,
                                 n_repeats=s.height, n_with_irr=sub.height,
                                 shift_pct=100 * (float(ratio.median()) - 1) if ratio.len() else None,
                                 typical_pct=100 * float((ratio - 1).abs().median()) if ratio.len() else None,
                                 pooled_pct=100 * (sx / sy - 1) if sy > 0 else None))
    return pl.DataFrame(rows)


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 10:
        return float("nan")
    ra = pl.Series(a[ok]).rank().to_numpy()
    rb = pl.Series(b[ok]).rank().to_numpy()
    return float(np.corrcoef(ra, rb)[0, 1])


def separation(lc: pl.DataFrame) -> pl.DataFrame:
    tags = [t for t in _ALL if table(t) is not None]
    people = {_ALL[t]["person"] for t in tags}
    tr = sr.truth(people)
    rows = []
    for t in tags:
        p = _ALL[t]["person"]
        j = table(t).join(tr.filter(pl.col("sample_id") == p), on="locus_id").join(lc, on="locus_id").with_columns(
            truth_bp=pl.col("truth") * pl.col("bp_per_unit"))
        for g in GROUPS + ["all"]:
            s = j if g == "all" else j.filter(pl.col("spread") == g)
            for r in RULES:
                rows.append(dict(read_set=t, person=p, spread=g, rule=r, n_repeats=s.height,
                                 corr_truth=_spearman(s[f"norm_{r}"].to_numpy(), s["truth_bp"].to_numpy())))
    # within repeat, across the 35 training people
    tp = [t for t in J.TRAIN35 if table(t) is not None]
    if len(tp) >= 10:
        allp = pl.concat([table(t).select("locus_id", *[f"norm_{r}" for r in RULES]).with_columns(sample_id=pl.lit(t))
                          for t in tp]).join(tr, on=["sample_id", "locus_id"]).join(lc, on="locus_id")
        common = None                    # repeats where the old rule's count varies: the same repeats for every rule
        for r in RULES:
            g = (allp.group_by("locus_id", "spread")
                 .agg(n=pl.len(), st=pl.col("truth").std(), sx=pl.col(f"norm_{r}").std(),
                      rr=pl.corr(f"norm_{r}", "truth"))
                 .filter((pl.col("n") >= 10) & (pl.col("st") > 0)))
            if common is None:
                common = g.filter(pl.col("sx") > 0)["locus_id"]
            g = g.filter(pl.col("locus_id").is_in(common.implode())).with_columns(
                rr=pl.when(pl.col("sx") > 0).then(pl.col("rr")).otherwise(0.0))
            for sp in GROUPS + ["all"]:
                s = g if sp == "all" else g.filter(pl.col("spread") == sp)
                rows.append(dict(read_set=f"train{len(tp)}_within_repeat", person="train", spread=sp, rule=r,
                                 n_repeats=s.height, corr_truth=float(s["rr"].mean()) if s.height else None))
    return pl.DataFrame(rows)


def main() -> None:
    lc = loci()
    st = stability(lc)
    st.write_csv(FIG / "irr_rule_stability.tsv", separator="\t", float_precision=2)
    se = separation(lc)
    se.write_csv(FIG / "irr_rule_separation.tsv", separator="\t", float_precision=3)
    print(st.filter(pl.col("spread") == "all").pivot(on="rule", index="pair", values="shift_pct"))


if __name__ == "__main__":
    main()

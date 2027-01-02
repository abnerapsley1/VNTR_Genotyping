"""Which of vntrlen's features make it sensitive to fragment length?  (docs/variable_decomposition_plan.md,
section 10, fragment length, step 1: "idea 2".)

Uses the phase 3 fragment-length copies (section 5), which are already on disk: each changed copy has a
same-depth twin made from the same reads by the same tool, differing only in which read pairs were kept
(part A: N2/N5 with a chosen middle fragment length) or in the library (part B: Element standard vs long insert).
Nothing is re-extracted and no model is changed.

Part 1, "which features move":  for every model feature, the difference changed - twin over all autosomal
repeats, compared with the same difference for the chance control (the twin thinned with another seed).
  moved_x_chance = RMS(changed - twin) / RMS(chance - twin)      1 = moves no more than read sampling does
  shift_x_chance = mean(changed - twin) / RMS(chance - twin)     signed, systematic part
Sample-level values (nuis_*) are reported as twin -> changed values.

Part 2, "which features cause the damage" (swap-back): re-run vntrlen's model on the changed copy's features,
with one group of features put back to the twin's values, and score against the long-read truth as the paper
does.  recovered = (score with the group put back - changed score) / (twin score - changed score).
Check: re-running the saved features reproduces the saved calls (max difference 5e-5 units, the TSV rounding).

    VNTRLEN_HOME=<phase3 home> python analyze.py      (vntr_analysis env)
-> src/VNTR_Benchmark/figures/fragment_features_{moves,sample_values,swap}.tsv   (new files)
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = HERE.parent / "work" / "variables"
os.environ.setdefault("VNTRLEN_HOME", str(WORK / "phase3" / "home"))
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402
from vntrlen import depthcheck, genotype, store  # noqa: E402

gm = sr.gm
FIG = ROOT / "src" / "VNTR_Benchmark" / "figures"
FL = WORK / "fragment_length" / "phase3" / "vntrlen"
AUTO = [f"chr{i}" for i in range(1, 23)]
PERSON = {"N2": "HG002", "N5": "HG005", "ES2": "HG002", "EL2": "HG002", "ES5": "HG005", "EL5": "HG005"}

GROUPS = {
    "pairs crossing the repeat": lambda c: c.startswith(("n_spanning", "spanning_", "pa_")),
    "reads inside / anchored": lambda c: c.startswith(("irr_", "anchored_irr", "partial_repeat", "mate_unmapped",
                                                        "n_anchored_pairs")),
    "depth in and beside": lambda c: c.startswith(("array_depth", "array_reads", "flank_depth", "depth_ratio",
                                                    "mapq0_frac")),
    "clipped / discordant": lambda c: c.startswith(("clip_", "discordant_")),
    "motif content": lambda c: c.startswith("mc_"),
    "sample-level (nuis_*)": lambda c: c.startswith("nuis_"),
}
SINGLES = ["n_spanning_norm", "n_spanning", "spanning_tlen_shift", "spanning_tlen_median", "spanning_tlen_mad",
           "spanning_tlen_p10", "spanning_tlen_p90", "spanning_len_gap", "spanning_tlen_bimodality",
           "discordant_count_norm", "anchored_irr_count_norm", "n_anchored_pairs_norm",
           "nuis_insert_median", "nuis_insert_mad", "nuis_insert_p10", "nuis_insert_p90"]


def plan() -> dict:
    return json.loads((WORK / "fragment_length" / "phase3" / "plan.json").read_text())


def pairs() -> list[tuple[str, str, str, str]]:
    """(label, changed copy, twin, chance copy) with copies named <source>.<tag>."""
    out = []
    for src, v in plan().items():
        low = min(v["levels"].values(), key=lambda x: x["share"])
        ch = f"{src}.flat{round(100 * low['share'])}_s2"
        for t, x in sorted(v["levels"].items(), key=lambda kv: int(kv[0])):
            out.append((f"{src} middle {t} bp", f"{src}.frag{t}", f"{src}.flat{round(100 * x['share'])}", ch))
        out.append((f"{src} chance control", ch, f"{src}.flat{round(100 * low['share'])}", ch))
    for p in ("2", "5"):
        out.append((f"ES{p}/EL{p} Element long vs standard insert", f"EL{p}.eq", f"ES{p}.eq", f"ES{p}.eq_s2"))
        out.append((f"ES{p} Element chance control", f"ES{p}.eq_s2", f"ES{p}.eq", f"ES{p}.eq_s2"))
    return out


_cache: dict[str, pl.DataFrame] = {}


def feats(copy: str) -> pl.DataFrame:
    if copy not in _cache:
        src = copy.split(".")[0]
        f = FL / "features" / copy / f"{PERSON[src]}.shipped_GRCh38_v1.features.parquet"
        _cache[copy] = pl.read_parquet(f).sort("locus_id")
    return _cache[copy]


def model_features(ms) -> list[str]:
    st = ms.stack
    cols = set(st.features) | set(st.transfer_features)
    from vntrlen import curves
    cols |= set(curves.SIGNAL_SHORTLIST)
    return sorted(c for c in cols if not c.startswith("cov_") and c not in ("period", "plc_pred", "plc_resid_sd",
                                                                           "plc_available", "transfer_pred",
                                                                           "transfer_ood"))


def moves(ms) -> tuple[pl.DataFrame, pl.DataFrame]:
    cols = model_features(ms)
    rows, srows = [], []
    for lab, c, t, ch in pairs():
        if "chance" in lab:
            continue
        A, B, C = feats(t), feats(c), feats(ch)
        keep = A["chrom"].cast(pl.Utf8).is_in(AUTO).fill_null(False).to_numpy().astype(bool)
        for col in cols:
            if col not in A.columns:
                continue
            a = A[col].cast(pl.Float64).to_numpy()[keep]
            b = B[col].cast(pl.Float64).to_numpy()[keep]
            x = C[col].cast(pl.Float64).to_numpy()[keep]
            if col.startswith("nuis_"):
                srows.append(dict(comparison=lab, feature=col, twin=float(np.nanmedian(a)),
                                  changed=float(np.nanmedian(b))))
                continue
            ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(x)
            d, dc = b[ok] - a[ok], x[ok] - a[ok]
            noise = float(np.sqrt(np.mean(dc ** 2))) if ok.any() else np.nan
            # missing-ness can move too (e.g. spanning_tlen_* is empty when no pair crosses)
            miss_a, miss_b = float(np.mean(~np.isfinite(a))), float(np.mean(~np.isfinite(b)))
            rows.append(dict(comparison=lab, feature=col, n=int(ok.sum()),
                             moved_x_chance=float(np.sqrt(np.mean(d ** 2))) / noise if noise > 0 else np.nan,
                             shift_x_chance=float(np.mean(d)) / noise if noise > 0 else np.nan,
                             median_ratio=float(np.nanmedian(np.where(np.abs(a[ok]) > 0, b[ok] / a[ok], np.nan)))
                             if ok.any() else np.nan,
                             missing_twin=miss_a, missing_changed=miss_b))
    return pl.DataFrame(rows), pl.DataFrame(srows)


_truth: dict[str, pl.DataFrame] = {}


def score(feat: pl.DataFrame, ms, person: str) -> pl.DataFrame:
    dep = feat["nuis_depth_median"].drop_nulls()[0]
    ds = depthcheck.choose(depthcheck.load(ms.dir, ms.name), dep)
    out = genotype.predict_rows(feat, ms, False, None, False, ds)
    calls = out.select("locus_id", "chrom", vntrlen=pl.when(pl.col("tier") == "NA").then(None)
                       .otherwise(pl.col("est_units")).cast(pl.Float64)).filter(pl.col("chrom").is_in(AUTO))
    if person not in _truth:
        _truth[person] = sr.truth({person}).join(sr.loci(), on="locus_id", how="inner")
    d = _truth[person].join(calls.drop("chrom"), on="locus_id", how="inner")
    s = gm.score(d.filter(pl.col("vntrlen").is_finite()), "vntrlen", pooled=True)
    return s.select("spread", "improvement", "mean_abs_err", mean_est=pl.lit(float(d["vntrlen"].mean())))


def swap(ms) -> pl.DataFrame:
    cols = model_features(ms)
    tests = {"nothing (changed copy as is)": [], "everything (= twin)": cols}
    tests |= {g: [c for c in cols if f(c)] for g, f in GROUPS.items()}
    tests |= {f"only {c}": [c] for c in SINGLES if c in cols}
    rows = []
    for lab, c, t, _ in pairs():
        if "chance" in lab:
            continue
        person = PERSON[c.split(".")[0]]
        A, B = feats(t), feats(c)
        assert A["locus_id"].equals(B["locus_id"])
        tw = score(A, ms, person).with_columns(test=pl.lit("twin"))
        rows.append(tw.with_columns(comparison=pl.lit(lab)))
        for name, group in tests.items():
            f = B.with_columns([A[x] for x in group if x in A.columns]) if group else B
            s = score(f, ms, person).with_columns(test=pl.lit(name), comparison=pl.lit(lab),
                                                  n_features=pl.lit(len(group)))
            rows.append(s)
            print(lab, name, s.filter(pl.col("spread") == "all")["improvement"].item(), flush=True)
    d = pl.concat(rows, how="diagonal_relaxed")
    base = d.filter(pl.col("test") == "nothing (changed copy as is)").select(
        "comparison", "spread", changed=pl.col("improvement"))
    twin = d.filter(pl.col("test") == "twin").select("comparison", "spread", twin_score=pl.col("improvement"))
    return (d.join(base, on=["comparison", "spread"]).join(twin, on=["comparison", "spread"])
            .with_columns(recovered=(pl.col("improvement") - pl.col("changed")) / (pl.col("twin_score") - pl.col("changed"))))


def main() -> None:
    ms = store.all_sets()[0]
    mv, sv = moves(ms)
    mv.write_csv(FIG / "fragment_features_moves.tsv", separator="\t", float_precision=4)
    sv.write_csv(FIG / "fragment_features_sample_values.tsv", separator="\t", float_precision=4)
    sw = swap(ms)
    sw.write_csv(FIG / "fragment_features_swap.tsv", separator="\t", float_precision=4)


if __name__ == "__main__":
    main()

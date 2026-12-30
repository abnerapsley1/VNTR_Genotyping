"""Phase 1b part 2: can a per-repeat correction turn one real platform's signals into the baseline platform's,
so that vntrlen's score comes back?  (Signal level: no re-alignment.)

Corrections (all make platform b look like baseline a; y = log(b / a) per repeat and signal, sigs.py):
  traits_half   G (HiSeq 2500, HG00514) vs the standard data: y predicted from DNA traits, learned on the other
                half of the chromosomes (explain.fit_halves).  Scored on all repeats (each from the other half).
  traits_other  HG005's C1/C2/C3/E: y predicted from DNA traits learned on HG002's matching change (A1/A2/A3/F vs
                A0), all chromosomes; and the reverse (HG002 corrected with HG005's).  No data of the corrected
                person is used.
  raw_other     the other person's own per-repeat y used directly (per-repeat factor, no traits)
  swap_base     the baseline's depth and in-repeat signals put in (upper limit, as phase 1's swap test)

    python platform_correct.py fit        (vntr_analysis env)  -> work/simulation/compare/platform_corr/<b>.<variant>.parquet
    python platform_correct.py predict    (vntrlen env)        -> work/simulation/compare/vntrlen/platform/<b>.<variant>.tsv
    python platform_correct.py score      (vntr_analysis env)  -> work/simulation/compare/platform_correct_scores.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

FAMS = ["depth20", "depth0", "flank20", "inrepeat", "anchored", "partial", "spanning"]
PERSON = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "D": "HG002", "F": "HG002",
          "C0": "HG005", "C1": "HG005", "C2": "HG005", "C3": "HG005", "E": "HG005", "G": "HG00514"}
BASE = {"A1": "A0", "A2": "A0", "A3": "A0", "D": "A0", "F": "A0", "C1": "C0", "C2": "C0", "C3": "C0", "E": "C0",
        "G": "std"}
PARTNER = {"A1": "C1", "A2": "C2", "A3": "C3", "F": "E", "C1": "A1", "C2": "A2", "C3": "A3", "E": "F"}


def _paths():
    import sigs
    return sigs.CMP / "platform_corr", sigs.CMP / "vntrlen" / "platform"


def fit() -> None:
    import explain as ex
    import sigs
    from sklearn.ensemble import HistGradientBoostingRegressor
    out, _ = _paths()
    out.mkdir(parents=True, exist_ok=True)

    def sig(did):
        return sigs.signals(sigs.features_file("sim", "real", "HG00514") if did == "std"
                            else sigs.features_file("platform", did))

    comps = {}
    for b, a in BASE.items():
        try:
            comps[b] = sigs.compare(sig(a), sig(b)).filter(pl.col("signal").is_in(FAMS))
        except FileNotFoundError:
            print("skip", b)
    for b, c in comps.items():
        t = ex.traits(PERSON[b]).drop("len_minus_ref", "longer_copy_bp")
        cols = [x for x in ex.S_COLS if x in t.columns]
        if b == "G":
            parts = []
            for k in FAMS:
                g = c.filter(pl.col("signal") == k).join(t, on=["locus_id", "chrom"]).with_columns(
                    yc=pl.col("y").clip(-ex.CAP, ex.CAP))
                parts.append(g.select("locus_id", signal=pl.lit(k), yhat=pl.Series(ex.fit_halves(g, cols))))
            pl.concat(parts).write_parquet(out / f"{b}.traits_half.parquet")
        p = PARTNER.get(b)
        if p and p in comps:
            tp = ex.traits(PERSON[p]).drop("len_minus_ref", "longer_copy_bp")
            parts, raw = [], []
            for k in FAMS:
                gp = comps[p].filter(pl.col("signal") == k).join(tp, on=["locus_id", "chrom"]).with_columns(
                    yc=pl.col("y").clip(-ex.CAP, ex.CAP))
                m = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31,
                                                  min_samples_leaf=50, l2_regularization=1.0, random_state=1)
                m.fit(gp.select(cols).to_numpy().astype(float), gp["yc"].to_numpy())
                g = t.select("locus_id", *cols)
                parts.append(pl.DataFrame({"locus_id": g["locus_id"], "signal": k,
                                           "yhat": m.predict(g.select(cols).to_numpy().astype(float))}))
                raw.append(gp.select("locus_id", signal=pl.lit(k), yhat="yc"))
            pl.concat(parts).write_parquet(out / f"{b}.traits_other.parquet")
            pl.concat(raw).write_parquet(out / f"{b}.raw_other.parquet")
        print(b, "fitted", flush=True)


def predict() -> None:
    import correct as cr
    from common import WORK
    corr, vdir = _paths()
    vdir.mkdir(parents=True, exist_ok=True)
    ms = [s for s in cr.store.all_sets() if s.source == "shipped"][0]

    def feats(did):
        if did == "std":
            return pl.read_parquet(WORK / "features" / "real" / f"HG00514.{ms.name}.features.parquet")
        return pl.read_parquet(sorted((WORK / "compare" / "platform" / "features" / did).glob("*.features.parquet"))[0])

    for f in sorted(corr.glob("*.parquet")):
        b, variant = f.stem.split(".")
        dest = vdir / f"{b}.{variant}.tsv"
        if dest.exists():
            continue
        x = feats(b).sort("locus_id")
        depth = float(x["nuis_depth_median"].drop_nulls().median())
        y = pl.read_parquet(f).with_columns(fac=(-pl.col("yhat")).exp().fill_nan(1.0)).pivot(
            on="signal", index="locus_id", values="fac")
        p = cr.swp.predict(cr.scaled(x, y), ms, depth)
        p.select("locus_id", "est_units", "tier", "ci90_lo_units", "ci90_hi_units").write_csv(dest, separator="\t")
        print(dest, flush=True)
    for b, a in BASE.items():          # upper limit: baseline depth and in-repeat signals put in
        dest = vdir / f"{b}.swap_base.tsv"
        try:
            x, base = feats(b).sort("locus_id"), feats(a).sort("locus_id")
        except IndexError:
            continue
        if dest.exists():
            continue
        x = x.join(base.select("locus_id"), on="locus_id", how="semi")
        base = base.join(x.select("locus_id"), on="locus_id", how="semi")
        fam = [c for c in x.columns if cr.swp.FAMILIES["depth"](c) or cr.swp.FAMILIES["inrepeat"](c)]
        depth = float(x["nuis_depth_median"].drop_nulls().median())
        p = cr.swp.predict(x.with_columns([base[c] for c in fam]), ms, depth)
        p.select("locus_id", "est_units", "tier", "ci90_lo_units", "ci90_hi_units").write_csv(dest, separator="\t")
        print(dest, flush=True)


def score() -> None:
    import score_sim as ss
    sr = ss.sr
    corr, vdir = _paths()
    rows = []
    for b in BASE:
        person = PERSON[b]
        files = {"uncorrected": sr.V / "platform" / f"{b}.tsv"}
        files.update({f.stem.split(".")[1]: f for f in vdir.glob(f"{b}.*.tsv")})
        if not files["uncorrected"].exists() or len(files) == 1:
            continue
        base = sr.assemble(None, None, None, {person})
        for name, f in files.items():
            d = base.join(sr.vntrlen_calls({person: f}), on=["sample_id", "locus_id"], how="left").filter(
                pl.col("locus_id").str.contains(r"^chr[0-9]+:"))
            s = sr.gm.score(d.filter(pl.col("vntrlen").is_finite()), "vntrlen")
            rows.append(s.with_columns(dataset=pl.lit(b), variant=pl.lit(name)))
    t = pl.concat(rows, how="diagonal_relaxed")
    t.write_csv(ss.WORK / "compare" / "platform_correct_scores.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=100, tbl_width_chars=200, float_precision=2):
        print(t.pivot(on="spread", index=["dataset", "variant"], values="improvement")
              .select("dataset", "variant", "0", "1-24", "25-99", "100-299", "300-999", ">=1000", "all"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["fit", "predict", "score"])
    a = ap.parse_args()
    {"fit": fit, "predict": predict, "score": score}[a.step]()


if __name__ == "__main__":
    main()

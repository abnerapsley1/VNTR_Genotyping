"""Phase 1b part 2: the same repeat-by-repeat comparison between real platforms of the same person.

Pairs (baseline a vs other platform b; run_platform.py DATASETS):
  HG002   A0 NovaSeq PCR-free  vs  A1 NovaSeq PCR-plus, A2 HiSeq X PCR-free, A3 HiSeq X PCR-plus, D Ultima, F MGI
  HG005   C0 NovaSeq PCR-free  vs  C1, C2, C3 (as A1-A3), E Element
  HG00514 1000 Genomes NovaSeq PCR-free (the standard data)  vs  G HiSeq 2500 2x126
  and, as a "same platform, different person" reference: A0 vs C0.
For each pair and signal: spread of the log ratio, share that is counting chance, share the DNA traits explain
(learned on odd chromosomes, tested on even, and the other way round), and the phase 1b groups' typical ratios.
Repeatability across people: for the same platform change (A1/C1, A2/C2, A3/C3) the repeat-by-repeat log ratios
of HG002 and HG005 are correlated, and the share of HG005's difference that HG002's explains (a correction
learned on one person, tested on another) is measured.

    python platform_compare.py   (vntr_analysis env)
-> work/simulation/compare/platform_summary.tsv, platform_groups.tsv, platform_repeatable.tsv,
   platform_pairs.parquet
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import explain as ex  # noqa: E402
import sigs  # noqa: E402

CMP = sigs.CMP
PAIRS = {"A1": ("HG002", "A0"), "A2": ("HG002", "A0"), "A3": ("HG002", "A0"), "D": ("HG002", "A0"),
         "F": ("HG002", "A0"), "C1": ("HG005", "C0"), "C2": ("HG005", "C0"), "C3": ("HG005", "C0"),
         "E": ("HG005", "C0"), "G": ("HG00514", "std"), "C0": ("HG005 vs HG002", "A0")}
SIGNALS = ["depth20", "flank20", "inrepeat", "arr_vs_flank", "inrep_vs_flank"]


def run_signals(did: str, person: str = "HG00514") -> pl.DataFrame:
    if did == "std":
        return sigs.signals(sigs.features_file("sim", "real", person))
    return sigs.signals(sigs.features_file("platform", did))


def available(did: str) -> bool:
    try:
        sigs.features_file("platform", did)
        return True
    except FileNotFoundError:
        return False


def main() -> None:
    summ, grp, comps = [], [], {}
    ga = pl.read_parquet(CMP / "group_of_repeat.parquet")
    for b, (person, a) in PAIRS.items():
        if not available(b) or (a != "std" and not available(a)):
            print("skip", b, flush=True)
            continue
        pid = person.split()[0]
        c = sigs.compare(run_signals(a), run_signals(b))
        comps[b] = c
        t = ex.traits(pid if pid in ("HG002", "HG005", "HG00514") else "HG00514")
        for k in SIGNALS:
            g = c.filter(pl.col("signal") == k).join(t, on=["locus_id", "chrom"], how="inner").with_columns(
                yc=pl.col("y").clip(-ex.CAP, ex.CAP))
            tot = float(g["yc"].var())
            p = ex.fit_halves(g, [x for x in ex.S_COLS if x in g.columns])
            mse = float(np.mean((g["yc"].to_numpy() - p) ** 2))
            summ.append(dict(pair=f"{b} vs {a}", person=person, signal=k, n_repeats=g.height, total_spread=tot,
                             chance_share=min(1.0, float(g["noise"].mean()) / tot), traits_explain=1 - mse / tot,
                             typical_fold=float(np.exp(np.sqrt(tot))), pattern_corr=float(np.corrcoef(
                                 g["la"].to_numpy(), g["lb"].to_numpy())[0, 1])))
            if k in ("depth20", "arr_vs_flank", "inrep_vs_flank"):
                x = g.join(ga.filter(pl.col("signal") == k).drop("signal"), on="locus_id")
                grp.append(x.group_by("group").agg(n=pl.len(), ratio=pl.col("yc").median().exp(),
                                                   spread=pl.col("yc").var())
                           .with_columns(signal=pl.lit(k), pair=pl.lit(f"{b} vs {a}")))
        print(b, "done", flush=True)
    s = pl.DataFrame(summ)
    s.write_csv(CMP / "platform_summary.tsv", separator="\t", float_precision=4)
    pl.concat(grp).write_csv(CMP / "platform_groups.tsv", separator="\t", float_precision=4)
    pl.concat([c.with_columns(pair=pl.lit(b)) for b, c in comps.items()]).write_parquet(CMP / "platform_pairs.parquet")
    # repeatability across people: HG002's change vs HG005's change for the same platform switch
    rep = []
    for x2, x5 in (("A1", "C1"), ("A2", "C2"), ("A3", "C3"), ("F", "E"), ("D", "E")):
        if x2 not in comps or x5 not in comps:
            continue
        for k in SIGNALS:
            j = (comps[x2].filter(pl.col("signal") == k).select("locus_id", "chrom", y2=pl.col("y").clip(-2, 2), n2="noise")
                 .join(comps[x5].filter(pl.col("signal") == k).select("locus_id", y5=pl.col("y").clip(-2, 2), n5="noise"),
                       on="locus_id"))
            y2, y5 = j["y2"].to_numpy(), j["y5"].to_numpy()
            odd = j["chrom"].str.replace("chr", "").cast(pl.Int32).to_numpy() % 2 == 1
            bfit = np.polyfit(y2[odd], y5[odd], 1)           # learned on odd chromosomes
            pred = np.polyval(bfit, y2[~odd])                 # tested on even
            rep.append(dict(change=f"{x2}/{x5}", signal=k, corr=float(np.corrcoef(y2, y5)[0, 1]),
                            hg005_spread=float(np.var(y5)), hg005_chance_share=float(j["n5"].mean() / np.var(y5)),
                            explained_by_hg002=1 - float(np.mean((y5[~odd] - pred) ** 2) / np.var(y5[~odd])),
                            slope=float(bfit[0])))
    r = pl.DataFrame(rep)
    r.write_csv(CMP / "platform_repeatable.tsv", separator="\t", float_precision=4)
    with pl.Config(tbl_rows=200, tbl_width_chars=220, float_precision=3):
        print(s)
        print(r)


if __name__ == "__main__":
    main()

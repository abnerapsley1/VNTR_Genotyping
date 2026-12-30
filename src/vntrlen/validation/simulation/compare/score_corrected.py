"""Phase 1b: score vntrlen on the corrected simulated signals (correct.py) against the long-read truth, HG00514,
with the paper metrics (per bp spread group; estimates rounded to whole units, floored at 0; improvement =
1 - mean error / mean error of guessing the long-read panel's average).  Only repeats on autosomes are scored
(the correction tables cover autosomes); also split into odd / even chromosomes (each half's learned
corrections came from the other half).  Real reads and the unchanged simulation are scored on the same repeats.

    python score_corrected.py        (vntr_analysis env)
-> work/simulation/compare/score_corrected.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import score_sim as ss  # noqa: E402  (sets up score_robustness / group_metrics paths)

sr = ss.sr
WORK = ss.WORK
CMP = WORK / "compare"
SID = "HG00514"
VARIANTS = ["sim4", "bugfix", "learned_S", "learned_SN", "learned_SNH", "swap_real",
            "tol_0.03", "tol_0.05", "tol_0.1", "tol_0.2", "tol_0.3"]


def calls(path: Path) -> pl.DataFrame:
    return sr.vntrlen_calls({SID: path})


def main() -> None:
    files = {"real": WORK / "vntrlen" / "real" / "full" / f"{SID}.tsv"}
    files.update({v: CMP / "vntrlen" / v / "full" / f"{SID}.tsv" for v in VARIANTS})
    base = sr.assemble(None, None, None, {SID})
    rows = []
    for name, f in files.items():
        if not f.exists():
            continue
        d = base.join(calls(f), on=["sample_id", "locus_id"], how="left").with_columns(
            chrom=pl.col("locus_id").str.split(":").list.get(0))
        d = d.filter(pl.col("chrom").str.contains(r"^chr[0-9]+$")).with_columns(
            half=pl.when(pl.col("chrom").str.replace("chr", "").cast(pl.Int32) % 2 == 1).then(pl.lit("odd"))
            .otherwise(pl.lit("even")))
        for half in ("all", "odd", "even"):
            g = d if half == "all" else d.filter(pl.col("half") == half)
            s = sr.gm.score(g.filter(pl.col("vntrlen").is_finite()), "vntrlen")
            rows.append(s.with_columns(variant=pl.lit(name), chromosomes=pl.lit(half)))
    t = pl.concat(rows, how="diagonal_relaxed")
    t.write_csv(CMP / "score_corrected.tsv", separator="\t", float_precision=4)
    w = t.pivot(on="spread", index=["chromosomes", "variant"], values="improvement")
    with pl.Config(tbl_rows=60, tbl_width_chars=200, float_precision=3):
        print(w.select("chromosomes", "variant", "0", "1-24", "25-99", "100-299", "300-999", ">=1000", "all"))


if __name__ == "__main__":
    main()

"""Phase 1b shared helpers: vntrlen's per-repeat signals for one run, and the repeat-by-repeat log ratio
between two runs, with the counting-chance (Poisson) noise expected at each repeat.

Signals (all scaled by the run's own genome-wide median depth, so runs of different depth compare):
  depth20      array_depth_d20       mean depth in the repeat, MAPQ >= 20          noise count: array_reads_d20
  depth0       array_depth_d0        the same, any MAPQ                             noise count: array_reads_d0
  flank20      flank_depth_d20_w1000 mean depth in the 1 kb beside the repeat     noise count: depth x 2000 / read length
  inrepeat     irr_count             reads lying fully inside the repeat           noise count: itself
  anchored     anchored_irr_count    in-repeat reads whose mate is anchored        noise count: itself
  partial      partial_repeat_count  reads partly in the repeat                    noise count: itself
  spanning     n_spanning            pairs crossing the whole repeat               noise count: itself
The log ratio is log((b + 1 read) / (a + 1 read)) in read units, minus its median over repeats (so only the
repeat-to-repeat pattern counts, not an overall shift).  Noise = the spread of that log ratio expected from
counting chance alone (Poisson draws at the repeat's read count, chance_var), times the extra spread measured by
noise_check.py (reads come in pairs, so counts vary a little more than Poisson at high counts).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import WORK  # noqa: E402

CMP = WORK / "compare"
SIGNALS = {
    "depth20": ("array_depth_d20", "array_reads_d20"),
    "depth0": ("array_depth_d0", "array_reads_d0"),
    "flank20": ("flank_depth_d20_w1000", None),
    "inrepeat": ("irr_count", "irr_count"),
    "anchored": ("anchored_irr_count", "anchored_irr_count"),
    "partial": ("partial_repeat_count", "partial_repeat_count"),
    "spanning": ("n_spanning", "n_spanning"),
}
PLAIN = {"depth20": "depth in the repeat (MAPQ>=20)", "depth0": "depth in the repeat (any MAPQ)",
         "flank20": "depth beside the repeat (1 kb)", "inrepeat": "reads fully inside the repeat",
         "anchored": "in-repeat reads with an anchored mate", "partial": "reads partly in the repeat",
         "spanning": "pairs crossing the whole repeat",
         "arr_vs_flank": "depth in the repeat relative to depth beside it",
         "inrep_vs_flank": "reads inside the repeat relative to depth beside it"}
DERIVED = ["arr_vs_flank", "inrep_vs_flank"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def extra(n):
    """Extra spread over Poisson measured by noise_check.py (split halves of the real and simulated CRAMs):
    about 1.0 below 50 reads, 1.1-1.3 at 50-200, 1.3-1.8 above 200 (reads come in pairs)."""
    n = np.asarray(n, dtype=float)
    return np.where(n < 50, 1.0, np.where(n < 200, 1.15, 1.5))


def chance_var(na, nb, scale, pseudo_reads=1.0, draws=40, seed=1):
    """Expected spread of the log ratio from counting chance alone, per repeat: draw read counts for both runs
    from Poisson with the same underlying rate (the average of the two observed rates, at each run's depth) and
    take the variance of log((B * scale + 1) / (A + 1)); times the extra spread for pairs (extra())."""
    rng = np.random.default_rng(seed)
    na, nb = np.nan_to_num(np.asarray(na, float)), np.nan_to_num(np.asarray(nb, float))
    ma = np.maximum((na + nb * scale) / 2, 0)
    mb = ma / scale
    A = rng.poisson(ma[:, None], size=(len(ma), draws))
    B = rng.poisson(mb[:, None], size=(len(mb), draws))
    y = np.log((B * scale + pseudo_reads) / (A + pseudo_reads))
    return y.var(axis=1) * extra(ma)


def features_file(kind: str, name: str, person: str | None = None) -> Path:
    """kind 'sim': work/simulation/features/<name>/<person>...; kind 'platform': compare/platform/features/<id>/..."""
    if kind == "platform":
        fs = sorted((CMP / "platform" / "features" / name).glob("*.features.parquet"))
    else:
        fs = sorted((WORK / "features" / name).glob(f"{person}.*.features.parquet"))
    if not fs:
        raise FileNotFoundError(f"{kind} {name} {person}")
    return fs[0]


def signals(path: Path) -> pl.DataFrame:
    """One row per repeat: each signal in 'read units' (value) and as depth-scaled value, plus its noise count."""
    f = pl.read_parquet(path)
    depth = float(f["nuis_depth_median"].drop_nulls().median())
    rl = float(f["nuis_read_length_mode"].drop_nulls().median())
    f = f.filter((pl.col("extraction_ok").cast(pl.Float64).fill_null(1) > 0) & pl.col("chrom").is_in(AUTOSOMES))
    cols = [pl.col("locus_id"), pl.col("chrom")]
    for k, (v, cnt) in SIGNALS.items():
        cols.append(pl.col(v).cast(pl.Float64).alias(k))
        if cnt is None:
            cols.append((pl.col(v) * 2000 / rl).alias(f"{k}_n"))
        else:
            cols.append(pl.col(cnt).cast(pl.Float64).alias(f"{k}_n"))
    cols.append(pl.col("mapq0_frac").cast(pl.Float64).alias("mapq0"))
    return f.select(cols).with_columns(pl.lit(depth).alias("depth"), pl.lit(rl).alias("read_length"))


def compare(a: pl.DataFrame, b: pl.DataFrame, factor: dict[str, float] | None = None) -> pl.DataFrame:
    """Repeat-by-repeat log ratio b vs a for every signal; long format: locus_id, signal, y, noise, n_a, n_b."""
    factor = factor or {}
    j = a.join(b, on=["locus_id", "chrom"], suffix="_b")
    da, db = float(a["depth"][0]), float(b["depth"][0])
    out = []
    for k, (v, cnt) in SIGNALS.items():
        na, nb = j[f"{k}_n"].to_numpy(), j[f"{k}_n_b"].to_numpy()          # raw read counts (noise)
        va, vb = j[k].to_numpy(), j[f"{k}_b"].to_numpy() * (da / db)      # values at run a's depth
        if v == cnt:                                                       # plain counts: +1 read
            pa = pb = 1.0
        else:                                                              # depths: +1 read's worth of depth
            per = np.nanmedian(np.where(na > 0, va / np.maximum(na, 1e-9), np.nan))
            pa = pb = per if np.isfinite(per) else 1.0
        y = np.log((vb + pb) / (va + pa))
        ok = np.isfinite(y) & np.isfinite(na) & np.isfinite(nb)
        y = y - np.nanmedian(y[ok])
        noise = factor.get(k, 1.0) * chance_var(na, nb, da / db)
        out.append(pl.DataFrame({"locus_id": j["locus_id"], "chrom": j["chrom"], "signal": k, "y": y, "noise": noise,
                                 "n_a": na, "n_b": nb, "la": np.log(va + pa), "lb": np.log(vb + pb), "ok": ok})
                   .filter(pl.col("ok")).drop("ok"))
    c = pl.concat(out)
    # within-repeat contrasts (what vntrlen's *_norm and depth_ratio signals see): the regional level cancels
    w = c.pivot(on="signal", index=["locus_id", "chrom"], values=["y", "noise"])
    for name, num in (("arr_vs_flank", "depth20"), ("inrep_vs_flank", "inrepeat")):
        x = w.select("locus_id", "chrom", y=pl.col(f"y_{num}") - pl.col("y_flank20"),
                     noise=pl.col(f"noise_{num}") + pl.col("noise_flank20")).drop_nulls()
        x = x.with_columns(pl.col("y") - pl.col("y").median(), signal=pl.lit(name))
        la = c.filter(pl.col("signal") == num).select("locus_id", "n_a", "n_b", "la", "lb")
        fl = c.filter(pl.col("signal") == "flank20").select("locus_id", fa="la", fb="lb")
        x = x.join(la, on="locus_id").join(fl, on="locus_id").with_columns(
            la=pl.col("la") - pl.col("fa"), lb=pl.col("lb") - pl.col("fb")).drop("fa", "fb")
        c = pl.concat([c, x.select(c.columns)])
    return c


def summary(c: pl.DataFrame, label: str, min_reads: float = 0) -> pl.DataFrame:
    """Per signal: spread of the log ratio across repeats, the part expected from counting chance, and the
    correlation of the two runs' patterns."""
    rows = []
    for k, g in c.group_by("signal", maintain_order=True):
        g = g.filter((pl.col("n_a") + pl.col("n_b")) >= min_reads)
        if g.height < 100:
            continue
        y = g["y"].to_numpy()
        tot = float(np.var(y))
        noise = float(np.mean(g["noise"].to_numpy()))
        la, lb = g["la"].to_numpy(), g["lb"].to_numpy()
        rows.append(dict(comparison=label, signal=k[0], n_repeats=g.height, total_spread=tot, chance_spread=noise,
                         chance_share=min(1.0, noise / tot) if tot > 0 else float("nan"),
                         typical_fold=float(np.exp(np.sqrt(tot))),
                         pattern_corr=float(np.corrcoef(la, lb)[0, 1])))
    return pl.DataFrame(rows)

"""Fragment-proof crossing-pair count (plan doc src/vntrlen/docs/variable_decomposition_plan.md, section 10a).

Every sample's crossing-pair count is put on the training lab's fragment scale with the geometry of
section 10a step 2 (math reused from src/vntrlen/validation/fragment_features/fix_test.py):

    n_adj = n_obs * G_ref(L*) / G_sample(L*)      G_F(L) = E_F[max(0, f - L - c)] / E_F[min(f, 2 rl)],  c = 70 bp
    spanning_tlen_shift_adj = spanning_tlen_shift + M_ref(L*) - M_sample(L*)   ("+shift")

L* = the repeat's long-read panel mean allele length (cov_mean_combined_units * bp_per_unit / 2) capped at
500 bp; F_ref = pooled histogram of the 10 training people of fraghist.py (T_*); F_sample = the sample's own
histogram (fraghist_all.py for the 290 people and platform datasets A0-A3, C0-C3, E, F, G; fraghist.py for the
phase 3 copies; chosen-pairs copies = source histogram x pair-keeping weight, as fix_test.py).
Applied to n_spanning, n_spanning_norm and spanning_tlen_shift; nothing else changes.

Factor cap (added 2027-01-02 after the first design run, on design data only): where the sample has too few long
fragments the factor explodes (Google A2, HiSeq X: no fragment above 600 bp, factor 15 at 300 bp and 3e7 at
500 bp; A2 fell from 0.05 to -0.36).  So L* is also capped at the sample's own limit, the largest L at which
the factor is still <= R_MAX (beyond it the factor and shift stay at their value at that limit).  R_MAX = 4 first
(none of the 290 1000 Genomes people reaches it; largest factor 3.2); a scan of 2 / 3 / 4 on the design data with
the shipped models (A0-A3, G, interval group) chose R_MAX = 2 (A3 0.098 -> 0.130, A2 0.091 -> 0.103, A1 0.281 ->
0.275, others unchanged), which also caps ~a few training people at their longest repeats.

    enable()           : every feature table loaded through common.load_condition is adjusted (evaluation,
                         and the interval-group calibration inside retrain.build)
    adjust_table(tbl)  : the training table (212 people x repeats), vectorised
"""
from __future__ import annotations

import sys

import numpy as np
import polars as pl

import common as c

_path = list(sys.path)
sys.path.insert(0, str(c.PKG / "validation" / "fragment_features"))
import fix_test as ft  # noqa: E402  (Gtab, Mtab, median_of, C_MARGIN, L_CAP, BIN)
sys.path[:] = _path     # the imported folders have their own common.py; keep this folder's first for workers

FF = c.PKG / "validation" / "work" / "fragment_features"
GRID = np.arange(0, ft.L_CAP + 1, 5.0)
R_MAX = 2.0
_H = None
_L = None


def hists() -> dict:
    """name -> (bin centres, counts); 'REF' = pooled training reference (each of the 10 people weighted equally)."""
    global _H
    if _H is None:
        H = ft.hists()                                   # fraghist.parquet (+ REF)
        a = pl.read_parquet(FF / "fraghist_all.parquet") if (FF / "fraghist_all.parquet").exists() else None
        for (d,), g in (a.group_by("dataset") if a is not None else []):
            g = g.sort("bin_lo")
            if d not in H:
                H[d] = (g["bin_lo"].to_numpy() + ft.BIN / 2, g["n"].to_numpy().astype(float))
        _H = H
    return _H


def lstar() -> pl.DataFrame:
    """locus_id -> grid position of L* (capped panel mean allele length)."""
    global _L
    if _L is None:
        L = pl.read_parquet(c.SHIPPED / "loci.parquet", columns=["locus_id", "cov_mean_combined_units", "bp_per_unit"])
        Ls = np.minimum(np.nan_to_num((L["cov_mean_combined_units"] * L["bp_per_unit"] / 2).to_numpy(), nan=0.0),
                        ft.L_CAP)
        _L = pl.DataFrame({"locus_id": L["locus_id"], "_Lstar": Ls})
    return _L


def tables(fw, rl: float) -> tuple[np.ndarray, np.ndarray]:
    """count factor and shift change on GRID for a sample with fragment histogram fw and read length rl."""
    H = hists()
    gr, gs = ft.Gtab(*H["REF"], rl, GRID), ft.Gtab(*fw, rl, GRID)
    r = gr / np.maximum(gs, 1e-9)
    dm = ft.Mtab(*H["REF"], GRID) - ft.Mtab(*fw, GRID)
    bad = np.flatnonzero(r > R_MAX)
    if bad.size:                                       # sample's own limit: hold values from the last safe L
        k = max(0, bad[0] - 1)
        r[k:], dm[k:] = r[k], dm[k]
    return r, dm


def hist_for(name: str):
    H = hists()
    if name not in H:
        raise KeyError(f"no fragment histogram for {name}")
    return H[name]


def adjust(feat: pl.DataFrame, fw, shift: bool = True) -> pl.DataFrame:
    """One sample's feature table on the reference fragment scale."""
    if "n_spanning" not in feat.columns or feat["n_spanning"].drop_nulls().len() == 0:
        return feat                                      # single-end: no crossing pairs to adjust
    rlv = feat["nuis_read_length_mode"].drop_nulls() if "nuis_read_length_mode" in feat.columns else []
    rl = float(rlv[0]) if len(rlv) else 150.0
    r, dm = tables(fw, rl)
    L = feat.select("locus_id").join(lstar(), on="locus_id", how="left", maintain_order="left")["_Lstar"].fill_null(0.0).to_numpy()
    fac = np.interp(L, GRID, r)
    out = feat.with_columns(n_spanning_norm=pl.col("n_spanning_norm") * pl.Series(fac),
                            n_spanning=pl.col("n_spanning") * pl.Series(fac))
    if shift:
        out = out.with_columns(spanning_tlen_shift=pl.col("spanning_tlen_shift") + pl.Series(np.interp(L, GRID, dm)))
    return out


def adjust_table(tbl: pl.DataFrame, shift: bool = True, rl: float = 150.0) -> pl.DataFrame:
    """Training table (many people): each person's rows adjusted with that person's own histogram."""
    people = tbl["sample_id"].unique().sort().to_list()
    R = np.stack([tables(hist_for(p), rl)[0] for p in people])
    D = np.stack([tables(hist_for(p), rl)[1] for p in people])
    pid = tbl.select(pl.col("sample_id").replace_strict(people, list(range(len(people))), return_dtype=pl.Int32)
                     )["sample_id"].to_numpy()
    L = tbl.select("locus_id").join(lstar(), on="locus_id", how="left", maintain_order="left")["_Lstar"] \
        .fill_null(0.0).to_numpy()
    pos = L / 5.0
    i0 = np.clip(np.floor(pos).astype(int), 0, GRID.size - 1)
    i1 = np.clip(i0 + 1, 0, GRID.size - 1)
    w = pos - i0
    fac = R[pid, i0] * (1 - w) + R[pid, i1] * w
    dm = D[pid, i0] * (1 - w) + D[pid, i1] * w
    cols = [(pl.col("n_spanning_norm") * pl.Series(fac)).cast(tbl.schema["n_spanning_norm"]).alias("n_spanning_norm")]
    if "n_spanning" in tbl.columns:
        cols.append((pl.col("n_spanning") * pl.Series(fac)).cast(tbl.schema["n_spanning"]).alias("n_spanning"))
    if shift:
        cols.append((pl.col("spanning_tlen_shift") + pl.Series(dm)).cast(tbl.schema["spanning_tlen_shift"])
                    .alias("spanning_tlen_shift"))
    return tbl.with_columns(cols)


_orig_load = c.load_condition
ENABLED = False


def _load_adjusted(kind: str, sid: str, depth: str = "full"):
    r = _orig_load(kind, sid, depth)
    if r is None:
        return r
    return adjust(r[0], hist_for(sid)), r[1]


def enable(on: bool = True) -> None:
    global ENABLED
    ENABLED = on
    c.load_condition = _load_adjusted if on else _orig_load

"""Signal fixes 1r, 2, 3 and 5 of docs/tool_methods_review.md (plan doc section 10b), as plain feature-table
transforms.  Nothing here touches vntrlen itself; every function takes one sample's feature table (vntrlen's
columns) and returns a changed copy, so the same code can be applied to training people for a retrain.

Fragment geometry (section 10a step 2, fix_test.py): a pair crosses an allele of length L when its fragment
f > L + c (c = 70 bp).  Per unit of flank depth the expected count is G_F(L) = E_F[(f - L - c)+] / E_F[min(f, 2r)],
and the fragments of the crossing pairs follow the length-biased distribution  w_L(f) ∝ F(f) (f - L - c)+.

fix 1  (10a, "count+shift"):   n x G_ref(L*)/G_s(L*),  shift + M_ref(L*) - M_s(L*),   L* = panel mean allele, <= 500
fix 1r (this work):            the same with L* = the sample's own first-pass allele length
                               (est_units x bp_per_unit / 2 from the model), iterated: adjust -> re-run -> adjust ...
fix 2  (this work):            crossing pairs' lengths mapped through the sample's crossing-fragment distribution
                               to the reference's (quantile mapping at L*); see map_lengths()
fix 3  (this work):            per-sample read-loss factor at the stable repeats ("rulers"), per bin of GC x motif
                               length (x repeat length), full gap, cross-fitted by chromosome half; see ruler_fix()
fix 5  (this work):            reads-inside counts converted from the sample's read length to 150; see readlen_fix()
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = HERE.parent / "work"
SFW = WORK / "signal_fixes"
C_MARGIN, L_CAP, BIN = 70.0, 500.0, 5
GRID = np.arange(0, L_CAP + 1, 5.0)
R0 = 150.0                     # training read length


# --------------------------------------------------------------------------------------------- fragment geometry
def median_of(f, w):
    c = np.cumsum(w) / w.sum()
    return float(f[np.searchsorted(c, 0.5)])


def Gtab(f, w, rl, Ls):
    den = np.sum(w * np.minimum(f, 2 * rl)) / w.sum()
    tail = np.clip(f[None, :] - np.asarray(Ls)[:, None] - C_MARGIN, 0, None)
    return (tail * w[None, :]).sum(1) / w.sum() / den


def cross_cdf(f, w, Ls):
    """CDF (on the fragment bins f) of the fragments of pairs crossing an allele of length L, one row per L."""
    ww = w[None, :] * np.clip(f[None, :] - np.asarray(Ls)[:, None] - C_MARGIN, 0, None)
    s = ww.sum(1, keepdims=True)
    return np.cumsum(ww, 1) / np.where(s > 0, s, 1.0), s[:, 0] > 0


def _inv(cdf_row, f, q):
    """quantile function of one CDF row (monotone interpolation; flat parts collapsed)"""
    c, idx = np.unique(cdf_row, return_index=True)
    return np.interp(q, c, f[idx])


class Geometry:
    """Pre-computed tables for one sample histogram against the reference histogram, on GRID (5 bp steps)."""

    def __init__(self, fw, ref, rl):
        self.f, self.ws = fw
        self.fr, self.wr = ref
        self.rl = rl
        self.count = Gtab(*ref, rl, GRID) / np.maximum(Gtab(*fw, rl, GRID), 1e-9)
        m_s, m_r = median_of(*fw), median_of(*ref)
        self.ins_s, self.ins_r = m_s, m_r
        self.cs, self.ok_s = cross_cdf(self.f, self.ws, GRID)
        self.cr, self.ok_r = cross_cdf(self.fr, self.wr, GRID)
        self.med_s = np.array([_inv(self.cs[i], self.f, 0.5) if self.ok_s[i] else np.nan for i in range(GRID.size)])
        self.med_r = np.array([_inv(self.cr[i], self.fr, 0.5) if self.ok_r[i] else np.nan for i in range(GRID.size)])
        # shift change of fix 1 (Mtab difference): crossing middle minus library middle
        self.dshift = np.nan_to_num((self.med_r - m_r) - (self.med_s - m_s))

    def T(self, i: int, t: np.ndarray, dbar: np.ndarray) -> np.ndarray:
        """map observed crossing-pair lengths t (allele offset dbar) at grid index i to the reference library"""
        if not (self.ok_s[i] and self.ok_r[i]):
            return t
        q = np.interp(t + dbar, self.f, self.cs[i])
        return _inv(self.cr[i], self.fr, q) - dbar


def lstar_panel(feat: pl.DataFrame, loci: pl.DataFrame) -> np.ndarray:
    d = feat.select("locus_id").join(loci.select("locus_id", _Lp=pl.col("cov_mean_combined_units")
                                                 * pl.col("bp_per_unit") / 2), on="locus_id", how="left",
                                     maintain_order="left")
    return np.nan_to_num(d["_Lp"].to_numpy().astype(float), nan=0.0)


def read_length(feat: pl.DataFrame) -> float:
    v = feat["nuis_read_length_mode"].drop_nulls() if "nuis_read_length_mode" in feat.columns else []
    return float(v[0]) if len(v) else R0


def has_pairs(feat: pl.DataFrame) -> bool:
    return "n_spanning" in feat.columns and feat["n_spanning"].drop_nulls().len() > 0 and \
        float(feat["n_spanning"].fill_null(0).sum()) > 0


COUNT_CAP = 2.0   # upper limit on the count factor (chosen on the design set, 2027-01-02: narrow HiSeq X
#                   libraries have almost no fragments long enough to cross a 300-500 bp repeat, so G_ref/G_s
#                   explodes, up to 10^7 at 500 bp for A2; capping at 2 fixed A2/A3 and changed nothing else)


def count_fix(feat: pl.DataFrame, geo: Geometry, L: np.ndarray, shift: bool = True,
              cap: float | None = None) -> pl.DataFrame:
    """fix 1 / 1r: crossing-pair count (and middle-length shift) on the reference fragment scale at lengths L.
    cap: upper limit on the count factor (None = uncapped, as section 10a)."""
    Lc = np.minimum(np.maximum(L, 0.0), L_CAP)
    fac = np.interp(Lc, GRID, geo.count if cap is None else np.minimum(geo.count, cap))
    out = feat.with_columns(n_spanning_norm=pl.col("n_spanning_norm") * pl.Series(fac),
                            n_spanning=pl.col("n_spanning") * pl.Series(fac))
    if shift:
        out = out.with_columns(spanning_tlen_shift=pl.col("spanning_tlen_shift")
                               + pl.Series(np.interp(Lc, GRID, geo.dshift)))
    return out


def map_lengths(feat: pl.DataFrame, geo: Geometry, L: np.ndarray, span: np.ndarray | None = None) -> pl.DataFrame:
    """fix 2: the crossing pairs' length statistics as if the library had the reference fragment spread.

    Only per-repeat summaries are stored, not the pairs, so one monotone map per repeat is used:
        T(t) = Q_ref,L( C_s,L(t + d) ) - d,      d = median_s,L - spanning_tlen_median
    C_s,L / Q_ref,L: CDF / quantile function of the fragments that cross an allele of length L (length-biased,
    w ∝ F(f)(f - L - c)+) in the sample / reference library; d is the repeat's offset from the reference allele
    (observed length = fragment - d).  Quantile statistics map exactly under a monotone map (median, p10, p90);
    the rest approximately:
        spanning_tlen_median/p10/p90 -> T(x);  shift -> T(median) - ins_ref;  mad -> (T(med+mad) - T(med-mad))/2
        pa_bp_shift_a1/a2 -> T(m + ins_s) - ins_ref;  pa_units -> (ref span + new shift)+ / period
        spanning_len_gap x local slope of T;  bimodality, pa_mix_separation, pa_confidence unchanged (scale-free)
    Limits: one offset d per repeat (the two alleles' crossing pairs are mapped with the same map, so the
    gap between two different alleles is mapped by the average slope); L = L* (panel or first pass, <= 500 bp);
    above ~700 bp the counted pairs are mostly misplaced ones and do not follow the geometry.
    """
    Lc = np.minimum(np.maximum(L, 0.0), L_CAP)
    gi = np.clip(np.rint(Lc / 5.0).astype(int), 0, GRID.size - 1)
    med = feat["spanning_tlen_median"].cast(pl.Float64).to_numpy()
    cols = {c: feat[c].cast(pl.Float64).to_numpy().copy() for c in
            ("spanning_tlen_median", "spanning_tlen_p10", "spanning_tlen_p90", "spanning_tlen_mad",
             "spanning_tlen_shift", "spanning_len_gap", "pa_bp_shift_a1", "pa_bp_shift_a2", "pa_units_a1",
             "pa_units_a2") if c in feat.columns}
    if span is None:
        span = (feat["array_end0"] - feat["array_start0"]).cast(pl.Float64).to_numpy()
    per = feat["period"].cast(pl.Float64).to_numpy()
    ok = np.isfinite(med)
    for i in np.unique(gi[ok]):
        m = ok & (gi == i)
        if not (geo.ok_s[i] and geo.ok_r[i]):
            continue
        d = geo.med_s[i] - med[m]
        T = lambda x: geo.T(i, x, d)  # noqa: E731
        new_med = T(med[m])
        cols["spanning_tlen_median"][m] = new_med
        for q in ("spanning_tlen_p10", "spanning_tlen_p90"):
            if q in cols:
                cols[q][m] = T(cols[q][m])
        mad = cols["spanning_tlen_mad"][m]
        cols["spanning_tlen_mad"][m] = (T(med[m] + mad) - T(med[m] - mad)) / 2
        cols["spanning_tlen_shift"][m] = new_med - geo.ins_r
        if "spanning_len_gap" in cols:
            slope = (T(med[m] + 10) - T(med[m] - 10)) / 20
            cols["spanning_len_gap"][m] = cols["spanning_len_gap"][m] * slope
        for a in ("1", "2"):
            k = f"pa_bp_shift_a{a}"
            if k in cols:
                x = cols[k][m]
                fin = np.isfinite(x)
                nx = np.where(fin, T(np.nan_to_num(x) + geo.ins_s) - geo.ins_r, x)
                cols[k][m] = nx
                u = f"pa_units_a{a}"
                if u in cols:
                    cols[u][m] = np.where(fin & (per[m] > 0), np.maximum(0.0, span[m] + nx) / per[m], cols[u][m])
    return feat.with_columns([pl.Series(k, v).cast(feat.schema[k]) for k, v in cols.items()])


# ------------------------------------------------------------------------------------------------ fix 1r (loop)
def iterate_own_length(feat: pl.DataFrame, geo: Geometry, loci: pl.DataFrame, predict, n_iter: int = 3,
                       lengths: bool = False, first: np.ndarray | None = None, cap: float | None = None):
    """fix 1r.  predict(feat) -> est_units per row (NaN where no call).  Starts from the model's call on the
    table as given (the unadjusted first pass, or `first` if supplied), then: L* = est x bp_per_unit / 2 (panel
    L* where there is no call), adjust the original table with it, re-run, repeat.  lengths=True also applies
    map_lengths (fix 2) with the same L*.  Returns [(iteration, table, est, L*)] for iterations 1..n_iter."""
    bpu = feat.select("locus_id").join(loci.select("locus_id", "bp_per_unit"), on="locus_id", how="left",
                                       maintain_order="left")["bp_per_unit"].to_numpy().astype(float)
    Lp = lstar_panel(feat, loci)
    est = predict(feat) if first is None else first
    out = []
    for k in range(1, n_iter + 1):
        L = np.where(np.isfinite(est), est * bpu / 2, Lp)
        t = count_fix(feat, geo, L, shift=not lengths, cap=cap)
        if lengths:
            t = map_lengths(t, geo, L)
        est = predict(t)
        out.append((k, t, est, L))
    return out


# ------------------------------------------------------------------------------------------------- fix 5
BETA = 2 * 0.8 - 1     # vntrlen's rule: a read is "inside" when >= 80% of its 5-mers are motif 5-mers
KAPPA_PARTIAL = 0.30   # ... and "partly inside" at 30-80%


def _n_pos(L, r, kappa):
    """start positions at which a read of length r overlaps an allele of length L by >= kappa x r"""
    return np.where(L >= kappa * r, np.maximum(0.0, L + (1 - 2 * kappa) * r + 1), 0.0)


def expected_reads_inside(L, r):
    """per unit of flank depth, both alleles of length L: (reads starting per base per allele = depth/(2r))"""
    return 2 * _n_pos(L, r, 0.8) / (2 * r)


def readlen_fix(feat: pl.DataFrame, loci: pl.DataFrame, r0: float = R0) -> pl.DataFrame:
    """fix 5: reads-inside signals converted from the sample's read length r to the training length r0.

    Geometry: a read of length r counts as inside when >= 80% of it lies in the allele: max(0, L - 0.6 r + 1)
    start positions per allele (L >= 0.8 r); reads start at depth/(2r) per base per allele, so
        irr_count_norm ≈ (L - 0.6 r)+ / r          (both alleles length L)
    The allele length implied by the observed count, L_hat = r (irr_count_norm + 0.6), is converted back at r0:
        irr_count_norm' = (L_hat - 0.6 r0)+ / r0;   anchored_irr_count_norm x the same ratio;
        irr_frac, partial_repeat_frac x (expected share at r0) / (expected share at r),  with
        share inside = N(0.8)/N(0),  share partly inside = (N(0.3) - N(0.8))/N(0),  N(k) = (L + (1-2k) r + 1)+
    Where no read is inside (irr_count_norm = 0) L_hat = min(panel mean allele, 0.8 r) (only the shares use it).
    Limits: both alleles taken as the same length; the 80% rule is on 5-mers, not bases; reads in repeats
    shorter than 0.8 r are not inside at either length, so nothing can be recovered there when r > r0.
    """
    r = read_length(feat)
    if abs(r - r0) < 1.5:
        return feat
    irr = feat["irr_count_norm"].cast(pl.Float64).to_numpy()
    Lp = lstar_panel(feat, loci)
    Lh = np.where(np.isfinite(irr) & (irr > 0), r * (np.nan_to_num(irr) + BETA), np.minimum(Lp, 0.8 * r))
    new_irr = np.where(np.isfinite(irr), np.maximum(0.0, Lh - BETA * r0) / r0, irr)
    ratio = np.where(np.isfinite(irr) & (irr > 0), new_irr / np.where(irr > 0, irr, 1.0), 1.0)

    def share(Lx, rx, lo, hi=None):
        n0 = _n_pos(Lx, rx, 1e-6)
        num = _n_pos(Lx, rx, lo) - (_n_pos(Lx, rx, hi) if hi else 0.0)
        return num / np.maximum(n0, 1e-9)

    def rat(a, b):
        return np.clip(np.where(b > 1e-6, a / np.maximum(b, 1e-9), 1.0), 0.2, 5.0)

    f_in = rat(share(Lh, r0, 0.8), share(Lh, r, 0.8))
    f_part = rat(share(Lh, r0, KAPPA_PARTIAL, 0.8), share(Lh, r, KAPPA_PARTIAL, 0.8))
    return feat.with_columns(
        irr_count_norm=pl.Series(new_irr).cast(feat.schema["irr_count_norm"]),
        anchored_irr_count_norm=(pl.col("anchored_irr_count_norm") * pl.Series(ratio)),
        irr_frac=(pl.col("irr_frac") * pl.Series(np.where(np.nan_to_num(irr) > 0, f_in, 1.0))),
        partial_repeat_frac=(pl.col("partial_repeat_frac") * pl.Series(f_part)),
    )


# ------------------------------------------------------------------------------------------------- fix 3
DEPTH_SIGNALS = [f"depth_ratio_d{d}_w{w}" for d in (0, 1, 20, 60) for w in (500, 1000, 2000, 5000)] + \
    ["array_depth_d20_norm"]
IRR_SIGNALS = ["irr_count_norm", "irr_frac", "partial_repeat_frac", "anchored_irr_count_norm"]
RULER_SIGNALS = IRR_SIGNALS + DEPTH_SIGNALS
# rulers used for a signal: training median above this (below it the signal is ~0 at the ruler)
MIN_REF = {"irr_count_norm": 0.2, "irr_frac": 0.05, "partial_repeat_frac": 0.05}
SUM_RATIO = {"anchored_irr_count_norm"}      # sparse counts: ratio of sums over the bin, not median of ratios
GC_EDGES = [0.35, 0.5, 0.65]
PERIOD_EDGES = [10.5, 20.5, 50.5]
LEN_EDGES = [300, 600]
MIN_RULERS = 100
RULER_REF = SFW / "ruler_ref.parquet"


def load_ruler_ref(path: Path = RULER_REF) -> pl.DataFrame:
    return pl.read_parquet(path)


def _half(locus: pl.Expr) -> pl.Expr:
    c = locus.str.split(":").list.get(0).str.strip_prefix("chr")
    n = c.cast(pl.Int64, strict=False)
    return pl.when(n.is_not_null()).then(n % 2).otherwise(None)


def _bins(feat: pl.DataFrame, use_len: bool) -> dict[str, np.ndarray]:
    gc = np.digitize(np.nan_to_num(feat["array_gc"].cast(pl.Float64).to_numpy(), nan=0.45), GC_EDGES)
    per = np.digitize(np.nan_to_num(feat["period"].cast(pl.Float64).to_numpy(), nan=20), PERIOD_EDGES)
    ln = np.digitize((feat["array_end0"] - feat["array_start0"]).cast(pl.Float64).to_numpy(), LEN_EDGES)
    full = gc * 100 + per * 10 + (ln if use_len else 0)
    return {"full": full, "gp": gc * 100 + per * 10, "g": gc * 100, "all": np.zeros_like(gc)}


def _factor_table(x, ref, bins, use, how):
    """bin id -> factor, with fallback full -> GC x period -> GC -> overall when a bin has < MIN_RULERS rulers"""
    out = {}
    for lvl in ("all", "g", "gp", "full"):
        b = bins[lvl][use]
        xs, rs = x[use], ref[use]
        tab = {}
        for k in np.unique(b):
            m = b == k
            if m.sum() < MIN_RULERS:
                continue
            if how == "sum":
                s = rs[m].sum()
                tab[k] = xs[m].sum() / s if s > 0 else 1.0
            else:
                tab[k] = float(np.median(xs[m] / rs[m]))
        out[lvl] = tab
    return out


def _lookup(tabs, bins, idx):
    f = np.full(idx.sum() if idx.dtype == bool else len(idx), np.nan)
    for lvl in ("full", "gp", "g", "all"):
        b = bins[lvl][idx]
        t = tabs[lvl]
        v = np.array([t.get(k, np.nan) for k in b])
        f = np.where(np.isfinite(f), f, v)
    return np.where(np.isfinite(f) & (f > 0), f, 1.0)


def ruler_fix(feat: pl.DataFrame, ref: pl.DataFrame, use_len: bool = True,
              signals: list[str] | None = None) -> tuple[pl.DataFrame, dict]:
    """fix 3: divide each repeat's read-loss-sensitive signals by the sample's factor for its bin.

    Factor = median over the bin's rulers of sample / training median (ratio of sums for the sparse anchored
    count), rulers with a training median above MIN_REF only.  Bins: GC (<=.35/.5/.65/>) x motif length
    (<=10/20/50/>) [x reference repeat length (<300/300-600/>600) when use_len], falling back to coarser bins
    below MIN_RULERS rulers.  Non-ruler repeats use factors from all rulers; a ruler uses the factors of the
    other chromosome half (cross-fitting, as selfcal.correct()).  Full gap, no tolerance.
    Returns the new table and {signal: overall factor} for the log."""
    signals = [s for s in (signals or RULER_SIGNALS) if s in feat.columns]
    j = feat.select("locus_id").join(ref.select("locus_id", *[pl.col(f"{s}_med").alias(f"_r_{s}") for s in signals]
                                                + [pl.col(f"{s}_mean").alias(f"_m_{s}") for s in signals if s in SUM_RATIO]),
                                     on="locus_id", how="left", maintain_order="left")
    half = feat.select(_half(pl.col("locus_id"))).to_series().cast(pl.Float64).fill_null(-1.0).to_numpy()
    ruler = j[f"_r_{signals[0]}"].is_not_null().to_numpy()
    ok_row = (feat["extraction_ok"].cast(pl.Float64).fill_null(0).to_numpy() == 1.0)
    bins = _bins(feat, use_len)
    new, info = {}, {}
    for s in signals:
        x = feat[s].cast(pl.Float64).to_numpy()
        how = "sum" if s in SUM_RATIO else "median"
        r = j[f"_m_{s}" if how == "sum" else f"_r_{s}"].cast(pl.Float64).to_numpy()
        base = ruler & ok_row & np.isfinite(x) & np.isfinite(r)
        use = base & ((r > 0) if how == "sum" else (r > MIN_REF.get(s, 0.1)))
        fac = _lookup(_factor_table(x, r, bins, use, how), bins, np.ones(x.size, bool))
        for h in (0.0, 1.0):
            m = ruler & (half == h)
            if m.any():
                tabs = _factor_table(x, r, bins, use & (half == 1.0 - h), how)
                fac[m] = _lookup(tabs, bins, m)
        new[s] = x / fac
        info[s] = float(np.median(fac))
    return feat.with_columns([pl.Series(s, v).cast(feat.schema[s]) for s, v in new.items()]), info


def lengths_table(tbl: pl.DataFrame, hist_for, ref_hist, loci: pl.DataFrame, rl: float = R0,
                  count: bool = True) -> pl.DataFrame:
    """fix 2 (with fix 1's count when count=True) for a training table (many people, all 150-base reads):
    each person's rows with that person's own fragment histogram hist_for(sample_id); panel L*."""
    info = loci.select("locus_id", _Lp=pl.col("cov_mean_combined_units") * pl.col("bp_per_unit") / 2,
                       _span=(pl.col("end") - pl.col("start")).cast(pl.Float64))
    parts = []
    for (sid,), g in tbl.group_by("sample_id", maintain_order=True):
        j = g.select("locus_id").join(info, on="locus_id", how="left", maintain_order="left")
        L = np.nan_to_num(j["_Lp"].to_numpy().astype(float), nan=0.0)
        geo = Geometry(hist_for(sid), ref_hist, rl)
        if count:
            g = count_fix(g, geo, L, shift=False)
        parts.append(map_lengths(g, geo, L, span=j["_span"].to_numpy().astype(float)))
    return pl.concat(parts)


def ruler_fix_table(tbl: pl.DataFrame, ref: pl.DataFrame, use_len: bool = True) -> pl.DataFrame:
    """fix 3 for a training table (many people): each person's rows with that person's own factors."""
    parts = []
    for (_sid,), g in tbl.group_by("sample_id", maintain_order=True):
        parts.append(ruler_fix(g, ref, use_len)[0])
    return pl.concat(parts)

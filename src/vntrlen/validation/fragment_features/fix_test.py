"""Section 10a step 2c: first test of a fragment-proof crossing-pair count, on the SHIPPED models (no retraining).

Each sample's crossing-pair count is converted to what it would have been with the training lab's fragment
lengths, using the geometry checked in physics_check.py (margin c = 70 bp):

    n_adj = n_obs * G_ref(L*) / G_sample(L*)          G_F(L) = E_F[max(0, f - L - c)] / E_F[min(f, 2 rl)]

L* = the repeat's long-read panel average allele length (what vntrlen knows before calling), capped at L_CAP
(500 bp: above it few pairs truly cross and the geometry no longer holds, physics_check.py).  F_ref = pooled
fragment histogram of the 10 training people (fraghist.py).  Applied to n_spanning and n_spanning_norm only
(the count; step 1 showed the count carries the damage).  Variant "count+shift" also moves spanning_tlen_shift by
the geometric change in the crossing pairs' middle length.

Samples: Element standard / long insert (HG002, HG005, ~30x), Google PCR-free 30x (A0, C0) and ~25x (N2, N5),
Google PCR-plus ~25x (P2, P5), chosen-pairs 450 / 520 bp copies and their twins, and the 52 1000 Genomes test
people at full depth (histogram: the training histogram rescaled to the person's own middle fragment length).

    python fix_test.py        (vntr_analysis env)
-> src/VNTR_Benchmark/figures/fragment_fix_test.tsv  (new)
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np
import polars as pl

import analyze as a

ROOT = a.ROOT
WORK = a.HERE.parent / "work"
VARW = WORK / "variables"
C_MARGIN, L_CAP, BIN = 70.0, 500.0, 5


def hists():
    h = pl.read_parquet(WORK / "fragment_features" / "fraghist.parquet")
    out = {}
    for (d,), g in h.group_by("dataset"):
        g = g.sort("bin_lo")
        out[d] = (g["bin_lo"].to_numpy() + BIN / 2, g["n"].to_numpy().astype(float))
    ref_w = sum(v[1] / v[1].sum() for k, v in out.items() if k.startswith("T_"))
    out["REF"] = (out["N2"][0], ref_w)
    return out


def median_of(f, w):
    c = np.cumsum(w) / w.sum()
    return float(f[np.searchsorted(c, 0.5)])


def scaled_ref(H, med):
    f, w = H["REF"]
    s = med / median_of(f, w)
    return f * s, w


def Gtab(f, w, rl, Ls):
    den = np.sum(w * np.minimum(f, 2 * rl)) / w.sum()
    tail = np.clip(f[None, :] - Ls[:, None] - C_MARGIN, 0, None)
    return (tail * w[None, :]).sum(1) / w.sum() / den


def Mtab(f, w, Ls):
    """middle length of crossing fragments (weighted by f - L - c) minus the library's middle length"""
    out = []
    m0 = median_of(f, w)
    for L in Ls:
        ww = w * np.clip(f - L - C_MARGIN, 0, None)
        out.append(median_of(f, ww) - m0 if ww.sum() > 0 else 0.0)
    return np.array(out)


def adjust(feat: pl.DataFrame, fw, H, ms, shift=False) -> pl.DataFrame:
    loci = ms.loci.select("locus_id", Lp=(pl.col("cov_mean_combined_units") * pl.col("bp_per_unit") / 2))
    d = feat.select("locus_id").join(loci, on="locus_id", how="left", maintain_order="left")
    L = np.minimum(np.nan_to_num(d["Lp"].to_numpy(), nan=0.0), L_CAP)
    rl = float(feat["nuis_read_length_mode"].drop_nulls()[0])
    grid = np.arange(0, L_CAP + 1, 5.0)
    gr, gs = Gtab(*H["REF"], rl, grid), Gtab(*fw, rl, grid)
    r = np.interp(L, grid, gr / np.maximum(gs, 1e-9))
    out = feat.with_columns(n_spanning_norm=pl.col("n_spanning_norm") * pl.Series(r),
                            n_spanning=pl.col("n_spanning") * pl.Series(r))
    if shift:
        dm = np.interp(L, grid, Mtab(*H["REF"], grid) - Mtab(*fw, grid))
        out = out.with_columns(spanning_tlen_shift=pl.col("spanning_tlen_shift") + pl.Series(dm))
    return out


def full(pq) -> bool:
    """feature table covers the whole catalogue (the cache also holds small test runs)"""
    return os.path.exists(pq) and pl.scan_parquet(pq).select(pl.len()).collect().item() > 60000


def samples(H):
    fl = VARW / "fragment_length" / "phase3" / "vntrlen" / "features"
    pc = VARW / "pcr" / "phase3" / "vntrlen" / "features"
    rl = VARW / "read_length" / "phase3" / "vntrlen" / "features"
    hc = WORK / "home" / "cache" / "features"
    plan = json.loads((VARW / "fragment_length" / "phase3" / "plan.json").read_text())
    S = []
    for p, person in (("2", "HG002"), ("5", "HG005")):
        f = lambda d: d / f"{person}.shipped_GRCh38_v1.features.parquet"  # noqa: E731
        S += [(f"{person} Element standard", person, f(fl / f"ES{p}.eq"), H[f"ES{p}"]),
              (f"{person} Element long insert", person, f(fl / f"EL{p}.eq"), H[f"EL{p}"]),
              (f"{person} Google PCR-free 25x", person, f(rl / f"N{p}.orig_f49"), H[f"N{p}"]),
              (f"{person} Google PCR-plus 25x", person, f(pc / f"P{p}.orig_eq"), H[f"P{p}"])]
        fN, wN = H[f"N{p}"]
        for t in ("450", "520"):
            v = plan[f"N{p}"]["levels"][t]
            S.append((f"{person} chosen pairs {t}", person, f(fl / f"N{p}.frag{t}"),
                      (fN, wN * np.minimum(1.0, np.exp(-v["k"] * (fN - v["lref"]))))))
            S.append((f"{person} twin of {t}", person, f(fl / f"N{p}.flat{round(100 * v['share'])}"), H[f"N{p}"]))
    # Google 30x A0 / C0 (vntrlen's feature cache; identified by depth and fragment length)
    for person, key, ins in (("HG002", "A0", 379.0), ("HG005", "C0", 365.0)):
        for nf in glob.glob(str(hc / f"{person}.*.nuisance.json")):
            d = json.load(open(nf))
            if (d.get("insert_median") == ins and d.get("read_length_mode") == 151 and d["depth_median"] > 31
                    and full(nf.replace(".nuisance.json", ".features.parquet"))):
                S.append((f"{person} Google PCR-free 30x ({key})", person, nf.replace(".nuisance.json", ".features.parquet"), H[key]))
                break
    sp = pl.read_parquet(ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work" / "model" / "sample_split.parquet")
    test = set(sp.filter(pl.col("fold") == "test")["sample_id"])
    have = {}
    for nf in glob.glob(str(hc / "*.nuisance.json")):
        d = json.load(open(nf))
        s = d["sample_id"]
        pq = nf.replace(".nuisance.json", ".features.parquet")
        if s in test and d.get("read_length_mode") == 150 and full(pq):
            if s not in have or d["depth_median"] > have[s][0]:
                have[s] = (d["depth_median"], pq, d["insert_median"])
    for s, (_, pq, ins) in sorted(have.items()):
        S.append((f"1000G test {s}", s, pq, scaled_ref(H, ins)))
    return S


def main():
    H = hists()
    ms = a.store.all_sets()[0]
    rows = []
    for lab, person, path, fw in samples(H):
        feat = pl.read_parquet(path)
        for variant, ff in (("shipped", feat), ("count adjusted", adjust(feat, fw, H, ms)),
                            ("count+shift adjusted", adjust(feat, fw, H, ms, shift=True))):
            s = a.score(ff, ms, person)
            rows += [dict(sample=lab, person=person, variant=variant, **r) for r in s.iter_rows(named=True)]
        print(lab, [round(r["improvement"], 3) for r in rows[-21:] if r["spread"] == "all"], flush=True)
    pl.DataFrame(rows).write_csv(a.FIG / "fragment_fix_test.tsv", separator="\t", float_precision=4)


if __name__ == "__main__":
    main()

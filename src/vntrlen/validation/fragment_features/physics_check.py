"""Section 10a step 2b: does simple geometry predict how the crossing-pair count changes with the library?

A read pair is counted as crossing a repeat when its fragment covers the repeat plus a margin on each side.
For a library with fragment-length distribution F, the expected count per base of flank depth is

    G_F(L) = E_F[ max(0, f - L - c) ] / E_F[ min(f, 2 * read_length) ]

(L = the person's repeat length in bp; c = margin, fitted; the denominator turns fragments per base into
flank depth, vntrlen's normaliser).  Two libraries of the same person should then differ at each repeat by
G_changed(L) / G_base(L), with no per-repeat learning.  The check compares that prediction with the observed
median ratio of `n_spanning_norm`, by repeat length, for: Element long vs standard insert (real), PCR-plus vs
PCR-free (real), and the chosen-pairs copies (section 5 part A).

    python physics_check.py       (vntr_analysis env)
-> src/VNTR_Benchmark/figures/fragment_physics_check.tsv (new); prints the fitted margin
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORK = HERE.parent / "work"
VARW = WORK / "variables"
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark" / "robustness"))
import score_robustness as sr  # noqa: E402

FIG = ROOT / "src" / "VNTR_Benchmark" / "figures"
AUTO = [f"chr{i}" for i in range(1, 23)]
BANDS = [0, 60, 120, 180, 250, 350, 500, 700, 1000, 1e9]
FIT_MAX = 500          # bands above this are reported but not fitted (few true crossing pairs there)
PERSON = {"2": "HG002", "5": "HG005"}


def hists() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    h = pl.read_parquet(WORK / "fragment_features" / "fraghist.parquet")
    out = {}
    for (d,), g in h.group_by("dataset"):
        g = g.sort("bin_lo")
        out[d] = (g["bin_lo"].to_numpy() + 2.5, g["n"].to_numpy().astype(float))
    return out


def G(f, w, L, c, rl):
    """Expected crossing pairs per unit flank depth for repeat lengths L (array)."""
    den = np.sum(w * np.minimum(f, 2 * rl)) / w.sum()
    num = np.array([np.sum(w * np.clip(f - x - c, 0, None)) / w.sum() for x in np.atleast_1d(L)])
    return num / den


def comparisons(H):
    plan = json.loads((VARW / "fragment_length" / "phase3" / "plan.json").read_text())
    fl = VARW / "fragment_length" / "phase3" / "vntrlen" / "features"
    pc = VARW / "pcr" / "phase3" / "vntrlen" / "features"
    rl = VARW / "read_length" / "phase3" / "vntrlen" / "features"
    out = []
    for p in ("2", "5"):
        out.append((f"HG00{p} Element long vs standard", PERSON[p], H[f"ES{p}"], H[f"EL{p}"], fl / f"ES{p}.eq", fl / f"EL{p}.eq"))
        out.append((f"HG00{p} real PCR-plus vs PCR-free", PERSON[p], H[f"N{p}"], H[f"P{p}"], rl / f"N{p}.orig_f49", pc / f"P{p}.orig_eq"))
        f, w = H[f"N{p}"]
        for t, v in sorted(plan[f"N{p}"]["levels"].items(), key=lambda kv: int(kv[0])):
            wk = w * np.minimum(1.0, np.exp(-v["k"] * (f - v["lref"])))
            out.append((f"HG00{p} chosen pairs, middle {t}", PERSON[p], (f, w), (f, wk),
                        fl / f"N{p}.flat{round(100 * v['share'])}", fl / f"N{p}.frag{t}"))
    return out


def feat(d: Path, person: str) -> pl.DataFrame:
    return pl.read_parquet(d / f"{person}.shipped_GRCh38_v1.features.parquet",
                           columns=["locus_id", "chrom", "n_spanning_norm", "n_spanning", "nuis_read_length_mode"])


def main():
    H = hists()
    L = sr.loci().select("locus_id", "bp_per_unit")
    rows = []
    comps = comparisons(H)
    data = []
    for lab, person, hb, hc, db, dc in comps:
        tr = sr.truth({person}).join(L, on="locus_id").select("locus_id", L=pl.col("truth") * pl.col("bp_per_unit") / 2)
        b, c = feat(db, person), feat(dc, person)
        rl = float(b["nuis_read_length_mode"].drop_nulls()[0])
        d = (b.select("locus_id", "chrom", nb=pl.col("n_spanning_norm"), kb=pl.col("n_spanning"))
             .join(c.select("locus_id", nc=pl.col("n_spanning_norm"), kc=pl.col("n_spanning")), on="locus_id")
             .join(tr, on="locus_id").filter(pl.col("chrom").is_in(AUTO) & pl.col("nb").is_finite() & pl.col("nc").is_finite()))
        data.append((lab, hb, hc, rl, d))
    # fit the margin c on all comparisons: band sums of counts (robust to zeros), observed vs predicted log ratio
    def loss(c, record=False):
        s = 0.0
        for lab, hb, hc, rl, d in data:
            Ls = d["L"].to_numpy()
            for lo, hi in zip(BANDS[:-1], BANDS[1:]):
                m = (Ls >= lo) & (Ls < hi)
                if m.sum() < 50:
                    continue
                g = d.filter(pl.Series(m))
                if g["kb"].sum() < 200:
                    continue
                obs = float(g["nc"].sum() / g["nb"].sum())
                grid = np.quantile(Ls[m], [0.1, 0.3, 0.5, 0.7, 0.9])
                gb, gc = G(*hb, grid, c, rl), G(*hc, grid, c, rl)
                pred = float(np.sum(gc) / np.sum(gb)) if np.sum(gb) > 0 else np.nan
                if record:
                    rows.append(dict(comparison=lab, band=f"{lo:g}-{hi:g} bp", n_repeats=int(m.sum()),
                                     observed_ratio=obs, predicted_ratio=pred, margin_bp=c))
                if np.isfinite(pred) and pred > 0 and hi <= FIT_MAX:
                    s += np.log(obs / pred) ** 2
        return s
    cs = np.arange(-100, 401, 10)
    ls = [loss(c) for c in cs]
    cbest = int(cs[int(np.argmin(ls))])
    print("fitted margin", cbest, "loss", min(ls), "loss at 60", loss(60))
    loss(cbest, record=True)
    t = pl.DataFrame(rows)
    t.write_csv(FIG / "fragment_physics_check.tsv", separator="\t", float_precision=3)
    pl.Config.set_tbl_rows(200)
    print(t.with_columns(pl.col("observed_ratio", "predicted_ratio").round(2)))


if __name__ == "__main__":
    main()

"""Step 1 follow-up (section 10a): 'everything put back except group X' (does group X alone carry the damage?)
and pairs of groups put back together.  Same inputs and scoring as analyze.py.
-> src/VNTR_Benchmark/figures/fragment_features_swap_complement.tsv (new)"""
import itertools
import polars as pl
import analyze as a

def main():
    ms = a.store.all_sets()[0]
    cols = a.model_features(ms)
    G = {g: [c for c in cols if f(c)] for g, f in a.GROUPS.items()}
    tests = {f"all back except {g}": [c for c in cols if c not in v] for g, v in G.items()}
    main3 = ["pairs crossing the repeat", "reads inside / anchored", "depth in and beside", "sample-level (nuis_*)"]
    for x, y in itertools.combinations(main3, 2):
        tests[f"back: {x} + {y}"] = G[x] + G[y]
    tests["back: pairs + inside + depth"] = G[main3[0]] + G[main3[1]] + G[main3[2]]
    rows = []
    for lab, c, t, _ in a.pairs():
        if "chance" in lab:
            continue
        person = a.PERSON[c.split(".")[0]]
        A, B = a.feats(t), a.feats(c)
        ch = a.score(B, ms, person).filter(pl.col("spread") == "all")["improvement"].item()
        tw = a.score(A, ms, person).filter(pl.col("spread") == "all")["improvement"].item()
        for name, grp in tests.items():
            s = a.score(B.with_columns([A[x] for x in grp]), ms, person).filter(pl.col("spread") == "all")
            v = s["improvement"].item()
            rows.append(dict(comparison=lab, test=name, score=v, changed=ch, twin=tw, recovered=(v - ch) / (tw - ch)))
            print(lab, name, round(v, 3), flush=True)
    pl.DataFrame(rows).write_csv(a.FIG / "fragment_features_swap_complement.tsv", separator="\t", float_precision=4)

if __name__ == "__main__":
    main()

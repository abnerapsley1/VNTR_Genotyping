"""Paper-metric tables for VALIDATION.md, Tests 1-5, from each test's scores.tsv.

The metrics are the paper's (src/VNTR_Benchmark/group_metrics.py, decided 2026-12-21): groups by
the training people's central-90% length spread in bp, estimates rounded to whole units,
improvement over guessing the training average, per-repeat ranking r (needs >= 20 people per
repeat, so only tests with many people show it). Run the scorers first:

    python src/vntrlen/validation/score.py depth
    python src/vntrlen/validation/score_platform.py {platform,platform-gc,aligners,realign,singleend}
    python src/vntrlen/validation/run_build_test.py --rescore [--no-alleles]
    python src/vntrlen/validation/paper_tables.py          -> validation/paper_tables.md (and stdout)
"""
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
W = HERE / "work"
G = ["0", "1-24", "25-99", "100-299", "300-999", ">=1000"]
P = {"0": "0", "1-24": "1–24", "25-99": "25–99", "100-299": "100–299", "300-999": "300–999", ">=1000": "≥1,000"}
HEAD = " | ".join(P[g] for g in G)


def f(x, d=2, pct=False):
    if x is None or x != x:
        return "–"
    return f"{100 * x:.{d}f}%" if pct else f"{x:.{d}f}"


def read(test: str) -> pl.DataFrame:
    return pl.read_csv(W / test / "scores.tsv", separator="\t", infer_schema_length=None)


def by_group(t: pl.DataFrame, key: str, rows: list[tuple[str, str]], metric: str, d=2, pct=False) -> list[str]:
    out = [f"| | {HEAD} |", "|---|" + "---|" * len(G)]
    for k, label in rows:
        s = t.filter(pl.col(key) == k)
        v = {r["spread"]: r[metric] for r in s.iter_rows(named=True)}
        out.append(f"| {label} | " + " | ".join(f(v.get(g), d, pct) for g in G) + " |")
    return out


def overall(t: pl.DataFrame, key: str, rows: list[tuple[str, str]], ranking: bool, extra=()) -> list[str]:
    cols = ["Error (units)", "Error (bp)", "Improvement over average", *(["Ranking r"] if ranking else []),
            "Relative error", "Within 1 unit", "90% coverage", "Interval width", "PASS", *[e[0] for e in extra]]
    out = ["| | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    for k, label in rows:
        r = t.filter((pl.col(key) == k) & (pl.col("spread") == "all")).row(0, named=True)
        vals = [f(r["mean_abs_err"]), f(r["mean_abs_err_bp"], 1), f(r["improvement"]),
                *([f(r["repeat_r"])] if ranking else []), f(r["rel_err"], 1, True), f(r["within_1"], 0, True),
                f(r["coverage90"], 1, True), f(r["ci90_width"], 1), f(r["pass_rate"], 0, True),
                *[e[1](r) for e in extra]]
        out.append(f"| {label} | " + " | ".join(vals) + " |")
    return out


def block(title: str, lines: list[str]) -> str:
    return "\n".join([f"**Paper metrics (2026-12-21).** {title}", ""] + lines) + "\n"


def main() -> None:
    blocks = {}
    t = read("depth")
    rows = [("reference", "full (29-62x)"), ("20", "20x"), ("15", "15x"), ("10", "10x"), ("5", "5x")]
    blocks["Test 1"] = block(
        "Groups: spread of lengths among training people, bp; estimates rounded to whole units; "
        "`group_metrics.py`. Scores: `validation/work/depth/scores.tsv`.",
        overall(t, "condition", rows, True) + ["", "Improvement over guessing the average, by spread (bp):", ""]
        + by_group(t, "condition", rows, "improvement") + ["", "Ranking of people within a repeat (r), by spread:", ""]
        + by_group(t, "condition", rows, "repeat_r") + ["", "90% interval coverage, by spread:", ""]
        + by_group(t, "condition", rows, "coverage90", 0, True))

    shift = ("Shift from baseline", lambda r: f(r.get("shift_mean")))
    t = read("platform")
    rows = [(k, k) for k in ["A0", "A1", "A2", "A3", "C0", "C1", "C2", "C3", "D", "E", "F", "G", "HG00514_original"]]
    rows[-1] = ("HG00514_original", "G baseline (HG00514, 1000 Genomes)")
    blocks["Test 2"] = block(
        "One person per dataset, so no ranking r. Scores: `validation/work/platform/scores.tsv`.",
        overall(t, "dataset", rows, False, [shift]) + ["", "Improvement over guessing the average, by spread (bp):", ""]
        + by_group(t, "dataset", rows, "improvement") + ["", "90% interval coverage, by spread:", ""]
        + by_group(t, "dataset", rows, "coverage90", 0, True))

    t = read("aligners")
    rows = [(f"{p}_{a}", f"{p} {lab}") for p in ("HG00099", "HG02011") for a, lab in
            (("original", "original (BWA-MEM, ALT-aware)"), ("bwa-mem2", "bwa-mem2"),
             ("bwa-mem2-primary", "bwa-mem2, primary-only reference"), ("minimap2", "minimap2"))]
    blocks["Test 3"] = block(
        "Scores: `validation/work/aligners/scores.tsv`.",
        overall(t, "dataset", rows, False, [shift]) + ["", "Improvement over guessing the average, by spread (bp):", ""]
        + by_group(t, "dataset", rows, "improvement"))

    t = read("singleend")
    rows = [("HG00099_original", "HG00099 paired (original)"), ("HG00099_singleend", "HG00099 single-end")]
    blocks["single-end"] = block(
        "Scores: `validation/work/singleend/scores.tsv`.",
        overall(t, "dataset", rows, False, [shift]) + ["", "Improvement over guessing the average, by spread (bp):", ""]
        + by_group(t, "dataset", rows, "improvement"))

    t, tg = read("platform"), read("platform").head(0)
    tg = pl.read_csv(W / "platform" / "gc_corrected" / "scores.tsv", separator="\t", infer_schema_length=None)
    both = pl.concat([t.with_columns(dataset=pl.col("dataset") + " "),
                      tg.with_columns(dataset=pl.col("dataset") + " +GC")], how="diagonal_relaxed")
    rows = [(f"{k}{s}", f"{k}{' with --gc-correct' if s.strip() else ''}") for k in
            ["A0", "A1", "A2", "A3", "C0", "C1", "C2", "C3", "D", "E", "F", "G"] for s in (" ", " +GC")]
    blocks["Test 4"] = block(
        "Without and with `--gc-correct`. Scores: `validation/work/platform/{,gc_corrected/}scores.tsv`.",
        overall(both, "dataset", rows, False))

    parts = []
    for name, folder in (("with allele lengths", "build_test"), ("total length only", "build_test_noalleles")):
        t = read(folder)
        models = [m for m in ["shipped_catalogue", "new_repeat_model", "n212_auto", "n212_never", "n100_d1_auto",
                              "n100_d1_never", "n50_d1_auto", "n50_d1_never", "n20_d1_always", "n20_d1_never"]
                  if m in t["model"].unique().to_list()]
        rows = [(m, m.replace("_", " ")) for m in models]
        parts += [f"Truth {name} (`validation/work/{folder}/scores.tsv`; draws 2-3 in the file):", ""] + overall(
            t, "model", rows, True) + ["", "Improvement over guessing the average, by spread (bp):", ""] + by_group(
            t, "model", rows, "improvement") + [""]
    blocks["Test 5"] = block("52 test people on the 2,907 autosomal test repeats.", parts)

    t = read("realign")
    rows = [("HG00099_original", "HG00099 original"), ("HG00099_realigned", "HG00099 realigned by vntrlen")]
    blocks["realign"] = block(
        "Scores: `validation/work/realign/scores.tsv`.",
        overall(t, "dataset", rows, False, [shift]) + ["", "Improvement over guessing the average, by spread (bp):", ""]
        + by_group(t, "dataset", rows, "improvement"))

    text = "\n".join(f"<!-- {k} -->\n{v}" for k, v in blocks.items())
    (HERE / "paper_tables.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()

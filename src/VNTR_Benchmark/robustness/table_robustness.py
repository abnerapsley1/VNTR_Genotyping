"""Markdown tables of figures/robustness_by_group.tsv for VALIDATION.md: improvement over guessing the
average per spread group, for each condition and tool, on shared calls (scope common) and each tool's
own calls with its call rate (scope own).

    python table_robustness.py [section ...]
"""
import sys

import polars as pl

from score_robustness import OUT
import group_metrics as gm

PRETTY = {"0": "0", "1-24": "1–24", "25-99": "25–99", "100-299": "100–299", "300-999": "300–999",
          ">=1000": "≥1000", "all": "all"}
NAME = {"vntrlen": "vntrlen", "danbing": "danbing-tk", "gangstr": "GangSTR"}


def fmt(v):
    return "" if v is None else (f"{v:.2f}" if abs(v) < 10 else f"{v:.0f}")


def table(d: pl.DataFrame, scope: str) -> str:
    cols = gm.LABELS + ["all"]
    head = "| condition | tool | " + " | ".join(PRETTY[c] for c in cols) + (" | call rate |" if scope == "own" else " |")
    sep = "|" + "---|" * (len(cols) + 2 + (scope == "own"))
    rows = [head, sep]
    sub = d.filter(pl.col("scope") == scope)
    for cond in sub["condition"].unique(maintain_order=True):
        for t in ["vntrlen", "danbing", "gangstr"]:
            r = sub.filter((pl.col("condition") == cond) & (pl.col("tool") == t))
            if r.height == 0:
                continue
            v = dict(zip(r["spread"], r["improvement"]))
            line = f"| {cond} | {NAME[t]} | " + " | ".join(fmt(v.get(c)) for c in cols)
            if scope == "own":
                cr = r.filter(pl.col("spread") == "all")["call_rate"].item()
                line += f" | {cr:.0%}"
            rows.append(line + " |")
    return "\n".join(rows)


if __name__ == "__main__":
    d = pl.read_csv(OUT, separator="\t", infer_schema_length=None)
    for sec in sys.argv[1:] or d["section"].unique(maintain_order=True).to_list():
        s = d.filter(pl.col("section") == sec)
        print(f"### {sec}: shared calls\n\n{table(s, 'common')}\n\n### {sec}: own calls\n\n{table(s, 'own')}\n")

"""Model store: model sets per reference.

    <VNTRLEN_HOME>/models/<reference fingerprint>/<set name>/
        manifest.json    name, version, source (shipped | user), reference, build details
        loci.parquet     one row per repeat: coordinates, motifs, annotation and panel
                         features, calibration curves, performance
        stack/           cross-repeat models (see stack.py), or
        conformal.json   + manifest "stack_from": <set> for user sets that reuse a stack

A repeat's model is identified by (reference fingerprint, locus_id).  A BED repeat is
matched to a model by overlap and motif length (match()); when several sets cover it, the
most recently built user set wins unless --model-set is given.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import polars as pl

from . import paths
from .stack import Stack


class ModelSet:
    def __init__(self, d: Path):
        self.dir = Path(d)
        self.manifest = json.loads((self.dir / "manifest.json").read_text())
        self._loci = None
        self._stack = None

    name = property(lambda s: s.manifest["name"])
    source = property(lambda s: s.manifest["source"])
    reference_fp = property(lambda s: s.manifest["reference_fingerprint"])
    # shipped models predate this field and are GRCh38
    genome_build = property(lambda s: s.manifest.get("genome_build") or ("GRCh38" if s.source == "shipped" else "unknown"))

    @property
    def loci(self) -> pl.DataFrame:
        if self._loci is None:
            self._loci = pl.read_parquet(self.dir / "loci.parquet")
        return self._loci

    def stack_dir(self) -> Path:
        src = self.manifest.get("stack_from")
        return self.dir / "stack" if not src else self.dir.parent / src / "stack"

    @property
    def stack(self) -> Stack:
        if self._stack is None:
            self._stack = Stack(self.stack_dir())
        return self._stack

    def conformal(self) -> tuple[float, dict]:
        f = self.dir / "conformal.json"
        src = f if f.exists() else self.stack_dir() / "stack.json"
        c = json.loads(src.read_text())
        return c["conformal_shift"], c["conformal_shift_by_group"]


def all_sets(reference_fp: str | None = None) -> list[ModelSet]:
    out = []
    root = paths.models_dir()
    for m in sorted(root.glob("*/*/manifest.json")):
        ms = ModelSet(m.parent)
        if reference_fp is None or ms.reference_fp == reference_fp:
            out.append(ms)
    return out


MIN_RECIPROCAL_OVERLAP = 0.5      # overlap / length of the longer of the two repeats
PERIOD_TOLERANCE = 0.10           # motif lengths may differ by 10% (at least 1 bp)


def ordered_sets(reference_fp: str, model_set: str | None = None) -> list[ModelSet]:
    """Model sets for a reference in priority order: user sets (newest first), then shipped."""
    sets = all_sets(reference_fp)
    if model_set:
        sets = [s for s in sets if s.name == model_set]
        if not sets:
            raise SystemExit(f"model set '{model_set}' not found for this reference")
    return sorted(sets, key=lambda s: (s.source != "user", -datetime.fromisoformat(s.manifest["created"]).timestamp()))


def _period_ok(p_user, p_cat) -> bool:
    return p_user is None or abs(p_user - p_cat) <= max(1.0, PERIOD_TOLERANCE * p_cat)


def match(reference_fp: str, bed: pl.DataFrame, model_set: str | None = None,
          contained_ok: bool = False) -> pl.DataFrame:
    """For each BED repeat, the model that will genotype it.

    A repeat matches a catalogue repeat of a model set when they overlap by at least half
    the length of the longer one and their motif lengths agree (within 10%, or 1 bp; a BED
    without motif length matches on overlap alone).  The best-overlapping match in the
    highest-priority set wins (user sets, newest first, then shipped).  With contained_ok (used
    for coordinates converted from another build, where a repeat with fewer copies there covers
    only part of the GRCh38 repeat), a repeat lying wholly inside a catalogue repeat also matches.

    Returns one row per BED repeat: locus_id, model_set (null if none), model_locus_id,
    match ('exact', 'overlap' or 'none'), overlap (reciprocal fraction)."""
    sets = ordered_sets(reference_fp, model_set)
    user = bed.select("locus_id", "chrom", "start", "end", "period").to_dicts()
    best: dict[str, tuple] = {}
    for s in sets:
        cat = s.loci.select("locus_id", "chrom", "start", "end", "period").sort("chrom", "start")
        exact = {(c, st, en): l for l, c, st, en in cat.select("locus_id", "chrom", "start", "end").iter_rows()}
        cat_period = dict(zip(cat["locus_id"].to_list(), cat["period"].to_list()))
        by_chrom = {}
        for (chrom,), g in cat.group_by("chrom"):
            by_chrom[chrom] = (g["start"].to_numpy(), g["end"].to_numpy(), g["period"].to_numpy(),
                               g["locus_id"].to_list(), int((g["end"] - g["start"]).max()))
        for r in user:
            lid = r["locus_id"]
            if lid in best:
                continue
            hit = exact.get((r["chrom"], r["start"], r["end"]))
            if hit is not None and _period_ok(r["period"], float(cat_period[hit])):
                best[lid] = (s.name, hit, "exact", 1.0)
                continue
            c = by_chrom.get(r["chrom"])
            if c is None:
                continue
            starts, ends, periods, ids, maxlen = c
            lo = np.searchsorted(starts, r["start"] - maxlen, side="left")
            hi = np.searchsorted(starts, r["end"], side="left")
            top = None
            for j in range(lo, hi):
                ov = min(ends[j], r["end"]) - max(starts[j], r["start"])
                if ov <= 0 or not _period_ok(r["period"], float(periods[j])):
                    continue
                frac = ov / max(ends[j] - starts[j], r["end"] - r["start"])
                inside = contained_ok and ov == r["end"] - r["start"]
                if (frac >= MIN_RECIPROCAL_OVERLAP or inside) and (top is None or frac > top[1]):
                    top = (ids[j], frac)
            if top:
                best[lid] = (s.name, top[0], "overlap", float(top[1]))
    rows = [(r["locus_id"], *best.get(r["locus_id"], (None, None, "none", 0.0))) for r in user]
    return pl.DataFrame(rows, schema={"locus_id": pl.Utf8, "model_set": pl.Utf8, "model_locus_id": pl.Utf8,
                                      "match": pl.Utf8, "overlap": pl.Float64}, orient="row")


def new_set_dir(reference_fp: str, name: str) -> Path:
    d = paths.models_dir() / reference_fp / name
    if d.exists():
        raise SystemExit(f"model set '{name}' already exists ({d}); choose another --name")
    d.mkdir(parents=True)
    return d


def write_manifest(d: Path, **kw) -> None:
    kw.setdefault("created", datetime.now(timezone.utc).isoformat(timespec="seconds"))
    (d / "manifest.json").write_text(json.dumps(kw, indent=2, default=str))


QUERY_COLUMNS = ["reference_fingerprint", "model_set", "source", "created", "locus_id", "chrom", "start", "end",
                 "period", "motifs", "n_train_people", "curve_signal", "perf_n_people", "perf_mean_abs_err_units",
                 "perf_within_1_unit", "perf_pearson_r", "perf_ci90_coverage", "perf_source"]


def query(reference_fp: str | None = None, region: str | None = None) -> pl.DataFrame:
    frames = []
    for s in all_sets(reference_fp):
        l = s.loci.with_columns(reference_fingerprint=pl.lit(s.reference_fp), model_set=pl.lit(s.name),
                                source=pl.lit(s.source), created=pl.lit(s.manifest["created"]))
        frames.append(l.select([c for c in QUERY_COLUMNS if c in l.columns]))
    if not frames:
        return pl.DataFrame(schema={c: pl.Utf8 for c in QUERY_COLUMNS})
    df = pl.concat(frames, how="diagonal_relaxed")
    if region:
        chrom, _, rng = region.partition(":")
        df = df.filter(pl.col("chrom") == chrom)
        if rng:
            a, b = (int(x.replace(",", "")) for x in rng.split("-"))
            df = df.filter((pl.col("end") > a - 1) & (pl.col("start") < b))
    return df

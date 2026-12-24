"""Shared paths and helpers for the robustness retraining experiments (ideas 3 and 4,
src/vntrlen/docs/robustness_plan.md).  Nothing here writes outside
  src/VNTR_AbsoluteGenotyping/analyses/robust_retrain/   (scripts, small results)
  src/vntrlen/validation/work/robust_retrain/             (large working files, isolated VNTRLEN_HOME)

Read signals are never re-extracted: every evaluation reuses the feature tables vntrlen already
cached in the validation home (src/vntrlen/validation/work/home/cache/features), located by
vntrlen's own cache key (alignment path + repeats + thinning setting).
"""
from __future__ import annotations

import glob
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PKG = ROOT / "src" / "vntrlen"
RESEARCH = ROOT / "src" / "VNTR_AbsoluteGenotyping"
W = RESEARCH / "work"
WORK = PKG / "validation" / "work" / "robust_retrain"
WORK.mkdir(parents=True, exist_ok=True)
os.environ["VNTRLEN_HOME"] = str(WORK / "home")      # isolated model store (never the user's)
RESULTS = HERE / "results"
VAL_CACHE = PKG / "validation" / "work" / "home" / "cache" / "features"
SHIPPED = ROOT / "data" / "vntrlen_bundle" / "52ec291b8f70" / "shipped_GRCh38_v1"
REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"
CRAM_PI = ROOT / "data" / "Benchmark" / "cram_pi"
KEEP = PKG / "validation" / "work" / "platform" / "reads" / "keep"
SEED = 1
DEPTHS = ["full", "20", "15", "10", "5"]
# platform datasets -> person whose long-read truth applies (E is HG005: the selfcal harness labelled it HG002)
PLATFORM = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "C0": "HG005", "C1": "HG005",
            "C2": "HG005", "C3": "HG005", "D": "HG002", "E": "HG005", "F": "HG002", "G": "HG00514"}
DESIGN_PLATFORMS = ["A0", "A1", "A2", "A3", "G"]          # used to choose designs
HELD_PLATFORMS = ["C0", "C1", "C2", "C3", "D", "E", "F"]  # scored only once the design is fixed

sys.path.insert(0, str(PKG))
sys.path.insert(0, str(RESEARCH))
sys.path.insert(0, str(ROOT / "src" / "VNTR_Benchmark"))

import polars as pl  # noqa: E402

from vntrlen import bed as bedmod, extract  # noqa: E402


def split() -> pl.DataFrame:
    return pl.read_parquet(W / "model" / "sample_split.parquet")


def people(fold: str) -> list[str]:
    s = split()
    return sorted(s.filter(pl.col("fold") == fold)["sample_id"])


def measured_depth(sid: str) -> float:
    return json.load(open(W / "features" / f"{sid}.nuisance.json"))["depth_median"]


_TARGETS = None


def targets() -> list[dict]:
    global _TARGETS
    if _TARGETS is None:
        loci = pl.read_parquet(SHIPPED / "loci.parquet", columns=["chrom", "start", "end", "period", "motifs",
                                                                  "locus_id"])
        _TARGETS = bedmod.to_targets(loci)
    return _TARGETS


def _key(aln: Path, frac: float | None, seed: int = SEED) -> str:
    if frac is not None and frac < 1.0:
        os.environ[extract.DOWNSAMPLE_ENV] = f"{frac!r}:{seed}"
    else:
        os.environ.pop(extract.DOWNSAMPLE_ENV, None)
    try:
        return extract.cache_key(str(aln), targets())
    finally:
        os.environ.pop(extract.DOWNSAMPLE_ENV, None)


def condition_file(kind: str, sid: str, depth: str = "full") -> Path | None:
    """Cached vntrlen feature table for one person/dataset under one condition.
    kind: 'test' (52 test people), 'pi' (26 interval-group people), 'platform' (sid = dataset id)."""
    if kind == "platform":
        aln = next(p for p in (KEEP / f"{sid}.cram", KEEP / f"{sid}.bam") if p.exists())
        frac = None
    else:
        aln = (CRAM if kind == "test" else CRAM_PI) / f"{sid}.cram"
        frac = None if depth == "full" else min(1.0, float(depth) / measured_depth(sid))
    k = _key(aln, frac)
    hits = glob.glob(str(VAL_CACHE / f"*.{k}.features.parquet"))
    return Path(hits[0]) if hits else None


def load_condition(kind: str, sid: str, depth: str = "full") -> tuple[pl.DataFrame, dict] | None:
    f = condition_file(kind, sid, depth)
    if f is None:
        return None
    nuis = json.loads(Path(str(f).replace(".features.parquet", ".nuisance.json")).read_text())
    df = pl.read_parquet(f)
    name = PLATFORM[sid] if kind == "platform" else sid
    return df.with_columns(sample_id=pl.lit(name)), nuis


THIN_CACHE = WORK / "home" / "cache" / "features"


def thinned_train_file(sid: str, depth: str, seed: int = 2) -> Path | None:
    """Read signals of a training person thinned to `depth` (extract_train_thinned.py);
    depth 'shortlib': the shorter-fragment library copy."""
    if depth == "shortlib":
        f = WORK / "home" / "cache" / "features_shortlib" / f"{sid}.{_key(CRAM / f'{sid}.cram', 0.5, 3)}.features.parquet"
        return f if f.exists() else None
    frac = min(1.0, float(depth) / measured_depth(sid))
    f = THIN_CACHE / f"{sid}.{_key(CRAM / f'{sid}.cram', frac, seed)}.features.parquet"
    return f if f.exists() else None

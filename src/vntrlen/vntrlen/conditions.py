"""Sequencing conditions: does a sample look like the data the models were trained on?

Every sample's profile is measured before genotyping (vntrlen.features.nuisance: depth,
fragment size, read length, share of reads with mapping quality 0, GC coverage pattern)
the aligner is read from the BAM/CRAM header, and the sequencer model from the read names.  Each model set stores the range of
these values over its training people (conditions.json).  A sample outside that range
gets a flag on every call, and its PASS calls become LOW_CONF: the accuracy reported
for the models has not been shown to hold for it.  See VALIDATION.md for which
conditions have been tested.

A sample that is clearly not whole-genome sequencing (median depth < 1x over random
genome windows, as for exomes and targeted panels) is refused.
"""
from __future__ import annotations

import json
import re
from collections import Counter
from importlib import resources
from pathlib import Path

import numpy as np
import pysam

from .checks import InputError

FILE = "conditions.json"
KNOWN_ALIGNERS = {  # header @PG program -> name
    "bwa": "bwa-mem", "bwa-mem2": "bwa-mem", "dragen": "dragen", "minimap2": "minimap2",
    "bowtie2": "bowtie2", "novoalign": "novoalign", "isaac": "isaac", "stellar": "stellar",
    "hisat2": "hisat2", "star": "star", "pbmm2": "pbmm2", "sentieon": "sentieon",
}
MIN_WGS_DEPTH = 1.0
INSERT_TOL = 0.10          # fragment-size median may be 10% outside the training range
GC_TOL = 0.05              # GC-rich/GC-average coverage ratio may be 0.05 outside the range
MAPQ0_TOL = 1.5            # share of MAPQ-0 reads may be up to 1.5x the training range
READ_LENGTH_TOL = 2        # bp outside the range (2x151 is the same chemistry as 2x150)

# Illumina read names are <instrument>:<run>:<flowcell>:<lane>:<tile>:<x>:<y>.  The flowcell's
# last characters name its type, which is the most reliable sign of the sequencer model; the
# instrument ID's prefix is the fallback.  Reads renamed on archiving (e.g. SRR123.1) give 'unknown'.
_FLOWCELL = [(r"D[MRS]X[XY2-9]$", "novaseq_6000"), (r"CC[XY][XY2-9]$", "hiseq_x"),
             (r"BB[XY][XY2-9]$", "hiseq_3000_4000"), (r"(AC|AD|BC|AN|BD)X[XY2-9]$", "hiseq_2000_2500"),
             (r"(BG|AF)X[XY2-9]$", "nextseq_500")]
_INSTRUMENT = [(r"^LH\d", "novaseq_x"), (r"^(ST-)?E\d", "hiseq_x"), (r"^[KJ]\d", "hiseq_3000_4000"),
               (r"^(D|SN|C)\d", "hiseq_2000_2500"), (r"^(NB|NS)\d", "nextseq_500"), (r"^VH\d", "nextseq_2000"),
               (r"^M\d", "miseq"), (r"^(SNA|A)\d", "novaseq_6000")]


def gc_ratio(curve: dict | None) -> float | None:
    """Coverage of GC-rich windows (55-65% GC) relative to GC-average windows (30-40%)."""
    if not curve:
        return None
    hi = [curve[k] for k in ("0.575", "0.625") if k in curve]
    lo = [curve[k] for k in ("0.325", "0.375") if k in curve]
    return float(np.mean(hi) / np.mean(lo)) if hi and lo else None


def aligner(path: str, fasta: str | None = None) -> str:
    """Aligner named in the header (@PG), or 'unknown'."""
    try:
        with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb",
                                 reference_filename=fasta, check_sq=False) as a:
            pgs = a.header.to_dict().get("PG", [])
    except (ValueError, OSError):
        return "unknown"
    for pg in pgs:
        for field in (pg.get("PN"), pg.get("ID"), (pg.get("CL") or "").split(" ")[0].rsplit("/", 1)[-1]):
            name = (field or "").lower().split(".")[0]
            if name in KNOWN_ALIGNERS:
                return KNOWN_ALIGNERS[name]
            if name.startswith("dragen"):
                return "dragen"
    return "unknown"


def instrument_of(name: str) -> str | None:
    """Sequencer model from one Illumina read name, or None."""
    f = name.split(":")
    if len(f) < 5:
        return None
    for pat, label in _FLOWCELL:
        if re.search(pat, f[2]):
            return label
    for pat, label in _INSTRUMENT:
        if re.match(pat, f[0]):
            return label
    return None


def instrument(path: str, fasta: str | None = None, n: int = 2000) -> str:
    """Sequencer model of most of the first n primary reads, or 'unknown'."""
    counts: Counter = Counter()
    seen = 0
    try:
        with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb",
                                 reference_filename=fasta, check_sq=False) as a:
            for r in a.fetch(until_eof=True):
                if r.is_secondary or r.is_supplementary:
                    continue
                counts[instrument_of(r.query_name)] += 1
                seen += 1
                if seen >= n:
                    break
    except (ValueError, OSError):
        return "unknown"
    label, k = max(((lab, c) for lab, c in counts.items() if lab), key=lambda x: x[1], default=(None, 0))
    return label if label and k >= 0.5 * seen else "unknown"


ALT_MAPQ0_MAX = 0.5      # ALT-aware alignments: 5-11% at the check sites; not ALT-aware: 100%
ALT_MIN_READS = 100
ALT_FLAG = "near_alt_not_alt_aware"


def alt_regions() -> dict:
    """GRCh38 regions with an ALT contig (padded 1 kb) and the sites used to test ALT-awareness
    (vntrlen/data/alt_regions.json, made by scripts/make_alt_regions.py)."""
    return json.loads(resources.files("vntrlen").joinpath("data/alt_regions.json").read_text())


def alt_awareness(path: str, fasta: str | None = None, sites: list | None = None) -> dict:
    """Was this BAM/CRAM aligned ALT-aware?  Only asked when its reference has ALT contigs
    (names ending '_alt'): without ALT-awareness, reads in those regions are split between the
    chromosome and the ALT contig with mapping quality 0, and repeats there are called badly
    (VALIDATION.md, Test 2 F).  Reads 200 bp windows at fixed sites inside ALT regions and
    returns the share of primary reads with mapping quality 0; `alt_aware` is None when the
    question does not apply or there are too few reads to tell."""
    mode = "rc" if path.endswith(".cram") else "rb"
    try:
        with pysam.AlignmentFile(path, mode, reference_filename=fasta, check_sq=False) as a:
            names = list(a.references)
            if not any(n.endswith("_alt") for n in names):
                return dict(alt_aware=None, reason="no ALT contigs in the reference")
            by_canon = {n.removeprefix("chr"): n for n in names}
            n = z = 0
            for chrom, pos in (sites if sites is not None else alt_regions()["sites"]):
                c = by_canon.get(chrom.removeprefix("chr"))
                if c is None:
                    continue
                for r in a.fetch(c, pos - 1, pos + 199):
                    if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate \
                            or r.is_qcfail:
                        continue
                    n += 1
                    z += r.mapping_quality == 0
    except (ValueError, OSError) as e:
        return dict(alt_aware=None, reason=f"could not read: {e}")
    if n < ALT_MIN_READS:
        return dict(alt_aware=None, reason=f"too few reads at the check sites ({n})", n_reads=n)
    share = z / n
    return dict(alt_aware=share <= ALT_MAPQ0_MAX, mapq0_share=round(share, 3), n_reads=n)


# ---- sex chromosomes --------------------------------------------------------------------
# The models learned "both copies" from people with two copies.  A man has one X (outside the
# pseudoautosomal regions, PAR) and one Y, so his raw estimate there is about twice the length of
# that one copy (VALIDATION.md, sex chromosomes).  Copies are read from the data: the median
# flank depth (mapping quality >= 20) at chrX / chrY repeats relative to autosomal repeats.
# 290 people: one X 0.46-0.49, two X 0.76-0.96; Y present >= 0.36, absent <= 0.004.
PAR_X = [(10_000, 2_781_479), (155_701_382, 156_030_895)]      # GRCh38, 0-based half-open
X_ONE_MAX, X_TWO_MIN = 0.6, 0.7
Y_ABSENT_MAX, Y_PRESENT_MIN = 0.05, 0.15
SEX_MIN_REPEATS = 20


def _bare(chrom):
    import polars as pl
    return chrom.cast(pl.Utf8).str.strip_prefix("chr")


def in_par(df):
    """Boolean expression: the row (chrom, start, end; 0-based) overlaps an X pseudoautosomal region."""
    import polars as pl
    hit = pl.lit(False)
    for s, e in PAR_X:
        hit = hit | ((pl.col("end") > s) & (pl.col("start") < e))
    return (_bare(pl.col("chrom")) == "X") & hit


def sex_chromosomes(feat) -> dict:
    """Copies of chrX (outside PAR) and presence of chrY, from extracted features.

    x_copies: 1, 2 or None (unclear / too few repeats); y_present: True, False or None."""
    import polars as pl
    if feat.height == 0 or "flank_depth_d20_w2000" not in feat.columns:
        return dict(x_copies=None, y_present=None, x_ratio=None, y_ratio=None, n_x=0, n_y=0)
    d = feat.select(pl.col("chrom"), start=pl.col("array_start0"), end=pl.col("array_end0"),
                    dep=pl.col("flank_depth_d20_w2000").cast(pl.Float64))
    c = _bare(pl.col("chrom"))
    auto = d.filter(~c.is_in(["X", "Y", "M", "MT"]) & ~pl.col("chrom").cast(pl.Utf8).str.contains("_"))["dep"]
    x = d.filter((c == "X") & ~in_par(d))["dep"]
    y = d.filter(c == "Y")["dep"]
    a = auto.median() if auto.len() >= SEX_MIN_REPEATS else None
    out = dict(n_x=int(x.len()), n_y=int(y.len()), x_ratio=None, y_ratio=None, x_copies=None, y_present=None)
    if not a or a <= 0:
        return out
    if x.len() >= SEX_MIN_REPEATS:
        r = float(x.median()) / a
        out["x_ratio"] = round(r, 4)
        out["x_copies"] = 1 if r < X_ONE_MAX else 2 if r > X_TWO_MIN else None
    if y.len() >= SEX_MIN_REPEATS:
        r = float(y.median()) / a
        out["y_ratio"] = round(r, 4)
        out["y_present"] = True if r > Y_PRESENT_MIN else False if r < Y_ABSENT_MAX else None
    return out


def near_alt(df, regions: list | None = None):
    """For each row of df (chrom, start, end; 0-based), whether it overlaps an ALT region."""
    import polars as pl
    reg = pl.DataFrame(regions if regions is not None else alt_regions()["regions"],
                       schema=["_c", "_s", "_e"], orient="row")
    key = df.select("chrom", "start", "end").with_row_index("_i").with_columns(
        _c="chr" + pl.col("chrom").cast(pl.Utf8).str.strip_prefix("chr"))
    hit = (key.join(reg, on="_c").filter((pl.col("start") < pl.col("_e")) & (pl.col("end") > pl.col("_s")))
           ["_i"].unique())
    return pl.Series(np.isin(np.arange(df.height), hit.to_numpy()))


def profile(nuis: dict, aligner_name: str, instrument_name: str = "unknown") -> dict:
    """The values compared with the training range, for one sample."""
    return dict(depth=nuis.get("depth_median"), read_length=nuis.get("read_length_mode"),
                insert_median=nuis.get("insert_median"), mapq0_frac=nuis.get("mapq0_frac_global"),
                gc_ratio=gc_ratio(nuis.get("gc_depth_curve")), aligner=aligner_name,
                instrument=instrument_name)


def summarize(profiles: list[dict], validated_min_depth: float | None = None) -> dict:
    """Training range of a model set from its training people's profiles."""
    out: dict = {"n_people": len(profiles)}
    for k in ("depth", "read_length", "insert_median", "mapq0_frac", "gc_ratio"):
        v = np.array([p[k] for p in profiles if p.get(k) is not None], dtype=float)
        if v.size:
            out[k] = [float(v.min()), float(v.max())]
    out["aligners"] = sorted({p["aligner"] for p in profiles if p.get("aligner") not in (None, "unknown")})
    out["instruments"] = sorted({p["instrument"] for p in profiles if p.get("instrument") not in (None, "unknown")})
    # lowest depth at which accuracy has been shown to hold; until a depth test says
    # otherwise, 10% below the lowest training depth
    out["validated_min_depth"] = validated_min_depth or (round(0.9 * out["depth"][0], 1) if "depth" in out else None)
    return out


def load(model_dir: Path) -> dict | None:
    f = Path(model_dir) / FILE
    return json.loads(f.read_text()) if f.exists() else None


def check(p: dict, sample_id: str, train: dict | None) -> list[str]:
    """Flags for one sample (empty if it matches the training conditions).
    Raises InputError for data that is not whole-genome sequencing."""
    if p.get("depth") is not None and p["depth"] < MIN_WGS_DEPTH:
        raise InputError(f"{sample_id}: median depth {p['depth']:.2f}x over random genome windows; this looks "
                         "like exome or targeted sequencing. vntrlen needs whole-genome data.")
    if not train:
        return []
    flags = []
    vmin = train.get("validated_min_depth")
    if p.get("depth") is not None and vmin and p["depth"] < vmin:
        flags.append(f"depth_below_validated:{p['depth']:.0f}x")
    rl = train.get("read_length")
    if p.get("read_length") and rl and not rl[0] - READ_LENGTH_TOL <= p["read_length"] <= rl[1] + READ_LENGTH_TOL:
        flags.append(f"read_length_untested:{p['read_length']}bp")
    ins = train.get("insert_median")
    if p.get("insert_median") and ins and not (1 - INSERT_TOL) * ins[0] <= p["insert_median"] <= (1 + INSERT_TOL) * ins[1]:
        flags.append(f"fragment_size_untested:{p['insert_median']:.0f}bp")
    mq = train.get("mapq0_frac")
    if p.get("mapq0_frac") is not None and mq and not mq[0] / MAPQ0_TOL <= p["mapq0_frac"] <= mq[1] * MAPQ0_TOL:
        flags.append(f"mapping_quality_profile_untested:{p['mapq0_frac']:.3f}")
    gc = train.get("gc_ratio")
    if p.get("gc_ratio") is not None and gc and not gc[0] - GC_TOL <= p["gc_ratio"] <= gc[1] + GC_TOL:
        flags.append(f"gc_coverage_untested:{p['gc_ratio']:.2f}")
    al = train.get("aligners") or []
    if al and p.get("aligner") not in (None, "unknown") and p["aligner"] not in al:
        flags.append(f"aligner_untested:{p['aligner']}")
    ins_ok = train.get("instruments") or []
    if ins_ok and p.get("instrument") not in (None, "unknown") and p["instrument"] not in ins_ok:
        flags.append(f"instrument_untested:{p['instrument']}")
    return flags

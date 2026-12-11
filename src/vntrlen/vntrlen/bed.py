"""Repeat BED files.

Columns (tab-separated, no header; lines starting with '#' are ignored):
  1 chrom    2 start (0-based)    3 end (exclusive)
  4 motif length (bp)   optional ('.' or absent): taken from the matching catalogue repeat,
                        else inferred from the reference sequence
  5 motifs              optional: comma-separated motif sequence(s), the first treated as the
                        consensus; taken from the catalogue repeat, else inferred
  6 name                optional

Each repeat gets locus_id = "chrom:start+1-end" (1-based, inclusive), the ID used
throughout vntrlen's outputs and model store.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl

from . import contigs

SCHEMA = {"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "period": pl.Int64,
          "motifs": pl.Utf8, "name": pl.Utf8}
MAX_INFER_PERIOD = 1000


def locus_id(chrom: str, start0: int, end: int) -> str:
    return f"{chrom}:{start0 + 1}-{end}"


def _missing(v: str | None) -> bool:
    return v is None or v.strip() in ("", ".")


def read_bed(path: str | Path) -> pl.DataFrame:
    rows, ids = [], []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                raise ValueError(f"{path}:{n}: need at least 3 columns (chrom, start, end); got {len(f)}")
            chrom, s, e = f[0], int(f[1]), int(f[2])
            if e <= s:
                raise ValueError(f"{path}:{n}: end <= start")
            motifs = None
            if len(f) > 4 and not _missing(f[4]):
                ms = [m.strip().upper() for m in f[4].split(",") if m.strip()]
                if not ms or not all(set(m) <= set("ACGTN") for m in ms):
                    raise ValueError(f"{path}:{n}: column 5 must list motif sequences (A/C/G/T) or be '.'")
                motifs = ",".join(ms)
            period = None
            if len(f) > 3 and not _missing(f[3]):
                period = int(float(f[3]))
                if period < 1:
                    raise ValueError(f"{path}:{n}: motif length must be >= 1")
            elif motifs:
                period = len(motifs.split(",")[0])
            name = f[5] if len(f) > 5 and not _missing(f[5]) else None
            rows.append((chrom, s, e, period, motifs, name))
            ids.append(locus_id(chrom, s, e))   # the user's spelling ('1' or 'chr1')
    df = pl.DataFrame(rows, schema=SCHEMA, orient="row")
    # chromosomes are spelled 'chr1' internally (the models' reference); IDs keep the user's spelling
    df = df.with_columns(chrom=pl.col("chrom").map_elements(contigs.canonical, return_dtype=pl.Utf8),
                         locus_id=pl.Series(ids, dtype=pl.Utf8))
    dup = df.filter(pl.col("locus_id").is_duplicated())
    if dup.height:
        raise ValueError(f"{path}: duplicate repeats, e.g. {dup['locus_id'][0]}")
    return df


def infer_period(seq: str, max_period: int = MAX_INFER_PERIOD) -> int:
    """Motif length of a tandem repeat: the shift at which the sequence best matches itself.
    Among shifts scoring within 0.05 of the best, the smallest wins (so a 2-copy multiple
    of the motif does not beat the motif itself)."""
    a = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    top = min(max_period, a.size // 2)
    if top < 1:
        return max(1, a.size)
    score = np.array([(a[:-p] == a[p:]).mean() for p in range(1, top + 1)])
    return int(np.flatnonzero(score >= score.max() - 0.05)[0] + 1)


def consensus_motif(seq: str, period: int) -> str:
    """Majority base at each motif position over the copies in `seq` (N ignored)."""
    seq = seq.upper()
    n = len(seq) // period
    if n < 1:
        return seq or "N"
    copies = np.frombuffer(seq[:n * period].encode(), dtype=np.uint8).reshape(n, period)
    out = []
    for col in copies.T:
        vals, counts = np.unique(col[col != ord("N")], return_counts=True)
        out.append(chr(vals[counts.argmax()]) if vals.size else "N")
    return "".join(out)


def fill_motifs(bed: pl.DataFrame, fasta) -> pl.DataFrame:
    """Infer period and consensus motif from the reference where the BED gives none.
    Adds `motif_source` ('bed' or 'inferred') and `ref_n_frac` (share of N in the reference
    over the repeat: an assembly gap cannot be genotyped).  `fasta`: path or pysam.FastaFile."""
    fa = contigs.NamedFasta(fasta) if isinstance(fasta, (str, Path)) else fasta
    periods, motifs, source, nfrac = [], [], [], []
    for r in bed.iter_rows(named=True):
        try:
            seq = fa.fetch(r["chrom"], r["start"], r["end"]).upper()
        except (KeyError, ValueError):
            seq = ""
        nfrac.append(seq.count("N") / len(seq) if seq else 1.0)
        if r["motifs"]:
            periods.append(r["period"] or len(r["motifs"].split(",")[0]))
            motifs.append(r["motifs"])
            source.append("bed")
            continue
        p = r["period"] or infer_period(seq)
        periods.append(p)
        motifs.append(consensus_motif(seq, p))
        source.append("inferred")
    return bed.with_columns(period=pl.Series(periods, dtype=pl.Int64), motifs=pl.Series(motifs, dtype=pl.Utf8),
                            motif_source=pl.Series(source, dtype=pl.Utf8), ref_n_frac=pl.Series(nfrac))


def to_targets(bed: pl.DataFrame) -> list[dict]:
    """Rows in the form the signal extractor expects (motifs must be filled: fill_motifs)."""
    missing = bed.filter(pl.col("motifs").is_null())
    if missing.height:
        raise ValueError(f"{missing.height} repeats have no motif (e.g. {missing['locus_id'][0]}); run fill_motifs")
    return [dict(locus_id=r["locus_id"], chrom=r["chrom"], array_start0=r["start"],
                 array_end0=r["end"], period=r["period"], motifs=r["motifs"].split(","),
                 consensus=r["motifs"].split(",")[0])
            for r in bed.iter_rows(named=True)]

"""Convert repeat coordinates between genome builds with UCSC-format chain files.

vntrlen's models work in GRCh38.  This module converts a BED given in another build
(hg19/GRCh37, CHM13) to GRCh38 before matching, and converts results back for output.

Repeats need a different rule from ordinary liftOver.  A VNTR often has a different
number of copies in the two builds, so the chain has a gap inside the repeat and
liftOver's "enough bases must align" rule rejects it.  Here each end of the repeat is
anchored on aligned sequence instead: an end that falls in a chain gap moves to the
edge of that gap on the outside, so the converted interval covers the repeat at
whatever length it has in the other build.  Each converted repeat gets a status:

  ok         both ends anchored on one chain; length within 10% (or 1 copy) of the original
  resized    as ok, but the length differs more: the reference has a different number of
             copies here (expected for VNTRs; the call itself is unaffected)
  ambiguous  a second chain covers at least half of the repeat (duplicated region; does not occur
             with the UCSC/T2T chains, whose source sides do not overlap, but kept for other chains)
  unmapped   no chain anchors both ends within FLANK bp; the repeat is not converted
"""
from __future__ import annotations

import gzip
from bisect import bisect_right
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import polars as pl

from . import download, paths

FLANK = 1000             # an end in a chain gap may move at most this far to reach aligned sequence
RESIZE_TOLERANCE = 0.10
AMBIGUOUS_COVER = 0.5
MIN_FLANK_SUPPORT = 200  # aligned bp of the chain required in each FLANK-bp flank (VALIDATION.md, liftover check)

# build names users may give -> canonical name
BUILD_ALIASES = {"grch38": "GRCh38", "hg38": "GRCh38", "grch37": "hg19", "hg19": "hg19", "b37": "hg19",
                 "chm13": "CHM13", "t2t": "CHM13", "hs1": "CHM13", "chm13v2": "CHM13"}


def canonical_build(name: str) -> str:
    try:
        return BUILD_ALIASES[name.lower()]
    except KeyError:
        raise SystemExit(f"unknown genome build '{name}'; use one of GRCh38, hg19 (GRCh37), CHM13") from None


@dataclass
class _Chrom:
    t_start: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))
    t_end: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))
    q_start: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))
    chain: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))
    run_max_end: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))


class Chain:
    """Aligned blocks of one chain file, indexed by source (target-side, 't') chromosome."""

    def __init__(self, path: str | Path):
        self.chains: list[tuple[str, int, str]] = []          # (q_name, q_size, q_strand)
        blocks: dict[str, list[tuple[int, int, int, int]]] = {}
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:
            cur = None
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    t_name, t_start = f[2], int(f[5])
                    q_name, q_size, q_strand, q_start = f[7], int(f[8]), f[9], int(f[10])
                    cid = len(self.chains)
                    self.chains.append((q_name, q_size, q_strand))
                    cur = [t_name, t_start, q_start, cid]
                    blocks.setdefault(t_name, [])
                    continue
                size = int(f[0])
                t_name, t, q, cid = cur
                blocks[t_name].append((t, t + size, q, cid))
                if len(f) == 3:
                    cur[1] = t + size + int(f[1])
                    cur[2] = q + size + int(f[2])
        self.index: dict[str, _Chrom] = {}
        for name, b in blocks.items():
            a = np.array(sorted(b), dtype=np.int64)
            self.index[name] = _Chrom(a[:, 0], a[:, 1], a[:, 2], a[:, 3], np.maximum.accumulate(a[:, 1]))

    def _blocks(self, chrom: str, lo: int, hi: int) -> np.ndarray:
        """Indices of blocks overlapping [lo, hi)."""
        c = self.index.get(chrom)
        if c is None:
            return np.zeros(0, np.int64)
        i = int(np.searchsorted(c.t_start, hi)) - 1
        out = []
        while i >= 0 and c.run_max_end[i] > lo:
            if c.t_end[i] > lo:
                out.append(i)
            i -= 1
        return np.array(out[::-1], dtype=np.int64)

    def lift(self, chrom: str, start: int, end: int) -> tuple[str | None, int, int, str]:
        """(chrom, start, end, status) of [start, end) in the other build; 0-based, half-open."""
        self.last_support = -1
        c = self.index.get(chrom)
        if c is None or end <= start:
            return None, -1, -1, "unmapped"
        idx = self._blocks(chrom, start - FLANK, end + FLANK)
        if idx.size == 0:
            return None, -1, -1, "unmapped"
        ts, te, qs, ch = c.t_start[idx], c.t_end[idx], c.q_start[idx], c.chain[idx]
        inside = np.clip(np.minimum(te, end) - np.maximum(ts, start), 0, None)
        near = np.minimum(te, end + FLANK) - np.maximum(ts, start - FLANK)
        chains = np.unique(ch)
        cover = {int(k): int(inside[ch == k].sum()) for k in chains}
        score = {int(k): (cover[int(k)], int(near[ch == k].sum())) for k in chains}
        best = max(score, key=score.get)
        sel = ch == best
        ts, te, qs = ts[sel], te[sel], qs[sel]

        def q_at(i: int, t: int) -> int:          # position t inside block i -> chain query coordinate
            return int(qs[i] + (t - ts[i]))

        # start: inside a block, or the first aligned base after the left flank's last block
        j = bisect_right(ts.tolist(), start) - 1
        if j >= 0 and te[j] > start:
            q0 = q_at(j, start)
        elif j >= 0 and start - te[j] <= FLANK:
            q0 = q_at(j, int(te[j]) - 1) + 1
        else:
            return None, -1, -1, "unmapped"
        # end: inside a block, or the first aligned base of the right flank's next block
        k = bisect_right(ts.tolist(), end - 1) - 1
        if k >= 0 and te[k] >= end:
            q1 = q_at(k, end - 1) + 1
        elif k + 1 < ts.size and ts[k + 1] - end <= FLANK:
            q1 = q_at(k + 1, int(ts[k + 1]))
        else:
            return None, -1, -1, "unmapped"
        if q1 <= q0:
            return None, -1, -1, "unmapped"
        # aligned bases of this chain in each flank: anchors on scraps of alignment (centromeres,
        # segmental duplications) are not trusted
        left = int(np.clip(np.minimum(te, start) - np.maximum(ts, start - FLANK), 0, None).sum())
        right = int(np.clip(np.minimum(te, end + FLANK) - np.maximum(ts, end), 0, None).sum())
        self.last_support = min(left, right)
        if self.last_support < MIN_FLANK_SUPPORT:
            return None, -1, -1, "unmapped"
        q_name, q_size, strand = self.chains[best]
        if strand == "-":
            q0, q1 = q_size - q1, q_size - q0
        second = sorted(cover.values(), reverse=True)[1] if len(cover) > 1 else 0
        if second >= AMBIGUOUS_COVER * (end - start):
            status = "ambiguous"
        else:
            n0, n1 = end - start, q1 - q0
            status = "ok" if abs(n1 - n0) <= max(RESIZE_TOLERANCE * n0, 1) else "resized"
        return q_name, q0, q1, status


_CHAINS: dict[tuple[str, str], Chain] = {}


def chain_for(src: str, dst: str) -> Chain:
    """The chain file src -> dst, downloaded into VNTRLEN_HOME/liftover on first use."""
    key = (canonical_build(src), canonical_build(dst))
    if key not in _CHAINS:
        info = download.registry().get("liftover", {}).get(f"{key[0]}->{key[1]}")
        if not info:
            raise SystemExit(f"no coordinate conversion available from {key[0]} to {key[1]}")
        dest = paths.home() / "liftover" / Path(info["url"]).name
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            print(f"downloading coordinate conversion {key[0]} -> {key[1]} (one-time) ...", flush=True)
            download.fetch_parallel(info["url"], dest, n_streams=1)
        _CHAINS[key] = Chain(dest)
    return _CHAINS[key]


def _ucsc_name(chrom: str) -> str:
    return chrom if chrom.startswith("chr") else ("chrM" if chrom == "MT" else f"chr{chrom}")


def lift_table(df: pl.DataFrame, src: str, dst: str) -> pl.DataFrame:
    """df with chrom/start/end (0-based) -> the same rows plus lift_chrom/lift_start/lift_end/lift_status.
    Chromosome names without 'chr' (b37 style) are accepted."""
    if canonical_build(src) == canonical_build(dst):
        return df.with_columns(lift_chrom=pl.col("chrom"), lift_start=pl.col("start"), lift_end=pl.col("end"),
                               lift_status=pl.lit("ok"))
    ch = chain_for(src, dst)
    rows, support = [], []
    for c, s, e in df.select("chrom", "start", "end").iter_rows():
        rows.append(ch.lift(_ucsc_name(c), int(s), int(e)))
        support.append(ch.last_support)
    return df.with_columns(
        lift_chrom=pl.Series([r[0] for r in rows], dtype=pl.Utf8),
        lift_start=pl.Series([r[1] if r[0] else None for r in rows], dtype=pl.Int64),
        lift_end=pl.Series([r[2] if r[0] else None for r in rows], dtype=pl.Int64),
        lift_status=pl.Series([r[3] for r in rows], dtype=pl.Utf8),
        lift_flank_support=pl.Series(support, dtype=pl.Int64))

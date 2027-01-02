"""Idea 3, round 2: several lower-depth and shorter-fragment copies of each training person,
made in ONE pass over the person's reads.

Copies (a read pair is kept or dropped as a pair, by a hash of its read name):
  t20, t10, t5   usual library thinned to 20x / 10x / 5x
  s12            short library: pair kept with probability w(|insert|) = min(1, exp(-0.006 (|insert| - 250)))
                 (round 1's "shortlib"; median insert ~410 -> ~370 bp, depth ~13x)
  s5             s12 then thinned to 5x
  m18            second short library: w = min(1, exp(-0.008 (|insert| - 350))) (insert ~410 -> ~370 bp, but
                 depth ~20x: fewer short pairs are dropped)
  m10            m18 then thinned to 10x
So depth and library size are crossed.  Pairs without an insert size (mate unmapped / other
chromosome) are kept with the probability of a 440 bp pair, as in round 1.

Hashes.  Set 1, single filters: vntrlen's thinning hash, crc32(seed + read name), seeds thin 2, short 3,
mid 4 -- so set 1's t10 and s12 are exactly round 1's copies.  crc32 with different one-byte seeds
is NOT independent (crc is affine: two seeds' hashes differ by a fixed XOR; measured: pairs kept by
both seed-2 and seed-5 30% thinning 18% instead of 9%), so every second filter of a copy (the
thinning in s5 / m10) and every filter of seed set 2 uses blake2b keyed by the seed instead.

Which copies: every person gets 3 of the 7 kinds (rotating over the training people in name order,
so each kind gets about the same number of people), in both seed sets (set 2 = same people and kinds,
other seeds; copy names "<kind>@2", written to copies_set2/).

Every copy's signals are vntrlen's own: vntrlen.features.signals.extract_locus_signals and
estimate_sample_nuisance are called unchanged on an alignment wrapper whose fetch() returns only the
copy's reads.  The speed-up: each repeat's reads are decoded once and offered to all copies (the
wrapper remembers the last fetch).  check mode (--check SID) recomputes t10 and s12 for one of the 35
local people and compares with round 1's tables made by vntrlen.extract itself (must be identical).

Inputs: region BAMs from fetch_train_regions.py (<WORK>/reads/<sid>.bam); deleted once all
copies are written (--keep-reads to keep).  Several runners can share the queue (lock files).

    python extract_train_copies.py [--workers 14] [--wait]      # process downloaded people
    python extract_train_copies.py --check HG00096 --workers 14
-> <WORK>/home/cache/copies/<copy>/<sid>.features.parquet (+ .nuisance.json), <WORK>/copies_log.tsv
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from itertools import compress
from pathlib import Path

import common as c
import numpy as np
import polars as pl
import pysam
from vntrlen import contigs
from vntrlen.features.nuisance import estimate_sample_nuisance
from vntrlen.features.schema import FEATURE_COLUMNS, STRING_COLUMNS, empty_row, row_from_signals
from vntrlen.features.signals import extract_locus_signals

LOGDIR = c.WORK / "reads"                                   # done markers (fetch_train_regions.py)
READS = Path(os.environ.get("RR_READS", str(LOGDIR)))       # transient region BAMs
OUT = c.WORK / "home" / "cache" / "copies"
LIB = {"std": None, "short": (0.006, 250.0), "mid": (0.008, 350.0)}
# hash seeds per seed set (see module doc); set 2 repeats every copy with other seeds, for the
# repeat-retrain noise check
SEEDS = {1: dict(thin=2, short=3, mid=4), 2: dict(thin=5, short=6, mid=7)}
PER_PERSON = 3
# copy -> (library, target depth or None for the library's natural depth)
COPIES = {"t20": ("std", 20.0), "t10": ("std", 10.0), "t5": ("std", 5.0),
          "s12": ("short", None), "s5": ("short", 5.0), "m18": ("mid", None), "m10": ("mid", 10.0)}


def split_name(cp: str) -> tuple[str, int]:
    name, _, ss = cp.partition("@")
    return name, int(ss or 1)


def out_dir(root: Path, cp: str) -> Path:
    name, ss = split_name(cp)
    return (root if ss == 1 else root.with_name(f"{root.name}_set{ss}")) / name


def copies_for(sid: str) -> list[str]:
    """The 3 kinds of copy this person gets (rotation over the training people in name order), both seed sets."""
    i = c.people("train").index(sid)
    kinds = list(COPIES)
    mine = [kinds[(PER_PERSON * i + k) % len(kinds)] for k in range(PER_PERSON)]
    return mine + [f"{k}@2" for k in mine]


def _crc(seed: int):
    salt = str(seed).encode()
    return lambda name: zlib.crc32(salt + name)


def _blake(seed: int, what: str):
    key = f"rr2:{what}:{seed}".encode()
    return lambda name: int.from_bytes(hashlib.blake2b(name, digest_size=4, key=key).digest(), "little")


_HASHES = {}


def _hash(hid: tuple):
    if hid not in _HASHES:
        _HASHES[hid] = _crc(hid[1]) if hid[0] == "crc" else _blake(hid[2], hid[1])
    return _HASHES[hid]


class Keep:
    """A copy's read filter: library filter (insert-size dependent) and/or thinning.
    keep(read) for one read; mask(entry) for all reads of a remembered region at once (same
    decisions: the same hashes, and the same math.exp per insert size, cached by insert size)."""

    def __init__(self, lib: str, frac: float | None, ss: int = 1):
        self.cut = int(frac * 2 ** 32) if frac is not None and frac < 1 else None
        if LIB[lib] is None:
            self.lib = None
            self.thin = ("crc", SEEDS[1]["thin"]) if ss == 1 else ("blake", "thin", SEEDS[ss]["thin"])
        else:
            self.lam, self.tref = LIB[lib]
            self.lib = ("crc", SEEDS[1][lib]) if ss == 1 else ("blake", lib, SEEDS[ss][lib])
            self.thin = ("blake", "thin", SEEDS[ss]["thin"])     # second filter: independent of the first
            self.w0 = math.exp(-self.lam * (440.0 - self.tref))
            self._w: dict = {}

    def _wt(self, t: int) -> float:
        w = self._w.get(t)
        if w is None:
            w = self.w0 if t == 0 else min(1.0, math.exp(-self.lam * (t - self.tref)))
            self._w[t] = w
        return w

    def __call__(self, r) -> bool:
        name = r.query_name.encode()
        if self.lib is not None and _hash(self.lib)(name) >= self._wt(abs(r.template_length)) * 2 ** 32:
            return False
        return self.cut is None or _hash(self.thin)(name) < self.cut

    def mask(self, e: dict) -> np.ndarray:
        n = len(e["reads"])
        m = np.ones(n, bool)
        if self.lib is not None:
            w = np.fromiter((self._wt(t) for t in e["tl"]), float, n)
            m &= ~(_hashes(e, self.lib) >= w * 2 ** 32)
        if self.cut is not None:
            m &= _hashes(e, self.thin) < self.cut
        return m


def _entry(reads: list) -> dict:
    return {"reads": reads, "names": [r.query_name.encode() for r in reads],
            "tl": [abs(r.template_length) for r in reads], "h": {}}


def _hashes(e: dict, hid: tuple) -> np.ndarray:
    h = e["h"].get(hid)
    if h is None:
        f = _hash(hid)
        h = e["h"][hid] = np.fromiter((f(x) for x in e["names"]), np.int64, len(e["names"]))
    return h


def make_keep(lib: str, frac: float | None, ss: int = 1) -> Keep:
    return Keep(lib, frac, ss)


class Filtered:
    """AlignmentFile stand-in: fetch() yields only reads passing `keep`.  With a shared `memo`, the
    reads of the last fetched region are decoded once and reused by every copy (with their hashes)."""

    def __init__(self, aln, keep, memo: dict | None = None, keep_all: bool = False):
        self._aln, self.keep, self._memo, self._all = aln, keep, memo, keep_all

    def fetch(self, *a, **kw):
        if self._memo is None:
            keep = self.keep
            return (r for r in self._aln.fetch(*a, **kw) if keep(r))
        k = (a, tuple(sorted(kw.items())))
        if self._all:              # remember every region (the sample profile's ~3000 windows)
            if k not in self._memo:
                self._memo[k] = _entry(list(self._aln.fetch(*a, **kw)))
            e = self._memo[k]
        else:
            if self._memo.get("k") != k:
                self._memo["k"], self._memo["e"] = k, _entry(list(self._aln.fetch(*a, **kw)))
            e = self._memo["e"]
        return iter(list(compress(e["reads"], self.keep.mask(e))))

    def __getattr__(self, name):
        return getattr(self._aln, name)


_RAW = _NAMES = _FASTA = None
_SPEC: dict = {}


def _winit(path, fasta, spec):
    global _RAW, _NAMES, _FASTA, _SPEC
    _RAW = pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb", reference_filename=str(fasta))
    _NAMES = contigs.ContigNames(_RAW.references)
    _FASTA = contigs.NamedFasta(fasta)
    _SPEC = spec      # copy -> (lib, frac, nuis, seed set)


def _work(chunk):
    memo: dict = {}
    wrapped = {cp: (Filtered(_RAW, make_keep(lib, frac, ss), memo), nuis) for cp, (lib, frac, nuis, ss) in _SPEC.items()}
    rows = {cp: [] for cp in _SPEC}
    for lc in chunk:
        ch = _NAMES.get(lc["chrom"])
        for cp, (aln, nuis) in wrapped.items():
            if ch is None:
                rows[cp].append(empty_row(nuis["sample_id"], lc["locus_id"], f"contig_absent:{lc['chrom']}"))
                continue
            try:
                sig = extract_locus_signals(aln, dict(lc, chrom=ch), nuis, fasta=_FASTA)
            except Exception as exc:  # noqa: BLE001 - as vntrlen.extract
                sig = empty_row(nuis["sample_id"], lc["locus_id"], f"error:{type(exc).__name__}"[:120])
            rows[cp].append(row_from_signals(sig))
    return rows


def _nuis(raw, sid, lib, frac, memo, ss=1):
    n = estimate_sample_nuisance(Filtered(raw, make_keep(lib, frac, ss), memo, keep_all=True), sid,
                                 fasta=contigs.NamedFasta(str(c.REF)))
    n["sample_id"] = sid
    return n


def extract_copies(sid: str, aln_path: str, copies: list[str], workers: int, out: Path) -> dict:
    t0 = time.time()
    full = c.measured_depth(sid)      # the person's full depth (research extraction of the whole CRAM)
    raw = pysam.AlignmentFile(aln_path, "rc" if aln_path.endswith(".cram") else "rb", reference_filename=str(c.REF))
    spec, natural, memo = {}, {}, {}
    # natural-depth libraries first: their measured depth sets the thinning share of their thinned copies
    for cp in copies:
        name, ss = split_name(cp)
        lib = COPIES[name][0]
        if lib != "std" and (lib, ss) not in natural:
            natural[(lib, ss)] = _nuis(raw, sid, lib, None, memo, ss)
    for cp in copies:
        name, ss = split_name(cp)
        lib, depth = COPIES[name]
        if depth is None:
            spec[cp] = (lib, None, natural[(lib, ss)], ss)
            continue
        base = full if lib == "std" else natural[(lib, ss)]["depth_median"]
        frac = min(1.0, depth / base)
        spec[cp] = (lib, frac, _nuis(raw, sid, lib, frac, memo, ss), ss)
    raw.close()
    del memo
    tg = c.targets()
    k = max(1, math.ceil(len(tg) / (workers * 8)))
    chunks = [tg[i:i + k] for i in range(0, len(tg), k)]
    rows = {cp: [] for cp in copies}
    with ProcessPoolExecutor(workers, initializer=_winit, initargs=(aln_path, str(c.REF), spec)) as ex:
        for part in ex.map(_work, chunks):
            for cp in copies:
                rows[cp].extend(part[cp])
    info = {}
    for cp in copies:
        lib, frac, nuis, ss = spec[cp]
        df = pl.DataFrame(rows[cp], schema={col: (pl.Utf8 if col in STRING_COLUMNS else pl.Float64)
                                            for col in FEATURE_COLUMNS}, strict=False)
        for name, v in nuis.items():
            if name not in ("sample_id", "gc_depth_curve", "insert_hist"):
                df = df.with_columns(pl.lit(v, dtype=pl.Float64).alias(f"nuis_{name}"))
        df = df.with_columns(sample_id=pl.lit(sid), single_end=pl.lit(False))
        d = out_dir(out, cp)
        d.mkdir(parents=True, exist_ok=True)
        df.write_parquet(d / f"{sid}.features.parquet.part")
        (d / f"{sid}.features.parquet.part").rename(d / f"{sid}.features.parquet")
        (d / f"{sid}.nuisance.json").write_text(json.dumps(dict(nuis, copy_library=lib, copy_thin_share=frac, copy_seeds=SEEDS[ss]),
                                                           indent=1, default=str))
        info[cp] = (frac, nuis["depth_median"], nuis.get("insert_median"))
    info["seconds"] = time.time() - t0
    return info


def check(sid: str, workers: int) -> None:
    """t10 and s12 for a local person vs round 1's tables from vntrlen.extract (must be identical)."""
    out = c.WORK / "check_copies"
    info = extract_copies(sid, str(c.CRAM / f"{sid}.cram"), ["t10", "s12"], workers, out)
    print(info, flush=True)
    ref = {"t10": c.thinned_train_file(sid, "10"), "s12": c.thinned_train_file(sid, "shortlib")}
    for cp, f in ref.items():
        a = pl.read_parquet(f).sort("locus_id")
        b = pl.read_parquet(out_dir(out, cp) / f"{sid}.features.parquet").sort("locus_id").select(a.columns)
        bad = [col for col in a.columns if not a[col].equals(b[col], check_names=False)]
        print(cp, f.name, a.shape, b.shape, "differing columns:", bad, flush=True)
        if bad:
            for col in bad[:5]:
                x, y = a[col], b[col]
                print("  ", col, (x != y).sum(), x.head(3).to_list(), y.head(3).to_list())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--copies", nargs="+", help="default: copies_for(person)")
    ap.add_argument("--check")
    ap.add_argument("--wait", action="store_true", help="keep polling for new downloads until fetching is done")
    ap.add_argument("--keep-reads", action="store_true")
    a = ap.parse_args()
    if a.check:
        check(a.check, a.workers)
        return
    lockdir = c.WORK / "copies_locks"
    lockdir.mkdir(parents=True, exist_ok=True)
    log = c.WORK / "copies_log.tsv"
    if not log.exists():
        log.write_text("sample_id\tseconds\tstatus\tinfo\n")
    while True:
        ready = sorted(p.name.split(".")[0] for p in READS.glob("*.bam.bai"))
        todo = [s for s in ready if not (lockdir / s).exists()]
        if not todo:
            fetching = any((READS / "tmp").glob("*")) if (READS / "tmp").exists() else False
            finished = all((LOGDIR / m).exists() for m in ("fetch_finished", "fetch_finished_local"))
            if a.wait and (fetching or not finished) and not (LOGDIR / "stop_extract").exists():
                time.sleep(60)
                continue
            break
        sid = todo[0]
        try:
            os.close(os.open(lockdir / sid, os.O_CREAT | os.O_EXCL))
        except FileExistsError:
            continue
        t0, status, info = time.time(), "ok", {}
        try:
            info = extract_copies(sid, str(READS / f"{sid}.bam"), a.copies or copies_for(sid), a.workers, OUT)
            (LOGDIR / "done" / sid).touch()
            if not a.keep_reads:
                for suf in (".bam", ".bam.bai"):
                    (READS / f"{sid}{suf}").unlink(missing_ok=True)
        except Exception as exc:  # noqa: BLE001
            status = f"error:{type(exc).__name__}:{exc}"[:200]
        with open(log, "a") as fh:
            fh.write(f"{sid}\t{time.time() - t0:.0f}\t{status}\t{json.dumps(info, default=str)}\n")
        print(f"{time.strftime('%F %T')} {sid} {status} {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()

"""Plan 10b-4 step 3: in-repeat-read columns for several read filters of one alignment in ONE pass over the repeat
reads (full depth and vntrlen's thinned copies), for the shipped rule ("kmer", a check: must equal vntrlen's saved
signals for the same filter) and the kcov rule at several cut-offs (all share the 0.30 partial cut-off, so their
motif-composition features are the same).

Filters: name=frac:seed (frac 1 = every read); thinning is vntrlen's own rule (extract._Downsampled:
crc32(str(seed) + read name) < frac * 2^32), so a filter equals vntrlen run with VNTRLEN_DOWNSAMPLE=frac:seed.

    python count_multi.py <alignment> <out_dir> <prefix> full=1:1 t10=0.33:1 ... [--workers 8]
-> <out_dir>/<prefix>.<name>.parquet  (columns as count_irr.py, tags kmer and kcovq80/85/90/95)
"""
from __future__ import annotations

import argparse
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import count_irr as ci  # noqa: E402
from count_irr import _MotifMatch, _mc, _mc_out  # noqa: E402

ir = ci.ir
TAGS = {"kmer": ("kmer", 0.80, 0.30), "kcovq80": ("kcovq", 0.80, 0.30), "kcovq85": ("kcovq", 0.85, 0.30),
        "kcovq90": ("kcovq", 0.90, 0.30), "kcovq95": ("kcovq", 0.95, 0.30)}
MC_TAGS = ["kmer", "kcovq85"]            # every kcovq tag has the same motif-composition gate (score >= 0.30)
_ALN = _NAMES = None
_FILTERS: list = []


def _init(path: str, filters):
    global _ALN, _NAMES, _FILTERS
    import os
    os.environ.pop(ci.extract.DOWNSAMPLE_ENV, None)
    _ALN = ci.extract._open(path, str(ci.REF))
    _NAMES = ci.contigs.ContigNames(_ALN.references)
    _FILTERS = [(nm, None if fr >= 1 else int(fr * 2 ** 32), str(sd).encode()) for nm, fr, sd in filters]


def _new_row(lid):
    row = {"locus_id": lid, "n_arr": 0, "ok": True}
    for t in TAGS:
        row[f"irr_{t}"] = row[f"part_{t}"] = row[f"anch_{t}"] = 0
    return row


def _work(chunk):
    out = {nm: [] for nm, _, _ in _FILTERS}
    for lc in chunk:
        rows = {nm: _new_row(lc["locus_id"]) for nm, _, _ in _FILTERS}
        for nm in rows:
            out[nm].append(rows[nm])
        c = _NAMES.get(lc["chrom"])
        motifs = [m for m in (lc.get("motifs") or []) if m]
        consensus = lc.get("consensus") or (motifs[0] if motifs else "")
        if c is None or not (motifs or consensus):
            for r_ in rows.values():
                r_["ok"] = False
            continue
        a0, a1, period = int(lc["array_start0"]), int(lc["array_end0"]), int(lc["period"] or 0)
        kmers = ci.build_motif_kmers(motifs or [consensus], ci.K)
        mc = {nm: {t: {"used": 0, "idx": [], "mis": []} for t in MC_TAGS} for nm in rows}
        mm = _MotifMatch(motifs, period) if period and motifs else None
        for r in _ALN.fetch(c, max(0, a0 - 1), a1 + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            rs, re = r.reference_start, r.reference_end
            if re is None or not (rs < a1 and re > a0):
                continue
            qn = r.query_name.encode()
            keep = [nm for nm, cut, salt in _FILTERS if cut is None or zlib.crc32(salt + qn) < cut]
            if not keep:
                continue
            seq = r.query_sequence or ""
            L = len(seq)
            hit, n, unc = ir.kmer_hits_and_cover(seq, kmers, ci.K)
            s = {"kmer": hit / n if n else 0.0,
                 "kcovq": ir.kcov_score(seq, r.query_qualities, kmers, ci.K, unc=unc) if L else 0.0}
            anch = r.is_paired and (r.mate_is_unmapped or r.next_reference_id != r.reference_id)
            mcres = None
            for nm in keep:
                row = rows[nm]
                row["n_arr"] += 1
                for t, (sn, cut, pc) in TAGS.items():
                    v = s[sn]
                    if v >= cut:
                        row[f"irr_{t}"] += 1
                        if anch:
                            row[f"anch_{t}"] += 1
                    elif v >= pc:
                        row[f"part_{t}"] += 1
                    if t in MC_TAGS and v >= pc and period and L >= period and motifs:
                        if mcres is None:
                            mcres = mm.read(seq)
                        _mc(mc[nm][t], mcres)
        for nm in rows:
            for t in MC_TAGS:
                _mc_out(rows[nm], t, mc[nm][t], motifs, consensus)
    return out


def run(path: str, out_dir: Path, prefix: str, filters: list[tuple[str, float, int]], workers: int) -> None:
    tg = ci.targets()
    n = workers * 40
    chunks = [tg[i::n] for i in range(n)]
    t0 = time.time()
    rows = {nm: [] for nm, _, _ in filters}
    with ProcessPoolExecutor(workers, initializer=_init, initargs=(path, filters)) as ex:
        for part in ex.map(_work, chunks):
            for nm, rr in part.items():
                rows[nm].extend(rr)
    out_dir.mkdir(parents=True, exist_ok=True)
    for nm, rr in rows.items():
        pl.DataFrame(rr, infer_schema_length=None).write_parquet(out_dir / f"{prefix}.{nm}.parquet")
    print(f"{path}: {len(filters)} filters in {time.time() - t0:.0f}s", flush=True)


def parse_filters(xs: list[str]) -> list[tuple[str, float, int]]:
    out = []
    for x in xs:
        nm, _, v = x.partition("=")
        fr, _, sd = v.partition(":")
        out.append((nm, float(fr), int(sd or 1)))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("alignment")
    ap.add_argument("out_dir")
    ap.add_argument("prefix")
    ap.add_argument("filters", nargs="+")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    run(a.alignment, Path(a.out_dir), a.prefix, parse_filters(a.filters), a.workers)


if __name__ == "__main__":
    main()

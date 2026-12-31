"""Phase 3, section 4 (read length) on deep data: the copies listed in the plan's section 4 "Phase 3 run".

    python phase3_read_length.py align    N2 N5 [--threads 12]     (vntrlen env on PATH)
    python phase3_read_length.py genotype N2 N5 [--workers 4]      (waits for each alignment, then runs vntrlen)
-> work/variables/read_length/phase3/vntrlen/<src>.<tag>.tsv
"""
from __future__ import annotations

import argparse
import time

import phase3 as p3

READ = 151                                   # NovaSeq reads (N2, N5)
F0 = 0.49
LEVELS = [126, 100, 75]
W2_F0 = 0.55                                 # W2: 2x250


def copies(src: str) -> list[tuple[str, str, float, int]]:
    """(tag, alignment name, share of pairs, seed) for one source."""
    if src == "W2":
        return [("orig_f55", "orig", W2_F0, 1), ("rl250_f55", "rl250", W2_F0, 1),
                ("rl250_f55_s2", "rl250", W2_F0, 2), ("rl150_eq", "rl150", round(W2_F0 * 250 / 150, 4), 1)]
    c = [("orig_f49", "orig", F0, 1), ("rl150_f49", "rl150", F0, 1), ("rl150_f49_s2", "rl150", F0, 2)]
    c += [(f"rl{L}_eq", f"rl{L}", round(min(1.0, F0 * READ / L), 4), 1) for L in LEVELS]
    c += [(f"rl{L}_f49", f"rl{L}", F0, 1) for L in LEVELS]
    c += [(f"rl150_f{round(100 * F0 * L / READ)}", "rl150", round(F0 * L / READ, 4), 1) for L in LEVELS]
    return c


def lengths(src: str) -> list[int]:
    return [250, 150] if src == "W2" else [150] + LEVELS


def aln_path(src: str, name: str):
    if name == "orig":
        return p3.orig_path(src)
    return p3.P3 / "reads" / src / f"{name}.cram"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["align", "genotype"])
    ap.add_argument("sources", nargs="+")
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    p3.ensure_models()
    if a.stage == "align":
        for s in a.sources:
            while True:
                try:
                    p3.orig_path(s)
                    break
                except FileNotFoundError:
                    time.sleep(60)
            p3.align_lengths(s, lengths(s), a.threads)
        return
    pending = [(s, *c) for s in a.sources for c in copies(s)]
    while pending:
        ran = False
        for item in list(pending):
            s, tag, name, frac, seed = item
            try:
                aln = aln_path(s, name)
            except FileNotFoundError:
                continue
            if name != "orig" and not (aln.exists() and aln.with_suffix(".cram.crai").exists()):
                continue
            p3.run_vntrlen("read_length", f"{s}.{tag}", aln, p3.SOURCES[s][0], frac, seed, a.workers)
            pending.remove(item)
            ran = True
        if not ran:
            time.sleep(120)


if __name__ == "__main__":
    main()

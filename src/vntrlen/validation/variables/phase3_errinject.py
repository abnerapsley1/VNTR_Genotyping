"""Phase 3, section 8 step 2 of docs/variable_decomposition_plan.md: add ONE kind of reading error to the deep
PCR-free reads, re-align exactly as vntrlen's --realign does, run vntrlen.  The twin goes through the same pipe
with no errors added, so the only difference between a level and its twin is the added errors.

Every copy keeps the same 49% share of read pairs (fqroute, seed 1 = vntrlen's thinning rule, the share used by
section 4's base), so the alignments are half-size and vntrlen then reads all of it (no second thinning).

    python phase3_errinject.py align    N5 N2 [--threads 8]     (vntrlen env on PATH)
    python phase3_errinject.py genotype N5 N2 [--workers 4]     (waits for each alignment)
-> reads/<src>/err_<level>.cram, work/variables/machine/phase3/vntrlen/<src>.err_<level>.tsv
"""
from __future__ import annotations

import argparse
import json
import time

import phase3 as p3

SHARE = 0.49
FQERR = p3.P3 / "fqerr"                      # built from variables/fqerr.c
# level: (fqerr mode, A, B) -- levels set from step 1 (section 8, "Phase 3 run")
LEVELS = {
    "none": ("none", 0, 0),
    "sub025": ("sub", 0.0025, 0),            # +2.5 per 1,000: lifts N (2.8-2.9) to just above the worst real (4.6)
    "sub100": ("sub", 0.01, 0),              # +10 per 1,000: stress level, ~3x the worst real
    "ramp080": ("ramp", 0.0, 0.008),         # rising to +8 per 1,000 at the last base (last-10 ~13, worst real ~10)
    "hp055": ("hp", 0.0055, 0),              # one-letter runs >= 4: Ultima's measured extra/missing rate
    "hp110": ("hp", 0.011, 0),               # twice that
}


def out_path(src: str, level: str):
    return p3.P3 / "reads" / src / f"err_{level}.cram"


def align(src: str, threads: int) -> None:
    d = p3.P3 / "reads" / src
    fq = None
    for level, (mode, a, b) in LEVELS.items():
        out = out_path(src, level)
        if out.with_suffix(".cram.crai").exists():
            continue
        fq = fq or p3.fastq(src, threads)
        t0 = time.time()
        pipe = f"zstd -dc -q {fq} | {p3.FQROUTE} 1 0 {SHARE} - | {FQERR} {mode} {a} {b}"
        p3.align._bwa_to_cram(p3.SOURCES[src][0], "-", pipe, p3.REF, out, threads, "-p ")
        t = json.loads((d / "align_times.json").read_text()) if (d / "align_times.json").exists() else {}
        t[f"err_{level}"] = round((time.time() - t0) / 60, 1)
        (d / "align_times.json").write_text(json.dumps(t, indent=1))
        p3.log(f"{src} aligned err_{level} in {t[f'err_{level}']} min")
    if fq:
        fq.unlink(missing_ok=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["align", "genotype"])
    ap.add_argument("sources", nargs="+")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    p3.ensure_models()
    if not FQERR.exists():
        p3.sh(f"gcc -O2 -o {FQERR} {p3.HERE / 'fqerr.c'} -lz")
    if a.stage == "align":
        for s in a.sources:
            align(s, a.threads)
        return
    pending = [(s, lv) for s in a.sources for lv in LEVELS]
    while pending:
        ran = False
        for s, lv in list(pending):
            f = out_path(s, lv)
            if not f.with_suffix(".cram.crai").exists():
                continue
            p3.run_vntrlen("machine", f"{s}.err_{lv}", f, p3.SOURCES[s][0], 1.0, 1, a.workers)
            pending.remove((s, lv))
            ran = True
        if not ran:
            time.sleep(120)


if __name__ == "__main__":
    main()

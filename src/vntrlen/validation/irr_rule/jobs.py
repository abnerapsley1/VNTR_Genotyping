"""Plan 10b-4: the list of read sets counted by count_irr.py, and where each one's vntrlen signals (for the flank
depth used in irr_count_norm) are.

    python jobs.py run [group ...] [--workers 8]     groups: err orig platform train35 (default all, in order)
-> src/vntrlen/validation/work/irr_rule/counts/<tag>.parquet
"""
from __future__ import annotations

import argparse
import glob
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
VAL = HERE.parent
ROOT = VAL.parents[2]
OUT = VAL / "work" / "irr_rule" / "counts"
READS = VAL / "work" / "variables" / "phase3" / "reads"
VARW = VAL / "work" / "variables"
KEEP = VAL / "work" / "platform" / "reads" / "keep"
CRAM = ROOT / "data" / "Benchmark" / "cram"
RESEARCH_FEAT = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work" / "features"
TRAIN35 = ['HG00096', 'HG00171', 'HG00438', 'HG00673', 'HG00731', 'HG00732', 'HG00733', 'HG00735', 'HG00864',
           'HG01114', 'HG01243', 'HG01258', 'HG01358', 'HG01361', 'HG01596', 'HG01891', 'HG01952', 'HG01978',
           'HG02080', 'HG02492', 'HG02587', 'HG03009', 'HG03065', 'HG03125', 'HG03371', 'HG03486', 'HG03683',
           'NA12878', 'NA18534', 'NA18939', 'NA19238', 'NA19240', 'NA19650', 'NA19983', 'NA20847']
PERSON = {"N2": "HG002", "N5": "HG005", "P2": "HG002", "P5": "HG005", "ES2": "HG002", "EL2": "HG002",
          "ES5": "HG005", "EL5": "HG005", "A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002",
          "C0": "HG005", "C1": "HG005", "C2": "HG005", "C3": "HG005", "D": "HG002", "E": "HG005", "F": "HG002",
          "G": "HG00514"}
LEVELS = ["none", "sub025", "sub100", "ramp080", "hp055", "hp110"]


def _feat(variable: str, tag: str) -> Path | None:
    hits = glob.glob(str(VARW / variable / "phase3" / "vntrlen" / "features" / tag / "*.features.parquet"))
    return Path(hits[0]) if hits else None


def _platform_feat(sid: str) -> Path | None:
    sys.path.insert(0, str(ROOT / "src" / "VNTR_AbsoluteGenotyping" / "analyses" / "robust_retrain"))
    import common  # noqa: E402  (sets an isolated VNTRLEN_HOME; only used for the cache key)
    if sid == "HG00514":
        return common.condition_file("test", sid)
    return common.condition_file("platform", sid)


def jobs() -> dict[str, list[dict]]:
    """group -> [dict(tag, person, aln, frac, seed, feat)]"""
    j: dict[str, list[dict]] = {"err": [], "orig": [], "platform": [], "train35": []}
    for src in ("N5", "N2"):
        for lv in LEVELS:
            j["err"].append(dict(tag=f"{src}.err_{lv}", person=PERSON[src], aln=READS / src / f"err_{lv}.cram",
                                 frac=None, seed=1, feat=("machine", f"{src}.err_{lv}")))
    for src in ("N2", "N5"):
        j["orig"].append(dict(tag=f"{src}.orig_f49", person=PERSON[src], aln=READS / src / "orig.cram", frac=0.49,
                              seed=1, feat=("read_length", f"{src}.orig_f49")))
        j["orig"].append(dict(tag=f"{src}.orig_f49_s2", person=PERSON[src], aln=READS / src / "orig.cram", frac=0.49,
                              seed=2, feat=("pcr", f"{src}.orig_f49_s2")))
    for src in ("P2", "P5"):
        j["orig"].append(dict(tag=f"{src}.orig_f49", person=PERSON[src], aln=READS / src / "orig.cram", frac=0.49,
                              seed=1, feat=("pcr", f"{src}.orig_f49")))
    for src, fr in (("ES2", 0.3551), ("ES5", 0.3616), ("EL2", 0.8872), ("EL5", 0.8442)):
        j["orig"].append(dict(tag=f"{src}.eq", person=PERSON[src], aln=READS / src / "orig.bam", frac=fr, seed=1,
                              feat=("fragment_length", f"{src}.eq")))
    for sid in ["A0", "A1", "A2", "A3", "G", "C0", "C1", "C2", "C3", "D", "E", "F"]:
        aln = next(p for p in (KEEP / f"{sid}.cram", KEEP / f"{sid}.bam") if p.exists())
        j["platform"].append(dict(tag=sid, person=PERSON[sid], aln=aln, frac=None, seed=1, feat=("platform", sid)))
    j["platform"].append(dict(tag="HG00514", person="HG00514", aln=CRAM / "HG00514.cram", frac=None, seed=1,
                              feat=("platform", "HG00514")))
    for sid in TRAIN35:
        j["train35"].append(dict(tag=sid, person=sid, aln=CRAM / f"{sid}.cram", frac=None, seed=1,
                                 feat=("research", sid)))
    return j


def feat_path(job: dict) -> Path | None:
    kind, tag = job["feat"]
    if kind == "platform":
        return _platform_feat(tag)
    if kind == "research":
        p = RESEARCH_FEAT / f"{tag}.parquet"
        return p if p.exists() else None
    return _feat(kind, tag)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "list"])
    ap.add_argument("groups", nargs="*")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    J = jobs()
    groups = a.groups or list(J)
    if a.cmd == "list":
        for g in groups:
            for x in J[g]:
                print(g, x["tag"], x["aln"].exists(), feat_path(x))
        return
    import count_irr
    OUT.mkdir(parents=True, exist_ok=True)
    for g in groups:
        for x in J[g]:
            out = OUT / f"{x['tag']}.parquet"
            crai = [Path(str(x["aln"]) + s) for s in (".crai", ".bai")]
            if out.exists() or not x["aln"].exists() or not any(c.exists() for c in crai):
                continue
            t0 = time.time()
            count_irr.run(str(x["aln"]), out, x["frac"], x["seed"], a.workers)
            print(f"[{time.strftime('%H:%M')}] {g} {x['tag']} done in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()

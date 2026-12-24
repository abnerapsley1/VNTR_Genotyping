"""Idea 2 (robustness_plan.md): per-sample self-calibration of the read signals.

Runs vntrlen (shipped models, default depth check) on
  platform datasets  A0-A3, C0-C3, D, E, F, G   (kept repeat-region reads, validation/work/platform/reads/keep/)
  pi:<sample>        the 26 people of the 90% prediction-interval group (data/Benchmark/cram_pi/)
  test:<sample>      the 52 test people (data/Benchmark/cram/), only ever scored
saving each sample's read signals (VNTRLEN_DUMP_FEATURES) and the raw interval columns (VNTRLEN_KEEP_RAW).

    python src/vntrlen/validation/run_selfcal.py [--arm off|on|on_fragment|on_depth] [--workers 12] [--reverse] IDS...
        IDS: platform ids, pi:<sid>, test:<sid>, or the groups 'platform', 'pi', 'test'
-> validation/work/selfcal/<arm>/<id>.tsv, features/<id>/, run_log.tsv
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_depth as rd  # noqa: E402  (sets VNTRLEN_HOME, imports vntrlen)
from vntrlen import checks, download, extract, genotype, selfcal, store  # noqa: E402
from vntrlen.samples import Sample  # noqa: E402

OUT = rd.WORK / "selfcal"
KEEP = rd.WORK / "platform" / "reads" / "keep"
PLATFORM = {"A0": "HG002", "A1": "HG002", "A2": "HG002", "A3": "HG002", "C0": "HG005", "C1": "HG005",
            "C2": "HG005", "C3": "HG005", "D": "HG002", "E": "HG005", "F": "HG002", "G": "HG00514"}
PI_CRAM = rd.ROOT / "data" / "Benchmark" / "cram_pi"


def pi_people() -> list[str]:
    return sorted(p.name.split(".")[0] for p in PI_CRAM.glob("*.cram"))


def resolve(i: str) -> tuple[str, str]:
    """dataset id -> (sample name, alignment path)"""
    if i in PLATFORM:
        aln = next(p for p in (KEEP / f"{i}.cram", KEEP / f"{i}.bam") if p.exists())
        return PLATFORM[i], str(aln)
    kind, sid = i.split(":")
    return sid, str((PI_CRAM if kind == "pi" else rd.CRAM) / f"{sid}.cram")


def expand(ids: list[str]) -> list[str]:
    out = []
    for i in ids:
        if i == "platform":
            out += list(PLATFORM)
        elif i == "pi":
            out += [f"pi:{s}" for s in pi_people()]
        elif i == "test":
            out += [f"test:{s}" for s in rd.test_people()]
        else:
            out.append(i)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="+")
    ap.add_argument("--arm", default="off",
                    help="off, on (all families), or on_<family>[+<family>] (validation: only those families)")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--reverse", action="store_true")
    a = ap.parse_args()
    os.environ[genotype.KEEP_RAW_ENV] = "1"
    os.environ.pop(extract.DOWNSAMPLE_ENV, None)
    if not store.all_sets(checks.reference_fingerprint(rd.REF)):
        download.install_bundle(str(rd.BUNDLE))
    out = OUT / a.arm
    out.mkdir(parents=True, exist_ok=True)
    log = OUT / "run_log.tsv"
    if not log.exists():
        log.write_text("arm\tid\tseconds\tstatus\n")
    ids = expand(a.ids)
    for i in ids[::-1] if a.reverse else ids:
        name = i.replace(":", "_")
        dest = out / f"{name}.tsv"
        try:
            os.close(os.open(out / f".lock_{name}", os.O_CREAT | os.O_EXCL))
        except FileExistsError:
            continue
        if dest.exists():
            continue
        sid, aln = resolve(i)
        os.environ[genotype.DUMP_FEATURES_ENV] = str(OUT / "features" / name)
        t0, status = time.time(), "ok"
        try:
            run_dir = out / f"_{name}"
            if run_dir.exists():
                for f in run_dir.iterdir():
                    f.unlink()
                run_dir.rmdir()
            kw = dict(self_calibrate=a.arm.startswith("on"))
            if a.arm.startswith("on_"):
                os.environ[selfcal.FAMILIES_ENV] = a.arm[3:].replace("+", ",")
            res = genotype.run(str(rd.REF), None, [Sample(sid, alignment=aln)], run_dir, None, a.workers, 8, **kw)
            res.write_csv(dest, separator="\t", float_precision=4)
            (out / f"{name}.run_info.json").write_text((run_dir / "run_info.json").read_text())
            for f in run_dir.iterdir():
                f.unlink()
            run_dir.rmdir()
        except Exception as exc:  # noqa: BLE001
            status = f"error:{type(exc).__name__}:{exc}"[:300]
        with open(log, "a") as fh:
            fh.write(f"{a.arm}\t{i}\t{time.time() - t0:.0f}\t{status}\n")
        print(f"{time.strftime('%F %T')} {a.arm} {i} {status}", flush=True)


if __name__ == "__main__":
    main()

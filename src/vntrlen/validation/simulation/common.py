"""Phase 1 of docs/variable_decomposition_plan.md (simulator pilot): shared paths, the 8 pilot people,
and small helpers.  Everything written by the simulation scripts goes under
validation/work/simulation/ (large files) and the assemblies under data/Benchmark/assemblies/<sample>/.
"""
from __future__ import annotations

import json
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
VAL = HERE.parent                         # src/vntrlen/validation
PKG = VAL.parent                          # src/vntrlen
ROOT = PKG.parents[1]
WORK = VAL / "work" / "simulation"
ASM = ROOT / "data" / "Benchmark" / "assemblies"
REF = ROOT / "data" / "Benchmark" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
CRAM = ROOT / "data" / "Benchmark" / "cram"
PIPE = ROOT / "src" / "VNTR_AbsoluteGenotyping" / "work"
BUNDLE = ROOT / "data" / "vntrlen_bundle" / "vntrlen-shipped-GRCh38-v1.tar.gz"
VAMOS_MOTIFS = ROOT / "data" / "1000Genomes" / "vamosExpanded_v3.0_GRCh38_oriMotifs.tsv"
GT = PIPE / "ground_truth" / "gt_long.parquet"

SIM = Path("/data/miniconda3/envs/sim/bin")          # new env for phase 1 (minimap2, vamos, ART, samtools 1.24)
VNTRLEN_ENV = Path("/data/miniconda3/envs/vntrlen/bin")  # bwa, samtools, python with the vntrlen package deps
BENCH_ENV = Path("/data/miniconda3/envs/vntr_benchmark/bin")

# The 8 pilot people (test fold; chosen 2026-12-28, see the plan's progress log):
#   sample: (population, sex, vamos cohort)
PEOPLE = {
    "HG00514": ("CHS", "F", "HGSVC-phase3"),
    "HG00128": ("GBR", "F", "HPRC-phase2"),
    "HG01167": ("PUR", "M", "HPRC-phase2"),
    "HG02818": ("GWD", "F", "HPRC-phase2"),
    "HG03704": ("PJL", "F", "HPRC-phase2"),
    "NA18940": ("JPT", "M", "HPRC-phase2"),
    "HG02011": ("ACB", "M", "HGSVC-phase3"),
    "NA19776": ("MXL", "F", "HPRC-phase2"),
}


def log(msg: str) -> None:
    print(f"{time.strftime('%F %T')} {msg}", flush=True)


def sh(cmd: str, **kw) -> None:
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, **kw)


def real_depth(sid: str) -> float:
    """The research pipeline's genome-wide MAPQ>=20 median depth of the person's real CRAM."""
    return json.load(open(PIPE / "features" / f"{sid}.nuisance.json"))["depth_median"]


def haplotypes(sid: str) -> list[Path]:
    """The person's two downloaded haplotype assemblies (hap 0 = paternal/hap1, hap 1 = maternal/hap2)."""
    return [ASM / sid / f"{sid}.{h}.fa.gz" for h in (0, 1)]

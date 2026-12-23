"""vntrlen command line.

  vntrlen genotype --reads a.cram b.cram --out results/          (shipped GRCh38 models, default BED)
  vntrlen genotype --samples sheet.tsv --bed my.bed --reference ref.fa --out results/
  vntrlen build    --samples sheet.tsv --bed my.bed --truth truth.tsv --name my_set --out build_report/
  vntrlen models   list [--reference ref.fa] [--region chr1:1-2000000] [--tsv out.tsv]
  vntrlen models   install [--bundle vntrlen-shipped-GRCh38.tar.gz]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .checks import InputError


def _samples(args):
    from . import samples
    if bool(args.reads) == bool(args.samples):
        raise SystemExit("give either --reads FILE ... or --samples SHEET.tsv")
    return samples.from_paths(args.reads) if args.reads else samples.from_sheet(args.samples)


def _common(p, bed_required=False):
    p.add_argument("--reference", help="reference FASTA, or a registry name (default: GRCh38_1kGP, "
                                       "downloaded on first use)")
    p.add_argument("--bed", required=bed_required, help="repeat BED: chrom, start, end[, motif length, motifs, name] (motif columns optional)"
                   + ("" if bed_required else " (default: every repeat in the shipped models)"))
    g = p.add_argument_group("samples (short reads only)")
    g.add_argument("--reads", nargs="+", help="BAM/CRAM files")
    g.add_argument("--samples", help="sample sheet (sample_id + alignment, or fastq1[/fastq2]; optional family_id)")
    p.add_argument("--out", required=True, type=Path, help="output directory")
    p.add_argument("--workers", type=int, default=8, help="parallel processes for extraction (default 8)")
    p.add_argument("--threads", type=int, default=8, help="threads for alignment of FASTQ input (default 8)")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="vntrlen", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"vntrlen {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    g = sub.add_parser("genotype", help="combined repeat length per sample and repeat")
    _common(g)
    g.add_argument("--model-set", help="use only this model set (default: newest user set, else shipped)")
    g.add_argument("--no-new-repeats", action="store_true",
                   help="skip BED repeats that match no catalogue repeat instead of genotyping them with the "
                        "(less accurate) new-repeat model")
    g.add_argument("--coords", default="GRCh38",
                   help="genome build of the BED and of the output coordinates: GRCh38 (default), hg19/GRCh37 "
                        "or CHM13. Reads must still be aligned to GRCh38; only coordinates are converted")
    g.add_argument("--cram-reference",
                   help="FASTA the CRAMs were made with, only needed when it is a GRCh38 version whose "
                        "sequence differs from the models' reference (vntrlen says so), or for --realign")
    g.add_argument("--realign", action="store_true",
                   help="realign BAM/CRAM files aligned to another build (hg19, CHM13) to GRCh38 with BWA-MEM "
                        "(about 4 hours per 30-40x genome); without it such files are refused")
    g.add_argument("--gc-correct", action="store_true",
                   help="experimental, not recommended: rescale depth-based signals for the sample's GC coverage "
                        "pattern; made accuracy worse in VALIDATION.md Test 4. Needs gc_curve.json in the model set")

    g.add_argument("--no-depth-check", action="store_true",
                   help="turn off the depth-aware check (below ~30x, and at stable repeats at any depth, weak estimates are kept at the repeat's usual "
                        "range and the 90%% intervals are set for the sample's depth; see VALIDATION.md)")

    g.add_argument("--no-mismatch-check", action="store_true",
                   help="do not compare the sample's read signals with the training data at the ~18,000 repeats "
                        "where everyone has the same length (samples that differ get the flag "
                        "sample_unlike_training and LOW_CONF calls; see VALIDATION.md)")

    b = sub.add_parser("build", help="build models for your own repeats from samples with ground truth")
    _common(b, bed_required=True)
    b.add_argument("--truth", required=True, help="ground truth: sample_id, locus_id (or chrom/start/end), "
                                                  "length, unit (units|bp)[, allele1, allele2]; give the allele columns if you can: "
                                                  "without them the correction models must be retrained")
    b.add_argument("--annotation", help="optional per-repeat annotation overriding the TRCompDB lookup")
    b.add_argument("--name", required=True, help="name for the new model set")
    b.add_argument("--retrain", choices=["auto", "never", "always"], default="auto",
                   help="retrain the correction models (auto: with >= 50 people and >= 1,000 repeats)")

    m = sub.add_parser("models", help="list or install models")
    msub = m.add_subparsers(dest="mcmd", required=True)
    ml = msub.add_parser("list", help="every reference-repeat model pair available")
    ml.add_argument("--reference", help="only models for this reference (FASTA or registry name)")
    ml.add_argument("--region", help="chrom or chrom:start-end")
    ml.add_argument("--tsv", type=Path, help="write the full table here")
    mi = msub.add_parser("install", help="install the shipped GRCh38 model bundle")
    mi.add_argument("--bundle", help="local bundle .tar.gz (default: download)")

    args = ap.parse_args(argv)
    try:
        if args.cmd == "genotype":
            from . import genotype
            genotype.run(args.reference, args.bed, _samples(args), args.out, args.model_set,
                         args.workers, args.threads, new_repeats=not args.no_new_repeats, coords=args.coords,
                         cram_reference=args.cram_reference, realign=args.realign,
                         gc_correct=args.gc_correct, depth_check=not args.no_depth_check,
                         mismatch_check=not args.no_mismatch_check)
        elif args.cmd == "build":
            from . import build
            build.run(args.reference, args.bed, _samples(args), args.truth, args.out, args.name,
                      args.annotation, args.retrain, args.workers, args.threads)
        elif args.mcmd == "install":
            from . import download
            download.install_bundle(args.bundle)
        else:
            from . import checks, download, store
            fp = checks.reference_fingerprint(download.resolve_reference(args.reference)) if args.reference else None
            df = store.query(fp, args.region)
            if args.tsv:
                df.write_csv(args.tsv, separator="\t", float_precision=4)
                print(f"wrote {df.height:,} rows to {args.tsv}")
            summ = df.group_by("reference_fingerprint", "model_set", "source").len().sort("model_set") \
                if df.height else df
            print(summ)
    except InputError as exc:
        print(f"vntrlen: {exc}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()

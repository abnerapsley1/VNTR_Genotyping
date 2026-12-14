"""Supplementary table of every sample used: cohort, paper, data location, data type.

    python src/VNTR_AbsoluteGenotyping/scripts/make_samples_table.py PED
PED: the 1000 Genomes 3,202-sample pedigree/population file
    https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt
-> src/VNTR_AbsoluteGenotyping/docs/samples_used.csv

One row per (person, short-read dataset).  The 290 model people (train/val/test split, all with
1000 Genomes NYGC short reads and a long-read assembly genotyped by TRCompDB) come first, then the
Test 2 datasets (other sequencing of HG002, HG005, HG00514).
"""
from __future__ import annotations

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = ROOT.parents[1]
OUT = ROOT / "docs" / "samples_used.csv"

TRUTH = ("TRCompDB v3.0 vamos genotypes (vamosExpanded_v3.0_GRCh38_oriMotifs.vcf); "
         "Zenodo https://zenodo.org/records/13263614; bioRxiv doi:10.1101/2024.08.07.607105")
NYGC_PAPER = ("Byrska-Bishop M et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes "
              "Project cohort including 602 trios. Cell 185:3426-3440 (2022). doi:10.1016/j.cell.2022.08.004")
NYGC_TYPE = "Illumina NovaSeq 6000 WGS, PCR-free, 2x150 bp, ~30x; CRAM aligned by NYGC to GRCh38 (BWA-MEM, ALT-aware)"
LONG = {
    "HGSVC-phase3": ("HGSVC phase 3",
                     "Logsdon GA et al. Complex genetic variation in nearly complete human genomes. "
                     "Nature 644:430-441 (2025). doi:10.1038/s41586-025-09140-6",
                     "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/",
                     "Haplotype-resolved assembly from PacBio HiFi + ONT ultra-long reads"),
    "HGSVC-phase2": ("HGSVC phase 2",
                     "Ebert P et al. Haplotype-resolved diverse human genomes and integrated analysis of "
                     "structural variation. Science 372:eabf7117 (2021). doi:10.1126/science.abf7117",
                     "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC2/",
                     "Haplotype-resolved assembly from PacBio long reads (HiFi/CLR) + Strand-seq phasing"),
    "HPRC-phase1": ("HPRC release 1",
                    "Liao WW et al. A draft human pangenome reference. Nature 617:312-324 (2023). "
                    "doi:10.1038/s41586-023-05896-x",
                    "https://github.com/human-pangenomics/HPP_Year1_Assemblies (s3://human-pangenomics)",
                    "Haplotype-resolved assembly from PacBio HiFi (+ONT), trio phasing"),
    "HPRC-phase2": ("HPRC release 2",
                    "HPRC. HPRC2: A human pangenome reference with near-complete coverage of common genetic "
                    "variation. Preprint (2026). doi:10.64898/2026.07.21.739710 [CHECK final citation]",
                    "https://www.internationalgenome.org/data-portal/data-collections/hprc2 ; "
                    "https://humanpangenome.org/hprc-data-release-2 (s3://human-pangenomics)",
                    "Haplotype-resolved assembly from PacBio HiFi + ONT, trio or Hi-C phasing"),
    "JSA-phase1": ("JSA phase 1 (label in TRCompDB) [CHECK source study]",
                   "[CHECK: TRCompDB lists this cohort as JSA-phase1; source study not confirmed]",
                   "TRCompDB v3.0 (see truth_source)",
                   "Haplotype-resolved long-read assembly (per TRCompDB)"),
}


def model_people(ped: Path) -> pl.DataFrame:
    s = pl.read_csv(ROOT / "config" / "samples.tsv", separator="\t", comment_prefix="#", has_header=False,
                    new_columns=["sample_id", "vamos_column", "cohort", "data_url", "index_url",
                                 "align_reference", "md5"])
    split = pl.read_parquet(ROOT / "work" / "model" / "sample_split.parquet")
    p = pl.read_csv(ped, separator=" ", infer_schema=False).with_columns(pl.col("Sex").cast(pl.Int64)).select(
        sample_id="SampleID", population="Population", superpopulation="Superpopulation",
        sex=pl.col("Sex").replace_strict({1: "male", 2: "female"}, default="unknown"))
    d = split.join(s, on="sample_id", how="left").join(p, on="sample_id", how="left")
    lr = d["vamos_column"].str.split("__").list.get(0)
    related = d["data_url"].str.contains("additional_698_related")
    rows = []
    for r, lrc, rel in zip(d.iter_rows(named=True), lr.to_list(), related.to_list()):
        cohort, paper, loc, typ = LONG[lrc]
        use = {"train": "model training", "val": "model validation (early stopping, calibration)",
               "test": "held-out test (Test 0)"}[r["fold"]]
        if r["sample_id"] == "HG00099":
            use += "; Test 3 aligners; --realign check"
        if r["sample_id"] == "HG00514":
            use += "; Test 2 baseline for dataset G"
        run = r["data_url"].split("/data/")[1].split("/")[0]
        rows.append(dict(
            sample_id=r["sample_id"], family_id=r["family_id"], role=use, dataset_id="1kGP_NYGC",
            population=r["population"], superpopulation=r["superpopulation"], sex=r["sex"],
            short_read_cohort="1000 Genomes Project, NYGC high-coverage"
                              + (" (698 related samples)" if rel else " (2,504 phase 3 samples)"),
            short_read_paper=NYGC_PAPER,
            short_read_accession=f"ENA {'PRJEB36890' if rel else 'PRJEB31736'}; run {run}",
            short_read_url=r["data_url"], short_read_data_type=NYGC_TYPE,
            long_read_cohort=cohort, long_read_paper=paper, long_read_location=loc, long_read_data_type=typ,
            truth_source=TRUTH, truth_haplotypes=r["vamos_column"]))
    return pl.DataFrame(rows)


def test2(ped: Path) -> pl.DataFrame:
    sys.path.insert(0, str(REPO / "src" / "vntrlen" / "validation"))
    from run_platform import DATASETS  # noqa: E402
    google = ("Baid G et al. An extensive sequence dataset of gold-standard samples for benchmarking and "
              "development. bioRxiv (2020). doi:10.1101/2020.12.11.422022")
    giab = ("Zook JM et al. Extensive sequencing of seven human genomes to characterize benchmark reference "
            "materials. Sci Data 3:160025 (2016). doi:10.1038/sdata.2016.25 (GIAB samples; this dataset is a "
            "later GIAB data release)")
    hgsvc1 = ("Chaisson MJP et al. Multi-platform discovery of haplotype-resolved structural variation in "
              "human genomes. Nat Commun 10:1784 (2019). doi:10.1038/s41467-018-08148-z")
    meta = {
        "HG002": ("GIAB Ashkenazi Jewish trio son (NA24385)", "ASJ (GIAB)", "male"),
        "HG005": ("GIAB Han Chinese trio son (NA24631)", "CHS (GIAB)", "male"),
    }
    p = pl.read_csv(ped, separator=" ", infer_schema=False).with_columns(pl.col("Sex").cast(pl.Int64)).filter(pl.col("SampleID") == "HG00514").row(0, named=True)
    meta["HG00514"] = ("1000 Genomes CHS trio child", p["Population"], {1: "male", 2: "female"}[p["Sex"]])
    paper = {**{k: google for k in ("A0", "A1", "A2", "A3", "C0", "C1", "C2", "C3")},
             "D": "GIAB data release by Ultima Genomics (Feb 2024); no dedicated paper [CHECK]",
             "E": "GIAB data release by Element Biosciences (2024-09-20); no dedicated paper [CHECK]",
             "F": "GIAB data release (NIST, BGIseq 2x150 100x, 2021-11-26); see " + giab,
             "G": hgsvc1}
    cohort = {**{k: "Google Health / Brain Genomics GIAB sequencing (Baid et al.)" for k in
                 ("A0", "A1", "A2", "A3", "C0", "C1", "C2", "C3")},
              "D": "Genome in a Bottle (GIAB)", "E": "Genome in a Bottle (GIAB)",
              "F": "Genome in a Bottle (GIAB)", "G": "HGSVC phase 1"}
    rows = []
    for did, (sid, what, url, frac) in DATASETS.items():
        desc, pop, sex = meta[sid]
        lrc = "HGSVC-phase3" if sid == "HG00514" else "HPRC-phase2"
        c, lp, loc, typ = LONG[lrc]
        rows.append(dict(
            sample_id=sid, family_id=sid, role=f"Test 2 dataset {did} (same person, different sequencing)",
            dataset_id=did, population=pop, superpopulation="EAS" if "CHS" in pop else "EUR", sex=sex,
            short_read_cohort=cohort[did] + f"; {desc}", short_read_paper=paper[did],
            short_read_accession="", short_read_url=url,
            short_read_data_type=what + (f"; thinned to {frac:.0%} of reads" if frac < 1 else ""),
            long_read_cohort=c, long_read_paper=lp, long_read_location=loc, long_read_data_type=typ,
            truth_source=TRUTH, truth_haplotypes=""))
    return pl.DataFrame(rows)


def main() -> None:
    df = pl.concat([model_people(Path(sys.argv[1])), test2(Path(sys.argv[1]))], how="diagonal_relaxed")
    df.write_csv(OUT)
    print(f"wrote {OUT} ({df.height} rows)")
    print(df.group_by("long_read_cohort").len())


if __name__ == "__main__":
    main()

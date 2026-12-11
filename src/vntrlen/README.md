# vntrlen

Estimates the length of VNTRs (variable-number tandem repeats) from short-read whole-genome
sequencing. For each sample and repeat it reports the **combined length of both alleles**
(in repeat units and bp), a **90% interval**, and a confidence tier.

Status: pre-release (`0.1.0.dev0`). Please report problems to the authors.

## How accurate is it?

On 52 people held out from training (1000 Genomes 30x data, long-read genotypes as truth), over
60,504 VNTRs:

- calls are off by **0.83 repeat units** on average, and 88% are within 1 unit;
- the 90% intervals contain the true length **95%** of the time;
- error is about **half that of danbing-tk** on the same people and repeats.

These numbers hold for data like the training data: Illumina, PCR-free, 2x150 bp reads, ~30x or
more, aligned with BWA-MEM to GRCh38. Down to 15x the calls stay usable: average error rises
from 0.83 to 1.08 units and the 90% intervals still contain the truth 93% of the time; below 15x
calls are flagged. vntrlen checks every sample against these conditions and
flags those outside them (see "Confidence" below). Tests of other conditions, and the full
results, are in [VALIDATION.md](VALIDATION.md).

## Install

```bash
git clone https://github.com/abnerapsley1/VNTR_Genotyping.git
cd VNTR_Genotyping/src/vntrlen          # use this folder's environment.yml, not the top-level one
conda env create -f environment.yml
conda activate vntrlen
vntrlen models install --bundle vntrlen-shipped-GRCh38-v1.tar.gz   # bundle file: ask the authors
```

The GRCh38 reference (3.2 GB) is downloaded on first use unless you pass `--reference`.

## Run

```bash
vntrlen genotype --reads sample1.cram sample2.cram --out results/
```

That genotypes all 60,504 catalogued VNTRs. A 30x CRAM took 5-10 minutes on a 32-core server
with `--workers 30`.

## Inputs

| Input | Required? | What to give |
|---|---|---|
| **Reads** | yes | BAM/CRAM files (`--reads`), or a sample sheet (`--samples sheet.tsv`) for FASTQ input or your own sample IDs |
| **Reference** | no | GRCh38 FASTA the reads were aligned to (`--reference`); default: the 1000 Genomes GRCh38 analysis set |
| **Repeats** | no | BED of the repeats you want (`--bed`); default: all catalogued VNTRs |
| **Coordinates** | no | genome build of your BED and of the output (`--coords GRCh38`, `hg19` or `CHM13`); default GRCh38 |

- **Reads** must be short-read, whole-genome data aligned to GRCh38. Any version of GRCh38 is
  accepted, with chromosomes named `chr1` or `1`. vntrlen reads the file header to see which version
  it is. If it is not the 1000 Genomes analysis set the models were trained on (for example a
  version without ALT contigs, or with regions masked differently), the calls are flagged
  `reference_version_untested` until that is tested. A CRAM made with a version whose sequence
  differs also needs that FASTA (`--cram-reference`); vntrlen says when. Data aligned to another
  build (CHM13, hg19) is refused before anything runs, unless you add `--realign`: vntrlen then
  realigns the reads to GRCh38 itself (about 4 hours per 30-40x genome on 30 cores; a CRAM also needs
  `--cram-reference`, the FASTA it was made with). Those calls are flagged `realigned_from:<build>`
  until this is validated.
- **Repeats**: only `chrom`, `start`, `end` are required. Each repeat is matched to a catalogued
  VNTR when they overlap by at least half and have a similar motif length (within 10%, if you give one), so
  coordinates from other catalogues work. Repeats that match nothing are genotyped with a
  general model that is less accurate (about 2.5 units off on average); for these, give the motif
  length and motifs (BED columns 4 and 5).
- **Coordinates**: with `--coords hg19` or `--coords CHM13`, your BED is read in that build and the
  results are reported in it (repeats are converted to GRCh38 internally; about 1% cannot be
  converted and are listed in `skipped_repeats.tsv`). The reads themselves must still be aligned to
  GRCh38.

Formats: [docs/usage.md](docs/usage.md).

## Output

`results/genotypes.tsv`, one row per sample and repeat. The main columns:

| Column | Meaning |
|---|---|
| `sample_id`, `locus_id` | sample; repeat as `chrom:start-end` (your coordinates, 1-based) |
| `est_units`, `est_bp` | estimated combined length of both alleles |
| `ci90_lo_*`, `ci90_hi_*` | 90% interval |
| `tier` | `PASS`, `LOW_CONF` or `NA` (see below) |
| `flags` | why a call is less certain |
| `match` | `exact` / `overlap` (catalogued VNTR, see `model_locus_id`) or `new` (general model) |

Also: `genotypes_matrix.tsv` (repeats x samples), `skipped_repeats.tsv` (with reasons) and
`run_info.json` (inputs, versions, each sample's measured sequencing conditions).

## Confidence

- `PASS`: catalogued repeat, interval no wider than the estimate, sample within the tested conditions.
- `LOW_CONF`: any of: wide interval; signal outside the range the repeat's model has seen; a
  repeat outside the catalogue (`new_repeat_model`); or a sample whose depth, read length,
  fragment size, GC coverage, aligner or sequencer model differs from the training data (flags such as
  `depth_below_validated:10x`, `aligner_untested:dragen`).
- `NA`: no estimate (e.g. no reads).

## Limitations

- Combined length only; the two alleles are not reported separately.
- Reads must be aligned to GRCh38 (output coordinates can be hg19 or CHM13, see `--coords`).
  Versions of GRCh38 other than the 1000 Genomes analysis set are accepted but flagged; hg19 and
  CHM13 alignments need `--realign` (slow).
  Short reads only. Exome and targeted panels are refused.
- On chrX and chrY the "both alleles" length assumes two copies; calls for males there should be
  treated with care.
- Depth below 15x is flagged (at 10x the intervals hold 92% overall but only 86-89% at repeats
  whose length varies between people). PCR-plus libraries (error +20%) and HiSeq X data (error +30-58%, intervals too
  narrow at variable repeats) are flagged (Test 2), as are Element AVITI (error doubles) and Ultima
  (not usable: error 4x, single-end). Other platforms and aligners are being tested ([VALIDATION.md](VALIDATION.md)); until then such samples are flagged.

## Build models for your own repeats

If you have long-read genotypes for at least 20 people (50+ recommended) with short-read data:

```bash
vntrlen build --samples sheet.tsv --bed my_repeats.bed --truth truth.tsv --name my_set --out build_report/
```

The new models are used automatically by `vntrlen genotype`. Details: [docs/usage.md](docs/usage.md).

## Data and credits

Models trained on 1000 Genomes high-coverage short reads (NYGC) and vamos long-read genotypes
(TRCompDB v3.0, Gu & Chaisson). Citation: in preparation.

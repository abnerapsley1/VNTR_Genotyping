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
vntrlen models install          # downloads the trained models (139 MB) and installs them
```

The models come as one file, `vntrlen-shipped-GRCh38-v1.tar.gz`, attached to the GitHub release
[`models-GRCh38-v1`](https://github.com/abnerapsley1/VNTR_Genotyping/releases/tag/models-GRCh38-v1).
`vntrlen models install` downloads it, checks its checksum and unpacks it into `~/.vntrlen/models`
(or `$VNTRLEN_HOME/models` if you set `VNTRLEN_HOME`). You do not need to put the file anywhere
yourself, and it can be deleted afterwards.

Without internet access on the machine that runs vntrlen: download the file from the release page
on another machine, copy it over, and install it from wherever it is:

```bash
vntrlen models install --bundle /path/to/vntrlen-shipped-GRCh38-v1.tar.gz
```

`vntrlen models list` shows what is installed. The GRCh38 reference (3.2 GB) is downloaded on first
use unless you pass `--reference`.

## Run

```bash
vntrlen genotype --reads sample1.cram sample2.cram --out results/
```

That genotypes all 60,504 catalogued VNTRs. A 30x CRAM took 5-10 minutes on a 32-core server
with `--workers 30`.

## Inputs (`vntrlen genotype`)

Only two things are required: the reads and an output folder.

| Option | Required? | What to give | Default |
|---|---|---|---|
| `--reads FILE ...` | **exactly one of these two** | BAM/CRAM files | |
| `--samples SHEET` | | a sample sheet: needed for FASTQ input or your own sample IDs | |
| `--out DIR` | **yes** | output folder | |
| `--bed FILE` | no | the repeats you want | all catalogued VNTRs |
| `--coords BUILD` | no | genome build of your BED and of the output: `GRCh38`, `hg19` or `CHM13` | `GRCh38` |
| `--reference FASTA` | no | the GRCh38 FASTA the reads are aligned to | 1000 Genomes GRCh38 analysis set (downloaded on first use) |
| `--cram-reference FASTA` | only when told | the FASTA your CRAMs were made with | not needed |
| `--realign` | no | realign BAM/CRAM files aligned to hg19 or CHM13 | off (such files are refused) |
| `--no-new-repeats` | no | skip BED repeats that match no catalogued VNTR | they are called with a general model |
| `--model-set NAME` | no | use only this model set | your newest model set, else the shipped one |
| `--workers N` | no | processes for reading the files | 8 |
| `--threads N` | no | threads for alignment (FASTQ input, `--realign`) | 8 |

### Reads

Short-read whole-genome data only: exomes, targeted panels and long reads (PacBio, ONT) are refused.

- **BAM/CRAM (`--reads`)**: aligned to GRCh38, with chromosomes named `chr1` or `1`. Sample IDs
  come from the file's `@RG SM` tag, else the file name. This is the tested route.
- **Sample sheet (`--samples`)**: tab-separated with a header. Columns: `sample_id` plus either
  `alignment` (a BAM/CRAM path) or `fastq1` and, for paired-end data, `fastq2`. Rows can mix both
  kinds. Relative paths are read from the sheet's folder.
- **FASTQ**: vntrlen aligns the reads to GRCh38 itself with BWA-MEM, the same way the 1000
  Genomes training data were aligned (ALT-aware: it fetches the reference's `.alt` file). This
  takes about 4 hours per 30-40x genome with `--threads 30`. The first time it also builds the BWA
  index (about an hour, 5 GB). Needs `bwa` and `samtools` (both in the conda environment). The
  aligned CRAM is kept in `$VNTRLEN_HOME/cache/alignments` (about 15 GB per genome) so a rerun
  skips alignment; delete it when done. Accuracy after vntrlen's own alignment is still being
  validated.
- **GRCh38 versions**: any version is accepted. vntrlen reads the file header to see which version
  it is. If it is not the 1000 Genomes analysis set the models were trained on (for example a
  version with regions masked differently, or with contigs of its own), the calls are flagged
  `reference_version_untested`. The analysis set with contigs removed (primary chromosomes only,
  or no ALT/decoy/HLA contigs) was tested and is not flagged: error about 5% higher. A CRAM made with a version whose sequence differs also needs
  that FASTA (`--cram-reference`); vntrlen says when.
- **Other builds (hg19, CHM13)**: refused before anything runs, unless you add `--realign`.
  vntrlen then takes the reads out of the file and aligns them to GRCh38 as for FASTQ (about 4
  hours per genome; a CRAM also needs `--cram-reference`, the FASTA it was made with). In a
  check on one test person, the realigned calls matched those from the original alignment.
- **Sequencing conditions**: vntrlen measures each sample's depth, read length, fragment size,
  GC coverage, aligner and sequencer model, and flags samples unlike the training data
  (see "Confidence" and "Limitations").

### Repeats (`--bed`)

Tab-separated, no header, standard BED coordinates (0-based start). Only the first three
columns are required:

| Column | |
|---|---|
| 1-3 `chrom`, `start`, `end` | required |
| 4 motif length (bp) | optional (`.` or absent) |
| 5 motifs | optional; comma-separated sequences |
| 6 name | optional |

Each repeat is matched to a catalogued VNTR when they overlap by at least half and have a
similar motif length (within 10%, if you give one), so coordinates from other catalogues work.
Repeats that match nothing are genotyped with a general model that is less accurate (about 2.5
units off on average, never PASS); for these, give the motif length and motifs (columns 4 and
5), or skip them with `--no-new-repeats`. Repeats over reference gaps are skipped.

### Coordinates (`--coords`)

With `--coords hg19` or `--coords CHM13`, your BED is read in that build and the results are
reported in it (repeats are converted to GRCh38 internally; about 1% cannot be converted and are
listed in `skipped_repeats.tsv`). The reads themselves must still be aligned to GRCh38, or use
`--realign`.

Full formats: [docs/usage.md](docs/usage.md).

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

A depth-aware check keeps weak estimates at the repeat's usual range (only below ~25x; flag
`held_at_usual_range`; the unmoved estimate is in `est_units_unadjusted`) and widens the 90%
intervals for the sample's depth. `--no-depth-check` turns it off; see `docs/usage.md`.

A mismatch check compares each sample's read signals with the training data at the ~18,000 repeats
where everyone has the same length. A sample that differs (another lab, library or instrument) gets
the flag `sample_unlike_training` on every call and no PASS calls. It flagged all 12 other-platform
test datasets and none of the 52 test people; `--no-mismatch-check` turns it off.

## Limitations

- Combined length only; the two alleles are not reported separately.
- Reads must be aligned to GRCh38 (output coordinates can be hg19 or CHM13, see `--coords`).
  Versions of GRCh38 other than the 1000 Genomes analysis set are accepted but flagged; hg19 and
  CHM13 alignments need `--realign` (slow).
  Short reads only. Exome and targeted panels are refused.
- Sex chromosomes: the copies of X and Y are read from the data. For a sample with one X, chrX calls
  (outside the pseudoautosomal regions) are the length of that one copy; chrY calls are rough (no
  training data) and never PASS, and samples without a Y get no chrY calls.
- Depth below 15x is flagged (at 10x the intervals hold 92% overall but only 86-89% at repeats
  whose length varies between people). PCR-plus libraries (error +20%) and HiSeq X data (error +30-58%, intervals too
  narrow at variable repeats) are flagged (Test 2), as are Element AVITI and MGI/BGI DNBSEQ (error doubles or more, estimates run short), older HiSeq 2500 2x126 data (error almost 4x) and Ultima
  (not usable: error 4x, single-end). If your reference has ALT contigs (`_alt`), the reads must
  have been aligned ALT-aware (BWA given the reference's `.alt` file); otherwise calls near those
  regions are badly wrong. vntrlen checks this and flags those calls
  (`near_alt_not_alt_aware`). Other platforms and aligners are being tested ([VALIDATION.md](VALIDATION.md)); until then such samples are flagged.

## Build models for your own repeats

If you have long-read genotypes for at least 20 people (50+ recommended) with short-read data:

```bash
vntrlen build --samples sheet.tsv --bed my_repeats.bed --truth truth.tsv --name my_set --out build_report/
```

The new models are used automatically by `vntrlen genotype`. Details: [docs/usage.md](docs/usage.md).

## Data and credits

Models trained on 1000 Genomes high-coverage short reads (NYGC) and vamos long-read genotypes
(TRCompDB v3.0, Gu & Chaisson). Citation: in preparation.

## License

The vntrlen code is released under the [MIT License](LICENSE). The trained models were built from
open data that keeps its own terms: 1000 Genomes high-coverage sequencing (open access) and
TRCompDB (CC-BY-4.0, which asks that it be credited; see "Data and credits").

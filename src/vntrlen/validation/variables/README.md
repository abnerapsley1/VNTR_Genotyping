# One sequencing variable at a time — scripts and running record

Plan: `src/vntrlen/docs/variable_decomposition_plan.md` (approved section by section).
Large files: `src/vntrlen/validation/work/variables/<variable>/` (not in git).
Result tables: `src/VNTR_Benchmark/figures/variables_<variable>_*.tsv`.

## Read length (plan section 4)

Approved 2026-12-28: levels 126 / 100 / 75 bases; both arms; danbing-tk's fixed 20 test people first, then
all 52; vntrlen, danbing-tk and GangSTR.

### Files

| File | What |
|---|---|
| `read_length.py` | vntrlen side. `regions`: repeats +/- `_PAD` plus depth windows (identical to `data/Benchmark/cram_pi/regions.bed`). `align`: per person, region reads + mates, cut, re-aligned. `genotype`: vntrlen on every copy, then GangSTR, then the reads are deleted. |
| `read_length_tools.py` | GangSTR on the same copies; danbing-tk on the whole genome (alignment-free). |
| `fqroute.c` | One-pass FASTQ cutter / thinner (cut to N bases from the 3' end; keep read pairs by vntrlen's hash rule). Built to `work/variables/read_length/fqroute`. |
| `score_read_length.py` | Scoring (score_robustness.py + group_metrics.py), GC split, checks, control agreement. |

### How each copy is made

1. **Region reads.** `samtools view -P -M -L regions.bed` on the person's 1000 Genomes CRAM: every read
   overlapping the regions vntrlen reads, **plus its mate wherever it maps** (`--fetch-pairs`). Pairs stay complete.
2. **FASTQ.** Name-collated, primary records only (as `align.realign_sample`), one interleaved file.
3. **Cut.** `fqroute` keeps the first N bases of every read (the 3' end is removed): 126, 100, 75.
4. **Re-align.** `vntrlen.align._bwa_to_cram` — the code path of vntrlen's own `--realign`:
   BWA-MEM 0.7.19 `-K 100000000 -Y`, ALT-aware (`.alt` file), fixmate, sort, markdup, CRAM. Same reference.
5. **Copies (conditions).**

| Condition | What | Compared with |
|---|---|---|
| `orig` | region reads in their original alignment, current vntrlen | the package's test calls (region cut check) |
| `rl150` | the same read pairs re-aligned uncut (no-change control) | `orig` (re-align check) |
| `rl126`, `rl100`, `rl75` | arm (a): same read pairs, cut | `rl150` |
| `rl150_d126`, `_d100`, `_d75` | arm (b) twins: `rl150` with L/150 of its read pairs kept (hash, seed 1) = the same bases sequenced | arm (a) copy of the same L |

   vntrlen runs with its defaults (depth check and mismatch warning on), isolated `VNTRLEN_HOME`
   (`work/variables/read_length/home`). danbing-tk: the whole genome cut / thinned the same way; its
   no-change control is its original full run (danbing-tk does not align).

## Running record

- 2026-12-28 02:35 Pilot HG00099. Region reads + mates: 274.8 M primary reads; 7.18 M (2.6%) are mates
  outside the regions, fetched by `--fetch-pairs`; 134 k reads (0.05%) still lack a mate (their mate's
  primary record is not where the file says, e.g. only a supplementary piece is in the regions) and are
  dropped, the same for every copy. BWA: ~7 s per 100 Mb batch at 30 threads (~50 min for the 150 copy).

## Paused 2026-12-28 (user decision)

The user paused the real-read read-length test at ~03:40; it returns later in a "real reads" phase
(simulated reads come first). All processes were stopped.

- **Done:** scripts written (`read_length.py`, `read_length_tools.py`, `fqroute.c`, `score_read_length.py`);
  regions BED made (918 Mb, identical to `data/Benchmark/cram_pi/regions.bed`); pilot HG00099: region reads +
  mates extracted (numbers above) and the uncut (150) re-alignment ~85% through BWA.
- **Not done:** no copy was fully aligned or genotyped, so there is no control check and no result yet.
  danbing-tk had just started on HG00099 (stopped, partial output deleted). GangSTR and scoring never ran.
- **Deleted:** HG00099 region CRAM (5.5 GB), its FASTQ (8.8 GB, in memory) and the partial alignment;
  all took minutes to make.
- **Kept** in `src/vntrlen/validation/work/variables/read_length/` (209 MB): `regions.bed`, `fqroute` (built),
  `home/` (isolated VNTRLEN_HOME with the shipped models), `logs/`.
- **Timing measured:** BWA ~62 min for the 150-base copy of one person (30 threads, danbing-tk running
  alongside), so all four copies ~3-3.5 h per person: ~3 days for 20 people, ~7 more for the other 32.
  The plan's "1 day" was too low.
- **To resume:** build `fqroute` (`gcc -O2 -o ../work/variables/read_length/fqroute fqroute.c -lz`) if missing, then
  (vntrlen env on PATH) `python read_length.py align` and `python read_length.py genotype` side by side, and
  `python read_length_tools.py danbing` (vntr_benchmark env), then `python score_read_length.py`
  (vntr_analysis env). Check the control (`orig` vs `rl150`, in `variables_read_length_agreement.tsv`) on the
  first person before going on.

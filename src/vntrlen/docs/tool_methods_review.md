# How other short-read repeat tools cope with library differences, and what vntrlen should borrow

Written 2027-01-02.  Research only; no code was changed.  Sources are the tools' papers, documentation and
source code (GitHub, current main branch, read on 2027-01-02).  **[CHECK]** = not confirmed from a primary source.
The context is `variable_decomposition_plan.md` section 10a.

## Summary

- **No tool makes its signals fully library-proof.**  Most were built and tested on PCR-free data only and say
  so.  The best of them handle each library property in one of three ways:
  1. **Measure it in the sample and put it into the expected count.**  GangSTR, ScatTR, TREDPARSE and STRling
     each learn the sample's own fragment-length distribution.  ExpansionHunter measures read length, fragment
     length and depth at each repeat.
  2. **Measure a per-repeat bias in a reference panel from the same kind of library.**  danbing-tk, Parascopy
     and Mukamel 2021 do this.
  3. **Measure a per-person "noise level" on a fixed set of reliable repeats.**  popSTR does this for PCR
     slippage.
- **Our crossing-pair fix is already the same idea as the best published method.**  STRling builds the
  expected number of crossing pairs from the sample's own fragment-length distribution.
- **The strongest published evidence for the lab problem:**
  - danbing-tk found that its per-repeat read biases differ between sequencing projects, so they "prevent
    cross dataset comparisons".
  - Parascopy stays consistent between PCR-free and PCR libraries of the same 83 people (98.7% concordance,
    against 86.9% for CNVnator).  It does this by modelling depth separately for each GC level, per sample.
- **The three ideas that look most worth doing next** (after the crossing-pair fix):
  1. A per-sample "read loss in repeats" factor measured on repeats whose length barely varies between people.
     This addresses PCR, GC and errors together.
  2. Finding reads inside the repeat in a way that tolerates errors and uses base quality, as ExpansionHunter
     and ScatTR do.
  3. Converting the reads-inside count to base pairs using read length, as ExpansionHunter does.

## 1. What vntrlen does today (for comparison)

| Aspect | vntrlen now |
|---|---|
| Fragment length | Genome-wide median, MAD, p10 and p90 (`nuisance.py`).  The crossing-pair insert shift is measured against the genome median.  The crossing-pair count is adjusted by G_F(L): a test in section 10a, not yet inside vntrlen. |
| Read length | Measured (mode) and checked against the training range.  It does not enter any signal. |
| Depth | Each repeat is divided by its own 2 kb flank depth (MAPQ ≥ 20).  A sample-level depth is taken from 3,000 random 2 kb windows. |
| GC | The sample's GC coverage curve is measured.  `gccorrect.py` (off by default) rescales depth signals; it made accuracy worse (VALIDATION.md Test 4). |
| PCR | Reads flagged as duplicates are skipped.  Nothing else. |
| Errors / reads inside | A read counts as inside the repeat if ≥ 80% of its 5-mers are motif 5-mers.  Base quality is not used. |
| Mapping quality | Depth is split into MAPQ tiers 0/1/20/60, plus the MAPQ-0 share.  Known problem regions (alt contigs) are flagged. |
| Sex chromosomes | chrX copies and chrY presence are inferred from depth; calls are halved for one-copy samples (`conditions.py`, `depthcheck.py`). |
| Reference bias | Reads aligned to GRCh38 only; nothing specific. |
| Sample check | The sample's depth, fragment median, read length, MAPQ-0 share, GC ratio, aligner and sequencer are compared with the training range; samples outside it get a LOW_CONF flag (`conditions.py`). |

## 2. The tools, aspect by aspect

In-repeat read = a read made entirely of repeat (IRR, FRR).  Crossing pair = a read pair with one mate on each
side of the repeat (the tools call it "spanning").  "n/m" = not modelled.

| Tool | 1 Fragment length | 2 Read length | 3 Depth normalisation | 4 GC | 5 PCR / stutter / dups | 6 Errors, in-repeat detection | 7 MAPQ / misplaced reads | 8 Sex | 9 Reference bias | 10 Other per-sample values | Robustness reported |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **ExpansionHunter** v2–v5 [1,2] | Mean fragment per repeat, from pairs in the flanks; used in the pair likelihood (number of possible start positions = allele + fragment + 1) | Mean per repeat; size = r + IRR·r/depth | Local: from read starts in the 1 kb flanks | n/m ("use PCR-free") | Stutter is a fixed geometric model (v2); PCR-free only; no duplicate check found [CHECK] | Weighted purity ≥ 0.9: match +1, mismatch at Q ≤ 20 +0.5, other mismatch −1 | Realigned to a locus graph; "off-target regions" collect misplaced IRR pairs (29 for C9orf72) | `--sex` | Graph realignment | — | 100 and 150 bp PCR-free data.  PCR libraries: FMR1 wrong in 11 of 12 [1] |
| **ExpansionHunter Denovo** [3] | n/m | Stored, not used | Genome-wide; counts rescaled to 40× | n/m | n/m | Weighted purity ≥ 0.9 | IRR MAPQ < 40; anchor mate MAPQ ≥ 50 | n/m | n/m | The cohort is the reference (case–control, outliers) | PCR-free only |
| **DRAGEN repeat genotyper** [4] | As ExpansionHunter [CHECK] | ≥ 2×100 bp required | As ExpansionHunter | n/m | Requires PCR-free; DRAGstr (small-variant caller) fits per-sample stutter by period × length [5] | Min base quality 20 | As ExpansionHunter | `--sample-sex` | Graph | — | Requires PCR-free, 30× recommended |
| **GangSTR** [6] | **Per-sample histogram** of proper pairs (cap 4× median, smoothed); used in crossing-pair, anchored and class-frequency likelihoods | Auto-detected; in every class's geometry | 100 windows of 5 kb away from repeats; IRR ~ Poisson(cov·(L−r)/(2r)) | Optional: coverage in 10 GC bins from 1 kb windows; each repeat uses its own GC bin | Fixed stutter (0.05 / 0.05 / 0.9) | Smith–Waterman realignment, score ≥ 75% | Optional off-target rescue | `--samp-sex` | Realigned to each candidate | Bootstrap | Simulation: "mostly consistent across mean fragment lengths"; better with longer reads |
| **TREDPARSE** [7] | **Local background**: non-crossing pairs within ±10 kb, smoothed; crossing pairs scored as a shift of that background | Bounds read classes | ±1 kb local depth | Via stutter model | lobSTR stutter model; duplicates dropped | Realignment | Rescues unmapped mates | Inferred from chrY depth | Realignment | — | Failed at 7× |
| **STRetch** [8] | n/m | n/m (fitted at 150 bp) | Genome-wide median; log2(100·(n+1)/depth) | n/m | n/m; PCR-free controls | Aligner only | **Decoy contigs** of pure repeat (501) catch misplaced reads | n/m | n/m | Per-repeat median and spread from controls "of matching library type" | PCR-free only |
| **STRling** [9] | Per-sample histogram; **expected crossing pairs = Σ over nearby reads of P(fragment long enough)**; reports observed/expected | n/m (fitted to one simulation) | Local, MAPQ ≥ 40, no duplicates | n/m | Duplicates dropped | One k-mer covers ≥ 80% of the read | Anchors MAPQ > 40; "sink" regions | n/m | Reference-free discovery | — | No platform test; sizing limited beyond fragment length |
| **HipSTR** [10] | n/m (mate ≤ 1 kb) | Only reads that cross the whole repeat (repeat < 100 bp) | Not used | n/m | **Stutter learned per repeat across all samples by EM**; duplicates removed per library | Base qualities in alignment model | Drops reads with equally good alternative placements | `--haploid-chrs` | Haplotype realignment | — | [CHECK] |
| **lobSTR** [11] | n/m | Crossing reads only | n/m | GC is a stutter covariate | **Stutter model trained on the user's own BAM** (male chrX); separate PCR-free and PCR models shipped | Own aligner | — | `--haploid` | Drops reads > 50 bp from reference | — | PCR-free cut stutter > 4-fold [12] |
| **popSTR / popSTR2** [13,14] | n/m | Repeat ≤ ~½ read | n/m | n/m | **Per-person slippage rate** s, estimated on a fixed set of 8,779 reliable repeats; added to each repeat's own rate | Per-read quality (flank alignment, fraction of bases ≥ Q20, purity) | Mate rescue | Autosomes only | — | Per-person slippage | 99.8% trio consistency |
| **ConSTRain** [15] | n/m | Crossing reads only | Reads per copy; cut-offs from each sample's own 2.5–97.5% range | n/m | No stutter; duplicates dropped | n/m | n/m | **Copy number per chromosome or region** | n/m | — | 64–74% agreement between two Illumina machines (banana) |
| **EnsembleTR** [16] | — | — | — | — | — | — | — | — | — | Merges ExpansionHunter, GangSTR, HipSTR and adVNTR calls by their confidence scores | No batch correction found [CHECK] |
| **Tandem-genotypes** [17] | Long reads only; not applicable.  Its aligner learns each dataset's error rates (`last-train`). | | | | | | | | | | |
| **ScatTR** [18] | **Per-sample distribution** (100 random regions, MAPQ ≥ 60); every pair placed on a decoy of the candidate length is scored against it | Enters the start estimate IRR·L/(depth+L−1) | Per-sample depth distribution, 100 regions | n/m | n/m | Weighted purity ≥ 0.9 (as ExpansionHunter); read error term | IRRs searched genome-wide among MAPQ ≤ 40 reads | Diploid | Decoy per candidate length | Bootstrap | Stable up to 16× the normal error rate (simulated) |
| **adVNTR / code-adVNTR** [19,20] | Only a 1 kb cap | Sets HMM size; short reads dropped | User gives coverage ("PCR-free") | Code exists, not used | "PCR-free data" | Profile HMM; emission error re-estimated per platform | MAPQ 0 allowed; unmapped reads recruited | `--haploid` | HMM | — | [CHECK] |
| **VNTRseek** [21] | n/m | Fixed 150; repeat must fit inside a read | n/m | n/m | Duplicates kept | ≤ 8 errors per flank | — | Ploidy 2 | — | — | — |
| **danbing-tk** [22,23] | n/m | k-mer thresholds | **397 repeat-free unique regions** | n/m (listed as residual error) | n/m | ≤ 2 edits per read | Pangenome graph recovers reads GRCh38 loses | Diploid | Pangenome graph | **Per-repeat bias** = observed / expected, from truth samples **in the same sequencing run**; new sample uses the most similar truth sample | Biases separate by project (1000 Genomes vs GTEx); accuracy 0.82 vs 0.75 for plain depth |
| **Mukamel 2021** read-depth VNTRs [24] | n/m | n/m | **Each person divided by the mean of their 300 most similar people** (similarity = coverage pattern over batch-sensitive 1 kb windows) | Absorbed by the neighbour matching | n/m | All MAPQ counted | Drops repeats whose depth tracks the flank (hidden CNVs) | Autosomes [CHECK] | — | Nearest-neighbour scaling | Noise variance roughly halved; ~1 unit RMSE vs long reads (LPA) |
| **Course 2020/2021** [25,26] | n/m | n/m | Three fixed 100 kb windows | n/m | Warn that PCR libraries make GC-extreme VNTRs unreliable | — | — | — | — | — | R² vs long reads per locus |
| **VNtyper** [27] | n/m | n/m | Optional length model: array / flank depth or core / invariant-region depth | n/m | Duplicates removed; duplication rate ≤ 0.1 required | k-mer assembly (Kestrel) | — | — | — | — | Region definitions must match (GRCh37 vs GRCh38 changes ratios 4.3×) |
| **PanGenie** [28] / **vg** [29] | n/m | k-mers | Genome-wide k-mer coverage (Poisson) | n/m | n/m | Unique k-mers | Graph | — | Graph | — | PCR-free 1000 Genomes, 5–30× |
| **Parascopy** [30] | Mate distance option | Recorded | ~90k 100 bp unique windows | **Per-sample depth model for each GC %** (smoothed mean and spread) | — | Windows dropped if > 10% reads have low MAPQ, clipping or odd pairs | Paralog-aware | `--ploidy` | — | Per-window scale learned across samples | **PCR-free vs PCR on 83 people: 98.7% concordance (CNVnator 86.9%, QuicK-mer2 74.9%)** |
| **CNVnator / CNVpytor** [31,32] | Fragment-GC function present but switched off | — | Genome-wide per bin | Per-bin GC curve; separate curve for sex chromosomes | — | — | MAPQ-0 share used as a filter | Separate X/Y curves | — | — | — |
| **QuicK-mer2** [33] | — | — | Control regions with no known CNV | Per-sample GC curve using the GC of a **400 bp window** around each k-mer | Duplicates removed | Unique 30-mers | — | chrX doubled in males | — | — | 74.9% PCR/PCR-free concordance [30] |
| **mosdepth** [34] | Optional fragment mode | — | None (raw depth) | None | Duplicates excluded by default | — | MAPQ filter option | — | — | — | — |
| **DRAGEN CNV** [35] | — | — | Self-normalisation or a panel of ≥ 50 normals (sex-matched) | On by default, 25 GC bins | — | — | MAPQ ≥ 3 | Sex-matched panel | — | Sample-vs-panel correlation ≥ 0.90 as a check | — |
| **Benjamini & Speed 2012** [36] | GC of the **whole fragment** predicts coverage best | — | — | Expected count by fragment GC and fragment length, per sample | The effect comes from PCR | — | — | — | — | — | — |
| **TelSeq / TelomereHunter** [37,38] | — | — | **Repeat reads divided by reads of the same GC** (48–52%) | GC-matched denominator | — | — | — | — | — | — | TelomereHunter r = 0.94 vs qPCR |

Also checked: STRipy (a wrapper around ExpansionHunter [39]), Dante (learns stutter after user correction; a
linear "read-drop" for longer alleles [40]), TRTools qcSTR (plots call minus reference vs reference length, a
reference-bias check by sample [41]), and searchSTR (2025; methods not accessible [CHECK]).  No deep-learning
short-read length estimator was found; adVNTR-NN uses a network only to pick reads [42].  No 2022–2026 paper on
harmonising short-read VNTR/STR lengths across platforms was found.

## 3. Ideas for vntrlen, ranked

Ranking weighs expected gain across libraries against effort.  "Problems" uses our list: **F** fragment length,
**R** read length, **P** PCR read loss in repeats, **G** GC, **E** errors, **Long** repeats ≥ 700 bp where
crossing pairs vanish.

**Already doing:**
- depth divided by the repeat's own flank (as ExpansionHunter, VNtyper);
- MAPQ tiers (Parascopy, STRling);
- duplicates dropped (HipSTR, STRling, ConSTRain);
- chrX/chrY copies inferred from depth (TREDPARSE, ConSTRain);
- a sample-vs-training range check (DRAGEN's panel check);
- a per-sample GC curve (GangSTR, CNVnator), but only as an experimental rescaling that hurt;
- **in progress:** the expected crossing-pair count from the sample's fragment histogram (STRling, GangSTR, ScatTR).

### 1. Finish the crossing-pair fix the way STRling does it (in progress)
- **Signal:** `n_spanning_norm`.
- **Change:**
  - Keep the full fragment histogram in the sample check (10a next step (a)).
  - Compute the expected count from the actual reads beside the repeat, as STRling does [9]: for each read, the
    chance its fragment is long enough to cross.  This replaces a flank depth × G_F(L*) built on a panel-average
    length L*.
  - Give the model observed ÷ expected (or the count converted to the training histogram), and retrain
    (10a step (b)).
- **Why it carries across libraries:** the fragment-length effect is divided out by construction, so only the
  repeat length is left in the signal.
- **Effort:** low–medium.
- **Problems:** F (also the crossing-pair part of PCR-plus, whose fragments are shorter).

### 2. Measure the crossing pairs' lengths against the sample's own fragment distribution
- **Signal:** `spanning_tlen_shift`, `_p10`, `_p90`, `_mad`, `pa_*`.
- **Change:**
  - Today the shift is measured from the genome-wide median.
  - TREDPARSE [7] compares crossing pairs with the non-crossing pairs within ±10 kb.  GangSTR [6] and
    ScatTR [18] score each pair against the sample's histogram.
  - For us, express each crossing pair's length as a position (quantile) in the sample's own histogram, then map
    it to the same quantile of the training histogram before computing these features.
- **Why:** a library with a wider or shifted fragment spread then produces the same features for the same
  repeat.  Section 10a found these features still differ in the Element long-insert library.
- **Effort:** low–medium.
- **Problems:** F.

### 3. A per-sample "read loss in repeats" factor from repeats that barely vary
- **Signals:** `irr_count_norm`, `array_depth_d20_norm`, `depth_ratio_*`, `anchored_irr_count_norm`.
- **Change:**
  - Build a fixed kernel of repeats whose length is nearly the same in everyone (stable repeats; we already
    identify these), grouped by GC and motif size.
  - In each new sample, measure observed ÷ training-average reads-inside and depth at that kernel.
  - Divide the repeat's signals by the factor for its group, or give the factor to the model.
- **Precedents:**
  - popSTR estimates a per-person slippage rate on a fixed kernel of reliable repeats [13,14].
  - danbing-tk's current code scales each sample by observed ÷ expected counts of "invariant k-mers" [23].
  - Parascopy learns per-GC expected depth per sample [30].
- **Why:** PCR-plus loses ~4–7% of reads inside repeats (section 6/10a step 1b), and vntrlen tolerates only about
  5% signal error.  A factor measured on repeats of similar GC and motif in the same sample cancels that loss
  whatever its cause (PCR, GC, chemistry).  It also needs no truth data.
- **Effort:** medium.  Choose the kernel, define groups, and store the training values; then retrain, or apply
  on top of the shipped models first as a test.
- **Problems:** P, G, E (partly).

### 4. Find reads inside the repeat with an error-tolerant, quality-aware rule
- **Signals:** `irr_count*`, `anchored_irr_count*`, `partial_repeat_*`, motif-content features.
- **Change:**
  - Today a read needs ≥ 80% of its 5-mers to be exact motif 5-mers, so one base error removes up to five k-mers.
  - Switch to ExpansionHunter's weighted purity [1]: align the read to the motif period; a mismatch at base
    quality ≤ 20 costs little; call the read inside if the score is ≥ 0.9.
  - ScatTR and ExpansionHunter Denovo use the same rule [3,18].
- **Why:** platforms with 3–4.5× more errors (Element, section 8) lose fewer in-repeat reads, and low-quality
  bases stop counting against a read.
- **Effort:** low (one function in `signals.py`), plus re-extracting features and retraining.
- **Problems:** E, and P partly.

### 5. Put read length into the reads-inside signal
- **Signals:** `irr_count_norm`, `anchored_irr_count_norm`, `partial_repeat_*`.
- **Change:**
  - A read of length r fits inside a repeat of length L at only L − r + 1 positions.  The expected in-repeat
    count is about depth × (L − r)/r per copy (GangSTR [6], TREDPARSE [7]).
  - Equivalently, ExpansionHunter's size = r + IRR·r/depth [1]; ScatTR uses IRR·L/(depth + L − 1) [18].
  - Add a feature already in base pairs, L_irr = r + IRR·r/(flank depth/2), or convert the count to the training
    read length.
- **Why:** 100 or 250 bp reads currently give counts on a different scale for the same repeat.
- **Effort:** low.
- **Problems:** R.

### 6. GC: use a matched denominator, not a genome curve on 2 kb windows
- **Signals:** depth and reads-inside features.
- **Why the current correction may have failed:** `gccorrect.py` uses 2 kb windows and clamps GC at 27.5–62.5%.
- **What the literature supports:**
  - Coverage follows the GC of the whole fragment [36]; QuicK-mer2 uses a 400 bp window [33].
  - Many VNTRs are above 65% GC.
  - Parascopy's per-GC model, not a single smooth curve, is what held up between PCR-free and PCR [30].
  - TelSeq and TelomereHunter divide repeat reads by reads of the same GC [37,38].
- **Change:** build each sample's depth for each GC level from fragment-sized windows, covering 20–80% GC, and
  divide by the value at the repeat's own GC (GangSTR `--model-gc-coverage` [6]).
- **Overlap with idea 3:** idea 3 does much the same using repeat sequence, so try idea 3 first and keep this as
  the fallback for GC levels the kernel does not cover.
- **Effort:** medium.
- **Problems:** G, P.

### 7. Per-repeat correction learned per library type, using truth people
- **Signals:** all depth and count features.
- **Change:**
  - danbing-tk learns, per repeat, observed ÷ expected from truth samples sequenced in the same project [22].
  - We could do this for a library type (e.g. PCR-plus, Element) from the GIAB people with long-read truth that
    we already have in those libraries, and pick the correction set by similarity of sample profiles (danbing-tk
    r²; Mukamel's nearest neighbours [24]).
- **Why:** it captures repeat-specific effects that a per-sample factor (idea 3) misses.
- **Cost:** it needs truth people for each library type, and with only two (HG002, HG005) each repeat's
  factor would be noisy.  danbing-tk found the factors do not carry over between projects.
- **Effort:** medium–high.
- **Problems:** P, G, E.

### 8. Long repeats (≥ 700 bp): stop relying on crossing pairs; count both-mates-inside pairs and misplaced reads
- **Signals:** crossing-pair features (drop or mark as missing above ~700 bp panel length; 10a step (c)).
- **New counts:**
  - pairs whose two mates are both inside the repeat;
  - in-repeat reads whose mate is anchored in the flank, found wherever they were aligned.
- **Precedents:**
  - ExpansionHunter counts IRR pairs and collects them from known "off-target" regions [1].
  - STRetch adds pure-repeat decoy contigs [8].
  - ScatTR searches all low-MAPQ reads [18].
  - STRling counts unplaced pairs [9].
  - This is the deferred mate-rescue idea.
- **Why:** above the fragment length only in-repeat evidence grows with length.  Reads that are placed
  elsewhere differ by aligner and read length, so recovering them makes counts less aligner-dependent.
- **Effort:** medium–high.  It needs a per-motif list of where misplaced reads land, built from the training
  people.
- **Problems:** Long, R, partly P.

### 9. Extend the sample check with the new sample-level values
- **Change:** add the fragment histogram distance to training, the idea-3 read-loss factors, and an error rate
  (e.g. mismatch rate in ordinary windows, like `last-train` [17] or DRAGstr [5]) to `conditions.py`.
  - Optionally add DRAGEN's "correlation with the panel ≥ 0.90" check on the coverage pattern [35].
- **Why:** this does not make the signals library-proof, but it tells users when a correction was large.
- **Effort:** low.
- **Problems:** all (reporting only).

**Not worth copying:**
- Fixed stutter models (ExpansionHunter, GangSTR).
- Single regression fits from one simulation (STRetch, STRling).
- Cohort z-scores (STRetch, ExpansionHunter Denovo).  They work only within a cohort and need matching controls.
- Stutter models for reads that cover the whole repeat (HipSTR, lobSTR).  vntrlen's repeats are mostly longer
  than a read.

## References

1. Dolzhenko et al. 2017, Genome Res 27:1895, ExpansionHunter. doi:10.1101/gr.225672.117; code github.com/Illumina/ExpansionHunter (`ehunter/core/LocusStats.cpp`, `genotyping/FragLogliks.cpp`, `locus/IrrPairFinder.hh`).
2. Dolzhenko et al. 2019, Bioinformatics 35:4754, ExpansionHunter v3. doi:10.1093/bioinformatics/btz431
3. Dolzhenko et al. 2020, Genome Biol 21:102, ExpansionHunter Denovo. doi:10.1186/s13059-020-02017-z; github.com/Illumina/ExpansionHunterDenovo
4. Illumina DRAGEN v4.5 repeat expansion detection. https://help.bioinsight.illumina.com/dragen/dragen-v4.5/product-guides/dragen-v4.5/dragen-dna-pipeline/repeat-expansions
5. GATK CalibrateDragstrModel. https://gatk.broadinstitute.org/hc/en-us/articles/9570531065115-CalibrateDragstrModel (DRAGEN internals [CHECK])
6. Mousavi et al. 2019, NAR 47:e90, GangSTR. doi:10.1093/nar/gkz501; github.com/gymreklab/GangSTR (`src/bam_info_extract.cpp`, `src/genotyper.cpp`, `src/frr_class.cpp`)
7. Tang et al. 2017, Am J Hum Genet 101:700, TREDPARSE. doi:10.1016/j.ajhg.2017.09.013; github.com/humanlongevity/tredparse
8. Dashnow et al. 2018, Genome Biol 19:121, STRetch. doi:10.1186/s13059-018-1505-2; github.com/Oshlack/STRetch
9. Dashnow et al. 2022, Genome Biol 23:257, STRling. doi:10.1186/s13059-022-02826-4; github.com/quinlan-lab/STRling (`spanning.nim`, `genotyper.nim`)
10. Willems et al. 2017, Nat Methods 14:590, HipSTR. doi:10.1038/nmeth.4267; github.com/tfwillems/HipSTR
11. Gymrek et al. 2012, Genome Res 22:1154, lobSTR. doi:10.1101/gr.135780.111; github.com/mgymrek/lobstr-code
12. Gymrek et al. 2016, bioRxiv, PCR-free and STR stutter. doi:10.1101/043448
13. Kristmundsdottir et al. 2017, Bioinformatics 33:4041, popSTR. doi:10.1093/bioinformatics/btw568
14. Kristmundsdottir et al. 2020, Bioinformatics 36:2269, popSTR2. doi:10.1093/bioinformatics/btz913; github.com/DecodeGenetics/popSTR (`computePnSlippage.cpp`)
15. Verbiest et al. 2025, Commun Biol, ConSTRain. doi:10.1038/s42003-025-08837-8; github.com/acg-team/ConSTRain
16. Ziaei Jam et al. 2023, Nat Commun, EnsembleTR. doi:10.1038/s41467-023-42278-3
17. Mitsuhashi et al. 2019, Genome Biol 20:58, Tandem-genotypes. doi:10.1186/s13059-019-1667-6
18. ScatTR, Genome Res 2025. doi:10.1101/gr.280563.125; github.com/rashidalabri/ScatTR
19. Bakhtiari et al. 2018, Genome Res 28:1709, adVNTR. doi:10.1101/gr.235119.118
20. Park et al. 2022, iScience, code-adVNTR. doi:10.1016/j.isci.2022.104785
21. Gelfand et al. 2014, PLoS One, VNTRseek. doi:10.1371/journal.pone.0095088 [CHECK doi]; github.com/Benson-Genomics-Lab/vntrseek
22. Lu et al. 2021, Nat Commun, danbing-tk. doi:10.1038/s41467-021-24378-0
23. Lu et al. 2023, Genome Res, pangenome VNTR genotyping. doi:10.1101/gr.276768.122; github.com/ChaissonLab/danbing-tk (`src/pred.h`)
24. Mukamel et al. 2021, Science 373:1499, protein-coding repeat variation. doi:10.1126/science.abg8289 (Supplementary Text 2).  Mukamel et al. 2023, Cell, doi:10.1016/j.cell.2023.07.002 (methods not read [CHECK]).
25. Course et al. 2020, Am J Hum Genet, WDR7 VNTR. doi:10.1016/j.ajhg.2020.07.004
26. Course et al. 2021, Genome Res. doi:10.1101/gr.275560.121
27. Saei et al. 2023, iScience, VNtyper. doi:10.1016/j.isci.2023.107171; VNtyper 2 medRxiv 2026 [CHECK]
28. Ebler et al. 2022, Nat Genet 54:518, PanGenie. doi:10.1038/s41588-022-01043-w
29. Sirén et al. 2021, Science 374:abg8871, vg Giraffe. doi:10.1126/science.abg8871
30. Prodanov & Bansal 2022, Nat Commun, Parascopy. doi:10.1038/s41467-022-30930-3; github.com/tprodanov/parascopy (`src/parascopy/depth.py`)
31. Abyzov et al. 2011, Genome Res 21:974, CNVnator. doi:10.1101/gr.114876.110
32. Suvakov et al. 2021, GigaScience 10:giab074, CNVpytor. doi:10.1093/gigascience/giab074 [CHECK GC details]
33. Shen & Kidd 2020, Genes 11:141, QuicK-mer2. doi:10.3390/genes11020141
34. Pedersen & Quinlan 2018, Bioinformatics 34:867, mosdepth. doi:10.1093/bioinformatics/btx699
35. Illumina DRAGEN CNV documentation (v4.3–4.5). https://help.dragen.illumina.com
36. Benjamini & Speed 2012, NAR 40:e72, GC bias in sequencing. doi:10.1093/nar/gks001 [CHECK details]
37. Ding et al. 2014, NAR 42:e75, TelSeq. doi:10.1093/nar/gku181
38. Feuerbach et al. 2019, BMC Bioinformatics, TelomereHunter. doi:10.1186/s12859-019-2851-0
39. Halman et al. 2022, Hum Mutat, STRipy. doi:10.1002/humu.24382
40. Budiš et al. 2019, Bioinformatics, Dante. doi:10.1093/bioinformatics/bty791
41. Mousavi et al. 2021, Bioinformatics, TRTools. doi:10.1093/bioinformatics/btaa736
42. Bakhtiari et al. 2021, Nat Commun, adVNTR-NN. doi:10.1038/s41467-021-22206-z

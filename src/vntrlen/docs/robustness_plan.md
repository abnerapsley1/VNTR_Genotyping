# Robustness across depths, platforms and labs: problem, evidence, plan

Working record started 2026-12-22. Update as the work proceeds.
Results tables: `src/VNTR_Benchmark/figures/robustness_by_group.tsv` (all three tools, by bp spread group);
per-condition vntrlen scores under `src/vntrlen/validation/work/*/scores.tsv`; see also VALIDATION.md.

## 1. The problem

Short reads (~150 bp) cannot span most VNTRs, so every short-read tool infers length indirectly from how many
reads (or k-mers) fall in the repeat relative to the surrounding DNA. vntrlen learned, repeat by repeat, how
those signals map to length from 212 people sequenced one way (1000 Genomes NYGC: NovaSeq 6000, PCR-free,
2x150, 30-60x, BWA-MEM ALT-aware). The hidden assumption is that a signal means the same length in a new sample.
That fails in two different ways:

1. **Noise (lower depth).** Fewer reads make the signals noisier. The model learned at high depth, where small
   differences are real, so at low depth it reacts to chance.
2. **Shift (other lab / platform / library).** PCR, GC bias, read length, error profile and fragment size change
   how many reads land in a repeat, so the same length gives a systematically different signal. Seen as extra
   scatter plus a consistent underestimate of long repeats on Element (E), MGI (F) and Ultima (D) of ~10-30%
   (mean log ratio at >=1000 bp: E -0.22, F -0.32, D -0.28; HiSeq X PCR-free A2 +0.07).

Stable repeats look worst because guessing the usual length is almost always right there; any move away from it
(from noise or shift) is usually wrong, so the score drops below "guessing" fast. Long, variable repeats hold up.

## 2. Evidence so far (improvement over guessing the training average; calls all three tools made)

Depth (vntrlen and GangSTR: 52 test people; danbing-tk bias-corrected: fixed random 20):

| Depth | vntrlen 0 bp | vntrlen 1-24 | vntrlen >=1000 | vntrlen all | danbing 0 bp | danbing all | GangSTR all |
|---|---|---|---|---|---|---|---|
| Full | 0.29 | 0.30 | 0.71 | 0.55 | -2.9 | 0.18 | -9.7 |
| 20x | 0.01 | 0.17 | 0.64 | 0.44 | -3.8 | 0.07 | -9.6 |
| 15x | -0.17 | 0.11 | 0.59 | 0.37 | -4.5 | -0.01 | -9.6 |
| 10x | -0.47 | -0.01 | 0.51 | 0.26 | -5.5 | -0.16 | -9.7 |
| 5x | -1.08 | -0.19 | 0.41 | 0.05 | -8.8 | -0.57 | -10.2 |

Platforms (all repeats; partial): A0 HG002 NovaSeq PCR-free 0.35 / 0.06 / -11.6 (vntrlen / danbing / GangSTR);
C0 HG005 0.36 / 0.03 / -11.5; A1 HG002 NovaSeq PCR-plus 0.17 / -0.02 / -9.1. GangSTR makes no calls on Ultima (D)
with default settings (single-end, variable read length; needs read length and fragment size by hand).

Conclusion so far: the drop is shared by all three tools (a limit of short-read length inference), vntrlen is
the most robust of the three, and vntrlen's below-guessing results are concentrated at stable repeats.

## 3. What has been tried

- **Self-calibration on final estimates** (`src/VNTR_AbsoluteGenotyping/analyses/self_calibration/`,
  commit 6d1dc29): per-sample correction learned at stable repeats. No effect (changes <= ~0.01), because at
  stable repeats the estimates equal the usual length in 92-98% of calls and so carry no information about the
  sample's bias. Any self-calibration has to work on the read signals, before the model.

## 4. Ideas (bird's-eye), and suggested order

| # | Idea | Targets | Effort |
|---|---|---|---|
| 1 | Depth-aware caution: at stable repeats keep the usual length unless the evidence is strong, bar rising as depth falls; widen intervals at low depth | noise | small |
| 2 | Per-sample self-calibration of the read signals, using stable repeats as built-in rulers (by GC, motif length) | shift | medium; needs a signal dump option; 8 saved platform region CRAMs in `src/vntrlen/validation/work/platform/reads/keep/` |
| 3 | Train for variety: thinned / perturbed copies of the training data | both | large (retrain) |
| 4 | Favour signals that survive changes (GC-matched ratios); drop fragile ones (fragment size, read-length dependent) | shift | medium; pairs with drop-one-signal test |
| 5 | Cohort-level calibration when a user runs many samples from one platform (build-your-own models, untested off-platform) | shift | small-medium |
| 6 | Warning when a sample does not match the training data (how shifted it looks at stable repeats) | honesty | small; nearly free with 2 |

Order agreed in discussion: 1 and 6 first, then 2, then 3/4 if needed.
Trade-off to keep in view: caution at stable repeats lowers the catch rate for rare unusual people
(currently ~22% at 0 bp, ~17% at 1-24 bp at full depth; see `analyses/stable_repeat_outliers/`).

## 5. Idea 1 design notes

See section 6 (to be filled as decisions are made).

## 6. Decisions log

- 2026-12-22: start with idea 1; design discussed (choices pending).
- 2026-12-22 idea 1 choices: (1b) apply to all repeats using the training 5th-95th percentile range, pulling
  weak-evidence estimates back to the nearest edge; (3a) sample-wide depth; (4a) tune on the 26 people of the
  90% prediction-interval group, thinned (repeat regions fetched from the 1000 Genomes server); (5a) "equal false
  alarms": the bar at each depth keeps false moves away from the usual range at the full-depth rate; (6a) apply at
  full depth too, capped so the catch rate for unusual people does not drop. (2) evidence test: pending.
- 2026-12-22 (later): (2b) evidence test = hold at the usual range unless the call's depth-widened 90%
  interval excludes it. Steps A-C, F-G approved; step E approved. User priority: accurate calls for the
  majority matter more than catching rare unusual people (bears on 5a/6a: proposed switching to "best overall
  accuracy at each depth" and dropping the full-depth catch-rate cap; awaiting confirmation).
  Step A started: src/vntrlen/validation/fetch_pi_regions.py -> data/Benchmark/cram_pi/ (AWS mirror, full CRAM
  downloaded, cut to repeats + depth windows (918 Mb), full file deleted; 2 at a time).
- 2026-12-22: confirmed: step E picks, at each depth, the dial setting with the most accurate calls overall
  (replaces 5a); the check also applies at full depth with no catch-rate cap (replaces 6a). Catch rate for
  unusual people is still reported at every depth.
- 2026-12-22 exploratory look (test people, NOT for tuning; src/VNTR_AbsoluteGenotyping/analyses/depth_check/):
  pulling weak-evidence calls back into the training P5-P95 range helps at every depth, most at stable repeats
  and low depth (all vntrlen calls, improvement off -> best: 0 bp full 0.18 -> 0.28, 15x -0.10 -> 0.25,
  5x -0.99 -> 0.21; all repeats 5x 0.09 -> 0.20, 10x 0.30 -> 0.34). The accuracy curve is flat beyond a dial of
  ~0.3, where nearly every call outside the range is pulled back and the catch rate for unusual people falls to
  ~0. Proposed tie-break for step E: the least cautious dial within 0.01 of the best accuracy.
- 2026-12-23 step D done (`src/VNTR_AbsoluteGenotyping/analyses/depth_check/step_d_shifts.py`,
  `results/step_d_shifts.tsv`). All 26 interval-group people run at full, 20x, 15x, 10x, 5x (1.52M calls each).
  Full depth reproduces the shipped interval shifts exactly (every group). With the shipped shifts, the 90%
  intervals hold at full and 20x but cover too little at lower depth, most at the variable repeats
  (5x: 79-85% for 2-99 unit spread, 81% for >=100). Re-calibrating at each depth brings every group back to
  90-91% by widening the intervals a little (5x, >=100 group: median width 105 -> 152 units). The 0-spread group
  sits at the floor of the shift grid (-0.5) at every depth and still covers 95-98%, so its intervals are
  already as narrow as the rule allows. These per-depth shifts feed step E.
- 2026-12-23 steps E-G done (VALIDATION.md, "Depth-aware check, steps E-G"). Dials chosen on the 26
  interval-group people: full off, 20x off, 15x -0.1, 10x 0.0, 5x 0.6. Implemented in vntrlen
  (vntrlen/depthcheck.py; nearest tuned depth on a log scale; columns est_units_unadjusted and
  held_at_usual, flag held_at_usual_range; `--no-depth-check`). 52 test people, improvement all calls
  off -> on: full 0.53 = 0.53, 20x 0.44 = 0.44, 15x 0.39 -> 0.40, 10x 0.30 -> 0.32, 5x 0.09 -> 0.19
  (5x: 0 bp -1.00 -> -0.02, 1-24 -0.37 -> -0.06). Interval coverage back to ~94% at every depth.
  Costs: unusual people caught at 5x 22% -> 1%, at 10x about halved; correlation dips slightly.
  Open: the 0-bp repeats at 10-20x are not helped, because the tie-break stays below the dial (~0.5)
  where their intervals (calibrated at the narrowest shift) start to overlap the usual range. Options for
  the user: a separate dial for that interval group, or a smaller tie-break margin. Bundle re-release
  with depth_check.json inside needs approval (vntrlen reads the package copy meanwhile).
- 2026-12-23 separate dial for stable repeats (user chose option 1; VALIDATION.md, "step E2/G2").
  Stable = (P95 - P5) x bp per unit < 25 bp (matches the paper's 0 and 1-24 groups at 97% of repeats).
  Stable dials chosen on the 26 interval-group people: full 0.5, 20x 0.5, 15x 0.6, 10x 0.8, 5x 1.2; other
  repeats keep their dial. Settings file version 2 (`dial_stable`, `stable_max_bp`). 52 test people,
  previous -> new: 0 bp full 0.24 -> 0.28, 20x 0.02 -> 0.18, 15x -0.11 -> 0.21, 10x -0.37 -> 0.20,
  5x -0.02 -> 0.17; 1-24 bp 10x -0.06 -> 0.08; all calls 10x 0.325 -> 0.335; groups >= 100 bp unchanged.
  Costs: stable repeats are now held at full depth too (0.4% of full-depth calls change); within-repeat
  correlation at 0 bp roughly halves (full 0.22 -> 0.11); unusual people caught at stable repeats fall
  sharply (full depth 1-24 bp 2,749 -> 658). Note: commit 2462bd8 had dropped the step D and E-G sections
  from VALIDATION.md; restored from 5351788.
- 2026-12-23 (user, option 2): **no holding at full depth.** The stable-repeat dial at full depth is set to
  null (was 0.5), so vntrlen's full-depth output is exactly as before the depth check; the check acts only on
  samples nearest the 5x-20x settings (measured depth below ~25x). Reason: at full depth the gain was small
  (0 bp 0.24 -> 0.28) while 0 bp correlation halved and most unusual-people catches were lost; paper figure 1
  (full depth, check off) stays valid. Settings file, docs and test updated; 88 passed, 1 skipped.
- 2026-12-23 ideas 2 and 6 (user: go straight on without asking; choices below made by Claude, for review).
  Full record: VALIDATION.md, "Self-calibration and the mismatch warning".
  - Rulers = repeats with core spread 0 bp in the long-read panel, autosomes only (copy number of X/Y
    differs by sex), >= 100 training people with signals: 18,138 repeats. Reference = the 212 training
    people's median signal (research table; identical to vntrlen's signals, checked on one person).
  - Families and covariates chosen from what the data showed on the 26 interval-group people and A0/A1:
    fragment-length shift of spanning pairs by repeat length (the big gap: +74 to +96 bp on the other
    lab's NovaSeq data, growing with length); repeat/flank depth ratio by GC and by length (gaps of a few
    percent). Count signals (in-repeat reads, spanning pairs) left out: their ruler gaps were noisy even
    in normal people (SD 0.4-0.8 on the log scale).
  - Tolerance = |median| + 3 SD of the gap over the 26 interval-group people, per bin, so data like the
    training data is unchanged (confirmed: 0 of 3.1M test-people calls changed). Rulers cross-fitted by
    chromosome half so a ruler never sets its own correction.
  - Which signals to correct was chosen on A0-A3 and G (correcting all four fragment signals hurt; the
    shift signal alone helped A0); C0-C3, D, E, F were held back and only scored afterwards.
  - Result: correction not shipped (overall change -0.05 to +0.02; helps A0/C0/G a little, Ultima a
    little worse, E/F unchanged). Kept as validation-only code (genotype.run(self_calibrate=True)).
  - Mismatch warning (idea 6) shipped: score = largest gap / tolerance over families and bins; limit
    = 1.5 x the largest of the 26 interval-group people (1.38). Flags all 12 platform datasets (3.1-23.5;
    10 had no other flag), none of the 52 test people (max 0.98). Flag `sample_unlike_training`, calls
    never PASS; `--no-mismatch-check` turns it off. Data in vntrlen/data/selfcal_shipped_GRCh38_v1.*
    (package copy; bundle not re-released).
  - Open: matching a library's whole fragment-size distribution rather than its median; training the
    models to lean less on fragment-length signals (ideas 3-4); the worst datasets (D, E, F, G) are not
    explained by gaps visible at the rulers.

### Ideas 3-4 (retraining; experimental, nothing shipped)

Full record, scripts and tables: `src/VNTR_AbsoluteGenotyping/analyses/robust_retrain/README.md`. Model sets in an
isolated store (`src/vntrlen/validation/work/robust_retrain/home`). Designs chosen on training people, the 26
interval-group people and A0-A3, G; test people and C0-C3, D, E, F scored only after the designs are fixed.

- 2026-12-24 set-up: only 35 of the 212 training people have full CRAMs locally, so idea 3's real thinned /
  re-libraried copies use those 35 (the rest exist only as feature tables). A retrain with every signal (R0)
  matches the shipped models within noise (full depth 0.524 vs 0.523). Found: the idea-2 harness labels platform
  dataset E (Element) HG002, but its reads are HG005, so idea 2's E scores used the wrong truth (not fixed there;
  correct here).
- 2026-12-24 idea 4 step 1 (drop one signal group, 7 groups): absolute depth/raw counts are fragile for depth
  (dropping them: +0.02..+0.05 at 20x-5x, nothing lost at full depth); fragment length (spanning-pair insert
  sizes, mainly the curves' insert-shift signal) is fragile for platforms at stable repeats (other-lab 0-bp group
  e.g. A1 -3.3 -> -0.2); read-pair counts and mapping quality are useful (dropping hurts); clipping, motif
  composition neutral; depth shape mixed.
- 2026-12-24 idea 4 design fixed: drop absolute depth/counts + fragment length. Design data: full 0.523 -> 0.519;
  10x 0.341 -> 0.363; 5x 0.203 -> 0.239; platforms A0-A3,G stable repeats 0 bp -1.67 -> -0.73, 1-24 bp -0.30 ->
  -0.05; long repeats on platforms slightly worse (>=1000 bp 0.14 -> 0.12); G (HiSeq 2500, 126 bp, 73x) stays
  very poor in every arm.
- 2026-12-24 idea 3: thinned copies at 10x (35 people) and "short-library" copies (same reads, pairs kept with a
  probability falling with insert size: median insert ~440 -> ~375 bp, ~13x); 20x and 5x copies dropped to free
  the machine (20x is near full depth; the depth check already handles 5x). Feature-space fragment-offset copies
  for all 212 people as a cheaper alternative.
- 2026-12-24 idea 3 design fixed on design data: every signal + 10x thinned copies + short-library copies (35
  people). Feature-space fragment offsets were beaten by the real copies. With fragment signals removed, the
  short-library copies (all ~11-16x) taught the models a depth/library shortcut (bad at 15-20x).
- 2026-12-24 final scoring (once, after the designs were fixed). 52 test people, improvement shipped -> idea 3:
  full 0.531 -> 0.531, 20x 0.444 -> 0.469, 15x 0.403 -> 0.431, 10x 0.334 -> 0.374, 5x 0.194 -> 0.257 (every
  spread group better at every lower depth; 5x 1-24 bp -0.04 -> +0.03). Held-back platforms C0-C3, D, E, F, mean
  over datasets, shipped / idea 4 / idea 3 / 3+4: all -0.27 / -0.24 / -0.20 / -0.15; 0 bp -4.6 / -3.1 / -2.1 /
  -2.0; 1-24 bp -0.89 / -0.70 / -0.32 / -0.46. 3+4 is better than shipped on every held-back dataset but worse at
  15x/10x on test people (0.355, 0.308). Ultima unstable under any retrain; G (HiSeq 2500) poor in every design.
  Recommendation (user to decide; nothing shipped): adopt idea 3 for lower depth after one more round (short-
  library copies at several depths, more training people with thinned copies, two seeds); platforms improved
  but not solved, keep the mismatch warning. Depth-check dials were not re-tuned for the retrained models (their
  per-depth interval shifts were re-calibrated on the 26 interval-group people, as shipped).
- 2026-12-24 correction to the ideas 2 and 6 entry (2026-12-23): the self-calibration scoring scripts
  (`validation/run_selfcal.py`, `analyses/selfcal/score_selfcal.py`) scored dataset E (Element) against HG002's
  truth; its reads are HG005. Fixed in both scripts and E re-scored. E, improvement over guessing, all calls,
  correction off -> on: -0.360 -> -0.357 (previously printed -0.759 -> -0.763); 0 bp -1.20 -> -1.13. The entry's
  conclusion ("E/F unchanged") stands; only E's level changes (now matching Test 2's E baseline). VALIDATION.md's
  self-calibration table is corrected with a dated note. Mismatch scores do not use truth and are unaffected.
- 2026-12-25 ideas 3-4, round 2 (coordinator, user-approved; full record: analyses/robust_retrain/README.md).
  Copies of 83 of the 212 training people (48 downloaded from the public 1000 Genomes mirror, regions only, reads
  deleted after use, + the 35 local): thinned 20/10/5x and two shorter-fragment libraries at ~5, 10, 12 and 18x, so
  depth and library are no longer tied; every copy made twice with different thinning seeds.  Found on the way:
  crc32 thinning hashes with different seeds are not independent (affine), so combined filters use blake2b.
  Depth-check dials re-tuned per model set by the shipped step E/E2 procedure on the 26 interval-group people
  (full depth null).  Design (chosen on design data): idea 3 with every signal (`r2_all_every`); dropping fragment
  signals still costs 0.04-0.06 at 10-20x.  Final scoring (once): 52 test people, improvement shipped -> round 1 ->
  round 2: full 0.531 / 0.531 / 0.530; 20x 0.445 / 0.469 / 0.472; 10x 0.335 / 0.374 / 0.371; 5x 0.194 / 0.257 /
  0.268.  Held-back platforms without Ultima, mean: -0.067 / -0.058 / -0.004 (0 bp -2.21 / -0.54 / -0.32); C2, C3,
  E, F all better than round 1.  Repeat retrains (other thinning seeds; other boosting seed) agree to 0.001 on test
  people at every depth; single platform datasets move up to 0.03 (Ultima 0.19).  Recommendation (user to decide;
  nothing shipped): adopt round-2 idea 3; keep the mismatch warning.  Open: re-tuned 5-10x dials are gentler than
  shipped (0 bp group at 5x 0.16 vs 0.22 with round 1).

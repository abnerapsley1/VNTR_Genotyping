#!/usr/bin/env bash
# Test 3 (VALIDATION.md): the same reads aligned by other aligners, then genotyped by vntrlen.
#
#   bash src/vntrlen/validation/run_aligners.sh HG00099 minimap2 bwa-mem2
#
# Reads: a test person's 1000 Genomes CRAM (aligned by BWA-MEM 0.7.15, ALT-aware), turned back
# into paired FASTQ (all primary reads, mapped or not).  Each aligner maps them to the same
# GRCh38 analysis set with its default short-read settings, as a user of that aligner would:
#   minimap2  -ax sr            (minimap2 is not ALT-aware: reads in ALT regions get MAPQ 0)
#   bwa-mem2  mem -K 100000000  (with the reference's .alt file present, as bwa)
#   bwa-mem2-primary  bwa-mem2 as above, but to a different GRCh38 version: the 24 primary
#             chromosomes only (hg38.primary.fa: no ALT, decoy, unplaced or chrM contigs).
#             The same aligner, so differences from bwa-mem2 come from the reference.
# then sorted, duplicates marked (samtools markdup), CRAM.  Output: validation/work/aligners/
#   <aligner>/<sample>.cram, <aligner>/<sample>.tsv (genotypes.tsv), run_log.tsv
# Environments: /data/miniconda3/envs/aligners (aligners, samtools), vntrlen (genotyping).
set -euo pipefail
SAMPLE=$1; shift
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../../.." && pwd)
REF=$REPO/data/Benchmark/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa
CRAM=$REPO/data/Benchmark/cram/$SAMPLE.cram
OUT=$HERE/work/aligners
T=${THREADS:-28}
mkdir -p "$OUT/fastq"
source /data/miniconda3/etc/profile.d/conda.sh
conda activate /data/miniconda3/envs/aligners
log() { echo -e "$1\t$2\t$3\t$4" >> "$OUT/run_log.tsv"; }
[ -f "$OUT/run_log.tsv" ] || echo -e "sample\taligner\tstep\tseconds_or_status" > "$OUT/run_log.tsv"

R1=$OUT/fastq/$SAMPLE.R1.fq.gz; R2=$OUT/fastq/$SAMPLE.R2.fq.gz
if [ ! -s "$R2" ]; then
  t0=$SECONDS
  samtools collate -@ "$T" -u -O --reference "$REF" "$CRAM" "$OUT/fastq/$SAMPLE.collate" \
    | samtools fastq -@ "$T" -F 0x900 -c 1 -1 "$R1.part" -2 "$R2.part" -0 /dev/null -s /dev/null -
  mv "$R1.part" "$R1"; mv "$R2.part" "$R2"
  log "$SAMPLE" fastq extract $((SECONDS - t0))
fi

for AL in "$@"; do
  D=$OUT/$AL; mkdir -p "$D"
  C=$D/$SAMPLE.cram
  AREF=$REF
  [ "$AL" = bwa-mem2-primary ] && AREF=$REPO/data/Benchmark/ref/hg38.primary.fa
  RG="@RG\tID:$SAMPLE.$AL\tSM:$SAMPLE\tPL:ILLUMINA"
  if [ ! -s "$C.crai" ]; then
    t0=$SECONDS
    case $AL in
      minimap2) ALIGN=(minimap2 -ax sr -t "$T" -R "$RG" "$REF" "$R1" "$R2") ;;
      bwa-mem2|bwa-mem2-primary)
        if [ ! -s "$AREF.bwt.2bit.64" ]; then
          ti=$SECONDS; bwa-mem2 index "$AREF"; log "$SAMPLE" "$AL" index $((SECONDS - ti))
        fi
        ALIGN=(bwa-mem2 mem -t "$T" -K 100000000 -Y -R "$RG" "$AREF" "$R1" "$R2") ;;
      *) echo "unknown aligner $AL"; exit 2 ;;
    esac
    "${ALIGN[@]}" 2> "$D/$SAMPLE.align.log" \
      | samtools fixmate -@ 4 -m -u - - \
      | samtools sort -@ 8 -m 3G -T "$D/$SAMPLE.sorttmp" -u - \
      | samtools markdup -@ 8 -O cram --reference "$AREF" - "$C.part"
    mv "$C.part" "$C"; samtools index "$C"
    log "$SAMPLE" "$AL" align $((SECONDS - t0))
  fi
  if [ ! -s "$D/$SAMPLE.tsv" ]; then
    t0=$SECONDS
    conda activate vntrlen
    VNTRLEN_HOME=$HERE/work/home vntrlen genotype --reference "$REF" --cram-reference "$AREF" --reads "$C" --out "$D/_run_$SAMPLE" \
      --workers 30 > "$D/$SAMPLE.genotype.log" 2>&1
    cp "$D/_run_$SAMPLE/genotypes.tsv" "$D/$SAMPLE.tsv"
    cp "$D/_run_$SAMPLE/run_info.json" "$D/$SAMPLE.run_info.json"
    conda activate /data/miniconda3/envs/aligners
    log "$SAMPLE" "$AL" genotype $((SECONDS - t0))
  fi
done
log "$SAMPLE" all done ok

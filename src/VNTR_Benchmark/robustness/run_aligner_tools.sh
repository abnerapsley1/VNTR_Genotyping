#!/usr/bin/env bash
# Test 3 (aligners) for GangSTR: the same reads realigned exactly as src/vntrlen/validation/run_aligners.sh
# did for vntrlen (FASTQ from the 1000 Genomes CRAM; minimap2 -ax sr / bwa-mem2 mem -K 100000000 -Y to the
# GRCh38 analysis set / bwa-mem2 to hg38.primary.fa; fixmate, sort, markdup, CRAM), then GangSTR with
# run_gangstr.py settings on the whole CRAM (as the original GangSTR runs; the person's original chunk
# count).  danbing-tk: n/a (alignment-free: it never sees the alignment).
# The vntrlen --realign condition is run_realign_tools.py.
#
#   bash run_aligner_tools.sh HG00099 minimap2 bwa-mem2 bwa-mem2-primary
# -> work/robustness/gangstr/aligners/<aligner>/<sample>.tsv ; CRAMs deleted afterwards
set -euo pipefail
SAMPLE=$1; shift
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../../.." && pwd)
REF=$REPO/data/Benchmark/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa
CRAM=$REPO/data/Benchmark/cram/$SAMPLE.cram
OUT=$REPO/src/VNTR_Benchmark/work/robustness/aligners
T=${THREADS:-20}
PY=~/miniconda3/envs/vntr_analysis/bin/python
mkdir -p "$OUT/fastq"
source /data/miniconda3/etc/profile.d/conda.sh
conda activate /data/miniconda3/envs/aligners
log() { echo -e "$(date +'%F %T')\t$1\t$2\t$3\t$4" | tee -a "$OUT/run_log.tsv"; }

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
  DEST=$REPO/src/VNTR_Benchmark/work/robustness/gangstr/aligners/$AL/$SAMPLE.tsv
  [ -s "$DEST" ] && continue
  AREF=$REF
  [ "$AL" = bwa-mem2-primary ] && AREF=$REPO/data/Benchmark/ref/hg38.primary.fa
  RG="@RG\tID:$SAMPLE.$AL\tSM:$SAMPLE\tPL:ILLUMINA"
  if [ ! -s "$C.crai" ]; then
    t0=$SECONDS
    case $AL in
      minimap2) ALIGN=(minimap2 -ax sr -t "$T" -R "$RG" "$REF" "$R1" "$R2") ;;
      bwa-mem2|bwa-mem2-primary) ALIGN=(bwa-mem2 mem -t "$T" -K 100000000 -Y -R "$RG" "$AREF" "$R1" "$R2") ;;
      *) echo "unknown aligner $AL"; exit 2 ;;
    esac
    "${ALIGN[@]}" 2> "$D/$SAMPLE.align.log" \
      | samtools fixmate -@ 4 -m -u - - \
      | samtools sort -@ 8 -m 3G -T "$D/$SAMPLE.sorttmp" -u - \
      | samtools markdup -@ 8 -O cram --reference "$AREF" - "$C.part"
    mv "$C.part" "$C"; samtools index "$C"
    log "$SAMPLE" "$AL" align $((SECONDS - t0))
  fi
  t0=$SECONDS
  (cd "$HERE" && $PY -u -c "
import sys; from pathlib import Path
from common import run_gangstr, infer_sex
bam, s, ref, dest = Path('$C'), '$SAMPLE', Path('$AREF'), Path('$DEST')
dest.parent.mkdir(parents=True, exist_ok=True)
n = run_gangstr(bam, s, infer_sex(str(bam), ref=ref), dest, 8, ref=ref)
print(n, 'records')
")
  log "$SAMPLE" "$AL" gangstr $((SECONDS - t0))
  rm -f "$C" "$C.crai"
done
log "$SAMPLE" all done ok

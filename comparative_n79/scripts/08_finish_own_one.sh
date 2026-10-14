#!/usr/bin/env bash
set -u
BASE=/data/bbg_comparative
TGT=8
MAP="$BASE/own_sample_id_map.tsv"
RAW_ID="$1"
MAPPED_ID=$(awk -F'\t' -v r="$RAW_ID" '$1==r{print $2}' "$MAP")
if [[ -z "$MAPPED_ID" ]]; then echo "=== $RAW_ID: no mapping found ==="; exit 1; fi
SRC_BAM="/data/bam/dedup/${RAW_ID}.dedup.bam"
OUT_DIR="$BASE/own_8x"
mkdir -p "$OUT_DIR"
OUT_BAM="$OUT_DIR/${MAPPED_ID}.8x.bam"
if [[ -s "$OUT_BAM.bai" ]]; then echo "skip $MAPPED_ID (already done)"; exit 0; fi
if [[ ! -s "$SRC_BAM" ]]; then echo "=== $MAPPED_ID ($RAW_ID): source BAM missing ($SRC_BAM) ==="; exit 1; fi
echo "=== $MAPPED_ID ($RAW_ID): starting mosdepth ==="
/opt/conda/envs/variants/bin/mosdepth -n -x -t 4 "$OUT_DIR/${MAPPED_ID}" "$SRC_BAM"
DP=$(awk -F'\t' '$1=="total"{print $4}' "$OUT_DIR/${MAPPED_ID}.mosdepth.summary.txt")
if [[ -z "$DP" ]]; then echo "=== $MAPPED_ID: mosdepth failed to produce DP ==="; exit 1; fi
F=$(echo "scale=4; $TGT/$DP" | bc)
echo "$MAPPED_ID	$RAW_ID	total_DP=$DP	F=$F" >> "$BASE/depth_log.tsv"
if (( $(echo "$F >= 1" | bc -l) )); then
  echo "=== $MAPPED_ID: DP=$DP below target, hardlinking full dedup BAM ==="
  ln "$SRC_BAM" "$OUT_BAM"
  ln "${SRC_BAM}.bai" "$OUT_BAM.bai" 2>/dev/null || /opt/conda/envs/variants/bin/samtools index "$OUT_BAM"
else
  SEED_FRAC=$(echo "42+$F" | bc)
  echo "=== $MAPPED_ID: DP=$DP, downsampling with -s $SEED_FRAC ==="
  /opt/conda/envs/variants/bin/samtools view -@4 -b -s "$SEED_FRAC" "$SRC_BAM" -o "$OUT_BAM" && /opt/conda/envs/variants/bin/samtools index "$OUT_BAM"
fi
echo "=== $MAPPED_ID: DONE ==="

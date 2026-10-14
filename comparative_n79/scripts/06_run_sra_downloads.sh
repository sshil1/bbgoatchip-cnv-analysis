#!/usr/bin/env bash
# 06_run_sra_downloads.sh
set -euo pipefail
BASE=/data/bbg_comparative
DLJOBS=${DLJOBS:-2}
cut -f1 $BASE/runs_panel72.tsv | tail -n +2 | sort -u > $BASE/all_ids.txt
cat $BASE/all_ids.txt | xargs -I{} -P "$DLJOBS" bash -c '
  ID="{}"
  if [ -s "'"$BASE"'/public_wgs/$ID/$ID.8x.bam.bai" ]; then
    echo "skip $ID (already done)"; exit 0
  fi
  if pgrep -f "05_sra_fetch_align_one.sh $ID" >/dev/null; then
    echo "skip $ID (already running)"; exit 0
  fi
  bash '"$BASE"'/05_sra_fetch_align_one.sh "$ID" >> '"$BASE"'/batch_master.log 2>&1
'

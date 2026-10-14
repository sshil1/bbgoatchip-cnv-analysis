#!/usr/bin/env bash
# 04b_watch_and_cnv.sh — polls for samples whose 8x BAM just finished and fires
# 03_cnvpytor_one.sh immediately, up to CNVJOBS in parallel. Exits once every
# panel ID has CNV calls.
set -u

BASE="/data/bbg_comparative"
RUNS="$BASE/runs_panel72.tsv"
CALLS_DIR="$BASE/cnv/calls"
CNVJOBS="${CNVJOBS:-4}"
POLL_SECS="${POLL_SECS:-300}"
MASTER="$BASE/batch_master.log"
mkdir -p "$CALLS_DIR" "$BASE/logs"

ALL_IDS=$( { tail -n +2 "$RUNS" | cut -f1; tail -n +2 "$BASE/own_sample_id_map.tsv" | cut -f2; } | sort -u)
TOTAL=$(echo "$ALL_IDS" | wc -l)

while true; do
  DONE=0
  for ID in $ALL_IDS; do
    CALLS="$CALLS_DIR/$ID.pytor.txt"
    if [[ -s "$CALLS" ]] && [[ $(wc -l < "$CALLS") -gt 10 ]]; then
      DONE=$((DONE+1)); continue
    fi
    READY=0
    [[ -s "$BASE/public_wgs/$ID/$ID.8x.bam" && -s "$BASE/public_wgs/$ID/$ID.8x.bam.bai" ]] && READY=1
    [[ -s "$BASE/own_8x/$ID.8x.bam" && -s "$BASE/own_8x/$ID.8x.bam.bai" ]] && READY=1
    [[ $READY -eq 1 ]] || continue
    pgrep -f "03_cnvpytor_one\\.sh $ID\$" >/dev/null && continue
    RUNNING=$(pgrep -fc "03_cnvpytor_one\\.sh" || true)
    [[ "${RUNNING:-0}" -ge "$CNVJOBS" ]] && continue
    echo "[$(date +%T)] === BAM ready, launching CNVpytor: $ID ===" >> "$MASTER"
    nohup bash "$BASE/03_cnvpytor_one.sh" "$ID" >> "$BASE/logs/$ID.cnv_wrapper.log" 2>&1 &
  done
  [[ "$DONE" -ge "$TOTAL" ]] && { echo "[$(date +%T)] === ALL $TOTAL SAMPLES HAVE CNV CALLS — watcher exiting ===" >> "$MASTER"; break; }
  sleep "$POLL_SECS"
done

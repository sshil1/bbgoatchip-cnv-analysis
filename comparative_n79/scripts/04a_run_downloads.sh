#!/usr/bin/env bash
# 04a_run_downloads.sh — drives 02_fetch_align_one.sh across the comparative panel,
# DLJOBS at a time. Skips any ID with a finished 8x BAM, and skips any ID whose
# fetch/align is already running elsewhere (won't collide with manually-launched jobs).
set -u

BASE="/data/bbg_comparative"
RUNS="$BASE/runs_panel72.tsv"
DLJOBS="${DLJOBS:-2}"
LOG_DIR="$BASE/logs"; mkdir -p "$LOG_DIR"
MASTER="$BASE/batch_master.log"

process_one() {
  ID="$1"
  if [[ -s "$BASE/public_wgs/$ID/$ID.8x.bam.bai" ]]; then
    echo "[$(date +%T)] $ID: already has 8x BAM, skipping download" >> "$MASTER"
    return 0
  fi
  if pgrep -f "02b\\?_fetch_align_[a-z]*\\.sh $ID\$" >/dev/null; then
    echo "[$(date +%T)] $ID: fetch already running elsewhere, skipping dispatch" >> "$MASTER"
    return 0
  fi
  echo "[$(date +%T)] === Launching fetch+align: $ID ===" >> "$MASTER"
  bash "$BASE/02_fetch_align_one.sh" "$ID" >> "$LOG_DIR/$ID.fetch.log" 2>&1
  rc=$?
  if [[ $rc -eq 0 ]]; then
    echo "[$(date +%T)] $ID: fetch+align done" >> "$MASTER"
  else
    echo "[$(date +%T)] $ID: fetch+align FAILED (exit $rc) — see $LOG_DIR/$ID.fetch.log" >> "$MASTER"
  fi
}
export -f process_one
export BASE MASTER LOG_DIR

tail -n +2 "$RUNS" | cut -f1 | sort -u | xargs -I{} -P "$DLJOBS" bash -c 'process_one "$@"' _ {}

echo "[$(date +%T)] === ALL DOWNLOAD DISPATCH COMPLETE ===" >> "$MASTER"

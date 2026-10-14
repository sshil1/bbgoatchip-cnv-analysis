#!/usr/bin/env bash
# 15_autopilot.sh -- repeat: bin-1000 re-call for newly finished samples -> 12 -> 13 -> 14, until all 83 are done
cd /data/bbg_comparative || exit 1
mkdir -p reports
while tmux has-session -t recall1000 2>/dev/null; do sleep 60; done   # wait for the manual re-call to finish
while true; do
  TS=$(date +%Y%m%d_%H%M); R="reports/pass_$TS.txt"
  {
    echo "=== pass $TS ==="
    JOBS=3 bash 11_recall_dispatch.sh 1000
    python3 12_summarize_bin.py cnv/calls_bin1000
    python3 13_cnvr_analysis.py
    python3 14_group_analysis.py
    echo "public 8x: $(find public_wgs -mindepth 2 -name '*.8x.bam.bai' | wc -l)/61  bin1000 calls: $(find cnv/calls_bin1000 -name '*.pytor.txt' -size +1k | wc -l)/83"
  } > "$R" 2>&1
  cp "$R" reports/latest.txt
  N=$(find cnv/calls_bin1000 -name '*.pytor.txt' -size +1k | wc -l)
  [[ "$N" -ge 83 ]] && { echo "[$(date +%T)] all 83 done -- final report in reports/latest.txt"; break; }
  sleep 7200
done

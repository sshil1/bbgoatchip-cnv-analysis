#!/usr/bin/env bash
BIN="${1:-1000}"; JOBS="${JOBS:-3}"
cd /data/bbg_comparative || exit 1
: > recall_ids_bin$BIN.txt
for f in $(find cnv/calls -name '*.pytor.txt' -size +1k | sort); do
  id=$(basename "$f" .pytor.txt)
  pgrep -f "03_cnvpytor_one.sh $id" > /dev/null && continue
  echo "$id" >> recall_ids_bin$BIN.txt
done
echo "[$(date +%H:%M:%S)] re-calling $(wc -l < recall_ids_bin$BIN.txt) samples at bin $BIN, JOBS=$JOBS"
xargs -a recall_ids_bin$BIN.txt -P "$JOBS" -I{} bash 10_recall_bin_one.sh {} "$BIN"
echo "[$(date +%H:%M:%S)] re-call pass finished"

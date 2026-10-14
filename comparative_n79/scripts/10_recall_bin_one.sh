#!/usr/bin/env bash
# 10_recall_bin_one.sh <ID> [BIN] -- re-call CNVs at a larger bin on a COPY of the .pytor
set -u
ID="$1"; BIN="${2:-1000}"
BASE="/data/bbg_comparative"
CONF="/data/ref/goat_genome_template.py"; RG="goat_ARS1"
SRC="$BASE/cnv/root/$ID.pytor"
RDIR="$BASE/cnv/root_bin$BIN"; CDIR="$BASE/cnv/calls_bin$BIN"; LDIR="$BASE/cnv/logs_bin$BIN"
mkdir -p "$RDIR" "$CDIR" "$LDIR"
ROOT="$RDIR/$ID.pytor"; CALLS="$CDIR/$ID.pytor.txt"; LOG="$LDIR/$ID.log"
if [[ -s "$CALLS" ]] && [[ $(wc -l < "$CALLS") -gt 10 ]]; then exit 0; fi
[[ -s "$SRC" ]] || { echo "$ID: no source .pytor"; exit 1; }
[[ -s "$ROOT" ]] || { cp "$SRC" "$ROOT.tmp" && mv "$ROOT.tmp" "$ROOT"; }
set +u
source /opt/conda/etc/profile.d/conda.sh
conda activate cnvpytor
set -u
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -j 2 -his "$BIN" >> "$LOG" 2>&1
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -j 2 -partition "$BIN" >> "$LOG" 2>&1
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -j 2 -call "$BIN" > "$CALLS" 2>> "$LOG"
echo "[$(date +%H:%M:%S)] done $ID bin=$BIN calls=$(wc -l < "$CALLS")"

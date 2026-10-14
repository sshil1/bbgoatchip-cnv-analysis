#!/usr/bin/env bash
# 03_cnvpytor_one.sh <ID>
set -u
CONF="/data/ref/goat_genome_template.py"
RG="goat_ARS1"
BINSIZE=100
BASE="/data/bbg_comparative"
CHROMS_FILE="/data/ref/primary_chroms.txt"
ID="$1"
if [[ -s "$BASE/public_wgs/$ID/$ID.8x.bam" ]]; then
  BAM="$BASE/public_wgs/$ID/$ID.8x.bam"
elif [[ -s "$BASE/own_8x/$ID.8x.bam" ]]; then
  BAM="$BASE/own_8x/$ID.8x.bam"
else
  echo "=== $ID: no 8x BAM found ==="; exit 1
fi
ROOT_DIR="$BASE/cnv/root"; CALLS_DIR="$BASE/cnv/calls"; LOG_DIR="$BASE/cnv/logs"
mkdir -p "$ROOT_DIR" "$CALLS_DIR" "$LOG_DIR"
ROOT="$ROOT_DIR/$ID.pytor"; CALLS="$CALLS_DIR/$ID.pytor.txt"; LOG="$LOG_DIR/$ID.log"
CHROMS=$(cat "$CHROMS_FILE" | tr '\n' ' ')
if [[ -s "$CALLS" ]] && [[ $(wc -l < "$CALLS") -gt 10 ]]; then exit 0; fi
set +u; source /opt/conda/etc/profile.d/conda.sh
conda activate cnvpytor; set -u
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -rd "$BAM" -chrom $CHROMS >> "$LOG" 2>&1
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -his "$BINSIZE" >> "$LOG" 2>&1
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -partition "$BINSIZE" >> "$LOG" 2>&1
cnvpytor -conf "$CONF" -root "$ROOT" -rg "$RG" -call "$BINSIZE" > "$CALLS" 2>> "$LOG"

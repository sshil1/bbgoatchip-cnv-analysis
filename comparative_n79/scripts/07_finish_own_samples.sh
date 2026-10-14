#!/usr/bin/env bash
set -u
BASE=/data/bbg_comparative
JOBS=${JOBS:-2}
cut -f1 "$BASE/own_sample_id_map.tsv" | tail -n +2 | xargs -I{} -P "$JOBS" bash -c 'bash '"$BASE"'/08_finish_own_one.sh "{}" >> '"$BASE"'/own_finish.log 2>&1'

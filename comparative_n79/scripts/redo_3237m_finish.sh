#!/usr/bin/env bash
set -euo pipefail
B=/data/bbg_comparative
R=/data/bam_redo/3237m
test -f "$R/REDO_DONE"
mkdir -p "$B/old_truncated_3237M"
cp -p "$B/depth_log.tsv" "$B/depth_log.tsv.bak_before_3237M_redo"
# set aside the truncated products (rename, no delete)
mv /data/bam/dedup/3237m.dedup.bam "$B/old_truncated_3237M/3237m.dedup.bam"
mv /data/bam/dedup/3237m.dedup.bam.bai "$B/old_truncated_3237M/" 2>/dev/null || true
mv "$B"/own_8x/BBGOWN-3237-M.* "$B/old_truncated_3237M/"
# remove the old depth_log line (backup kept above), then re-run the standard script
grep -v -P '^BBGOWN-3237-M\t' "$B/depth_log.tsv.bak_before_3237M_redo" > "$B/depth_log.tsv"
ln "$R/3237m.dedup.bam" /data/bam/dedup/3237m.dedup.bam
ln "$R/3237m.dedup.bai" /data/bam/dedup/3237m.dedup.bam.bai
bash "$B/08_finish_own_one.sh" 3237m
grep 3237 "$B/depth_log.tsv"

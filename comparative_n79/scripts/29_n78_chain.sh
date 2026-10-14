#!/usr/bin/env bash
set -u
cd /data/bbg_comparative
D=cnvr_no0314
mkdir -p reports/n79_backup
cp -n reports/fig_pca_pc1_pc2.* reports/fig_pca_pc1_pc2_group_summary.tsv reports/n79_backup/ 2>/dev/null
echo "[$(date +%T)] 23 validate"; python3 23_validate_union.py $D || { echo FAIL_23; exit 1; }
echo "[$(date +%T)] 24 depth test"; python3 24_depth_group_test.py $D || { echo FAIL_24; exit 1; }
echo "[$(date +%T)] 25 final tables"; python3 25_final_tables.py $D || { echo FAIL_25; exit 1; }
echo "[$(date +%T)] 27 pca figure"; python3 27_pca_figure.py --dir $D || { echo FAIL_27; exit 1; }
sed 's/^\(TZCH-BOE-0314\t.*\t\)analysed\t/\1excluded: final depth ~4x (vs ~8x)\t/' reports/supp_sample_table_v2.tsv > reports/supp_sample_table_n78.tsv
echo "[$(date +%T)] N78_DONE"

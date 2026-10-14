#!/usr/bin/env bash
set -euo pipefail
cd /data/bbg_comparative
while tmux has-session -t cnv3237 2>/dev/null; do sleep 60; done
[ "$(wc -l < cnv/calls/BBGOWN-3237-M.pytor.txt)" -gt 100 ] || { echo "FAIL: 100bp calls missing/short"; exit 1; }
bash 10_recall_bin_one.sh BBGOWN-3237-M 1000
[ "$(wc -l < cnv/calls_bin1000/BBGOWN-3237-M.pytor.txt)" -gt 10 ] || { echo "FAIL: bin1000 calls missing"; exit 1; }
sed -i 's/^LOWCOV = {"BBGOWN-3237-M", "NZCH-BOE-0293"}/LOWCOV = {"NZCH-BOE-0293"}/' 12_summarize_bin.py
grep -n "^LOWCOV" 12_summarize_bin.py
python3 12_summarize_bin.py cnv/calls_bin1000 > reports/n79_12.txt 2>&1
diff backup_n78_before_3237M/cnv_merged_calls_bin1000/per_sample_summary.tsv cnv_merged_calls_bin1000/per_sample_summary.tsv > reports/n79_summary_diff.txt || true
python3 13_cnvr_analysis.py --out cnvr_n79 --exclude TZCH-SAA-0173,ZWCH-BOE-0322,TZCH-BOE-0314 --drop-lowcov > reports/n79_13.txt 2>&1
grep -m1 "^Samples:" reports/n79_13.txt
grep -q "BBG 22, public 57" reports/n79_13.txt || { echo "FAIL: expected 79 (BBG 22, public 57)"; exit 1; }
python3 14_group_analysis.py --dir cnvr_n79 > reports/n79_14.txt 2>&1
python3 22_group_diff_annotate.py cnvr_n79 > reports/n79_22.txt 2>&1
python3 22b_group_diff_g1g3.py cnvr_n79 > reports/n79_22b.txt 2>&1
python3 31_fst_vst.py cnvr_n79 > reports/n79_31.txt 2>&1
python3 map_cnvr_ids.py | tee reports/n79_idmap_summary.txt
echo STAGE1_DONE

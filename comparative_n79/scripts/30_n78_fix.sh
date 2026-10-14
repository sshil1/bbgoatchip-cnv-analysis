#!/usr/bin/env bash
set -u
cd /data/bbg_comparative
D=cnvr_no0314
python3 23_validate_union_n78.py $D || { echo FAIL_23; exit 1; }
python3 24_depth_group_test.py $D || { echo FAIL_24; exit 1; }
python3 25_final_tables_n78.py $D || { echo FAIL_25; exit 1; }
echo FIX_DONE

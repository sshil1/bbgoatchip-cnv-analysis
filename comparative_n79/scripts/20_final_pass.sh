#!/usr/bin/env bash
cd /data/bbg_comparative
EX="TZCH-SAA-0173,ZWCH-BOE-0322"
python3 13_cnvr_analysis.py --exclude "$EX" --drop-lowcov --out cnvr_final > reports/final_13.txt 2>&1
python3 14_group_analysis.py --dir cnvr_final > reports/final_14.txt 2>&1
python3 -I 20_final_check.py cnvr_final > reports/final_check.txt 2>&1
echo done > reports/final_done.txt

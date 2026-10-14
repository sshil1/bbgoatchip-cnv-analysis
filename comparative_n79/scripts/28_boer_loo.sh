#!/usr/bin/env bash
cd /data/bbg_comparative
echo -e "dropped\tn_sig_Boer" > reports/boer_loo.tsv
for s in $(awk -F'\t' '$2=="G4_Boer" && $6=="analysed"{print $1}' reports/supp_sample_table_v2.tsv); do
  o=loo_$s
  python3 13_cnvr_analysis.py --out $o --exclude TZCH-SAA-0173,ZWCH-BOE-0322,$s --drop-lowcov > /dev/null 2>&1
  python3 14_group_analysis.py --dir $o > /dev/null 2>&1
  python3 22_group_diff_annotate.py $o > /dev/null 2>&1
  n=$(( $(wc -l < $o/bbg_vs_G4_Boer_sig.tsv) - 1 ))
  echo -e "$s\t$n" >> reports/boer_loo.tsv
done
echo LOO_DONE >> reports/boer_loo.tsv

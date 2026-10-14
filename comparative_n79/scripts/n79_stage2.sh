#!/usr/bin/env bash
set -euo pipefail
cd /data/bbg_comparative
D=cnvr_n79
OLD='\[380, 789, 807, 1020, 1138, 1863\]'
NEW='[381, 791, 809, 1022, 1141, 1868]'
sed "s/$OLD/$NEW/" 23_validate_union_n78.py > 23_validate_union_n79.py
sed "s/$OLD/$NEW/" 25_final_tables_n78.py > 25_final_tables_n79.py
grep -c "381, 791, 809, 1022, 1141, 1868" 23_validate_union_n79.py 25_final_tables_n79.py
grep -q "381, 791, 809, 1022, 1141, 1868" 23_validate_union_n79.py
grep -q "381, 791, 809, 1022, 1141, 1868" 25_final_tables_n79.py
sed "s/cnvr_no0314/$D/g" 26_n78.py > 26_n79.py
echo "== 23"; python3 23_validate_union_n79.py $D
echo "== 24"; python3 24_depth_group_test.py $D
echo "== 25"; python3 25_final_tables_n79.py $D
echo "== 26"; python3 26_n79.py
echo "== 31"; python3 31_fst_vst.py $D
echo "== PCA variance lines"; grep -n -i "var" reports/n79_14.txt | cut -c1-150
echo "== old vs new sig counts"
for g in G1_BDG_Bengal G2_Pakistan G3_EastAsia G4_Boer G5_Saanen G6_Bezoar; do
  o=$(( $(wc -l < backup_n78_before_3237M/cnvr_no0314/bbg_vs_${g}_sig.tsv) - 1 ))
  n=$(( $(wc -l < $D/bbg_vs_${g}_sig.tsv) - 1 ))
  echo "$g old(n78)=$o new(n79)=$n"
done
echo "== BBG-specific: old vs new row counts"
wc -l backup_n78_before_3237M/cnvr_no0314/specific_G0_BBG.tsv $D/specific_G0_BBG.tsv
echo STAGE2_DONE

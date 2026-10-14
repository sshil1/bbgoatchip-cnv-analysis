#!/usr/bin/env bash
set -euo pipefail
P=panel72_public.tsv; OUT=runs_panel72.tsv
echo -e "ID\tGroup\tsample\trun\tlayout\tbase_count\tfastq_ftp" > $OUT
tail -n +2 $P | while IFS=$'\t' read -r ID SRA GRP BRD CTRY DP MG; do
  r=$(curl -s --retry 3 --max-time 60 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${SRA}&result=read_run&fields=run_accession,library_layout,base_count,fastq_ftp&format=tsv" | tail -n +2)
  if [ -z "$r" ]; then echo -e "$ID\t$GRP\t$SRA\tNA\tNA\tNA\tNA" >> $OUT; echo "no run: $ID"; continue; fi
  echo "$r" | while IFS=$'\t' read -r RUN LAY BC FQ; do echo -e "$ID\t$GRP\t$SRA\t$RUN\t$LAY\t$BC\t$FQ" >> $OUT; done
  echo "ok: $ID"; sleep 0.3
done
echo "== samples with no run:"; awk -F'\t' '$4=="NA"' $OUT
awk -F'\t' 'NR>1&&$6!="NA"&&$6!=""{s+=$6;n++}END{printf "== %d runs, %.0f Gbases (~%.0f GB gz)\n",n,s/1e9,s/1e9*0.45}' $OUT

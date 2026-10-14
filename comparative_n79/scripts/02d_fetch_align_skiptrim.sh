#!/usr/bin/env bash
# 02b_fetch_align_partial.sh <ID>
# Downloads only the leading fraction of each FASTQ pair needed for ~RAW_X coverage,
# keeps exactly matched mate pairs, then fastp -> bwa-mem2 -> MarkDuplicates -> 8x downsample.
set -euo pipefail
ID=$1; T=${THREADS:-12}; REF=/data/db/reference/goat_ARS1.fna
TGT=${TARGET:-8}; RAW_X=${RAW_X:-11}; NCH=${NCHUNK:-6}; G=2.92e9
FASTP=$(command -v fastp || echo /opt/conda/envs/amr_pipeline/bin/fastp)
PIGZ=$(command -v pigz || echo "gzip -1")
BASE=/data/bbg_comparative; RUNS=$BASE/runs_panel72.tsv
W=$BASE/public_wgs/$ID; mkdir -p $W; cd $W
[ -s $ID.8x.bam.bai ] && { echo "$ID already done"; exit 0; }

TOT=$(awk -F'\t' -v id=$ID '$1==id{s+=$6}END{print s}' $RUNS)
FRAC=$(awk -v b=$TOT -v x=$RAW_X -v g=$G 'BEGIN{f=x*g/b; if(f>0.9)f=1; printf "%.4f",f}')
echo "[$(date +%T)] $ID total=$TOT bases depth=$(awk -v b=$TOT -v g=$G 'BEGIN{printf "%.1f",b/g}')x fraction=$FRAC"

get_prefix () {  # url outfile nbytes  -> parallel byte-range download of first nbytes
  local url=$1 out=$2 nb=$3 cs i s e pids=()
  cs=$(( (nb + NCH - 1) / NCH ))
  existing=$(cat ${out}.part* 2>/dev/null | wc -c) || true
  [ "${existing:-0}" -gt "$nb" ] && rm -f ${out}.part*
  for i in $(seq 0 $((NCH-1))); do
    s=$(( i*cs )); e=$(( s+cs-1 )); [ $e -ge $nb ] && e=$((nb-1)); [ $s -ge $nb ] && break
    if [ ! -s $out.part$i ] || [ $(stat -c%s $out.part$i) -ne $((e-s+1)) ]; then
      ( for t in 1 2 3 4 5 6 7 8; do
          cur=$( [ -e $out.part$i ] && stat -c%s $out.part$i || echo 0 )
          [ $cur -ge $((e-s+1)) ] && break
          curl -s -S --retry 5 --max-time 7200 -r $((s+cur))-$e "$url" >> $out.part$i || sleep 20
        done ) & pids+=($!)
    fi
  done
  for p in "${pids[@]}"; do wait $p; done
  for i in $(seq 0 $((NCH-1))); do [ -e $out.part$i ] && cat $out.part$i; done > $out
  [ $(stat -c%s $out) -eq $nb ] || { echo "size mismatch $out"; exit 1; }
  rm -f $out.part*
}

grep -P "^$ID\t" $RUNS | while IFS=$'\t' read -r _ GRP S RUN LAY BC FQ; do
  [ -s $RUN.run.bam ] && continue
  U1=https://$(echo $FQ | cut -d';' -f1); U2=https://$(echo $FQ | cut -d';' -f2)
  if [ "$FRAC" = "1.0000" ]; then
    for u in $U1 $U2; do aria2c -c -x16 -s16 -k1M --file-allocation=none --auto-file-renaming=false --console-log-level=warn --summary-interval=300 --max-tries=20 --retry-wait=30 --lowest-speed-limit=20K -o $(basename $u) "$u"; [ -e $(basename $u).aria2 ] && { echo "incomplete $u"; exit 1; }; done
    R1=$(basename $U1); R2=$(basename $U2)
  else
if [ -s ${RUN}_1.sub.fastq.gz ] && [ -s ${RUN}_2.sub.fastq.gz ]; then R1=${RUN}_1.sub.fastq.gz; R2=${RUN}_2.sub.fastq.gz; else
    for m in 1 2; do
      u=$([ $m = 1 ] && echo $U1 || echo $U2)
      sz=$(curl -sIL "$u" | awk 'tolower($1)=="content-length:"{v=$2}END{gsub("\r","",v);print v}')
      nb=$(awk -v s=$sz -v f=$FRAC 'BEGIN{printf "%d", s*f*1.03+1}')
      echo "[$(date +%T)] $RUN mate$m: file=$sz bytes, fetching first $nb"
      [ -s ${RUN}_p$m.gz ] && [ $(stat -c%s ${RUN}_p$m.gz) -eq $nb ] || get_prefix "$u" ${RUN}_p$m.gz $nb
    done
    n1=$( (zcat ${RUN}_p1.gz 2>/dev/null || true) | wc -l ); n2=$( (zcat ${RUN}_p2.gz 2>/dev/null || true) | wc -l )
    N=$(( ( (n1<n2?n1:n2) / 4 ) - 1 ))
    echo "[$(date +%T)] $RUN complete records: mate1=$((n1/4)) mate2=$((n2/4)) keeping N=$N pairs"
    h1=$( (zcat ${RUN}_p1.gz 2>/dev/null || true) | sed -n "$((4*N-3))p" | awk '{sub(/\/[12]$/,"",$1);print $1}')
    h2=$( (zcat ${RUN}_p2.gz 2>/dev/null || true) | sed -n "$((4*N-3))p" | awk '{sub(/\/[12]$/,"",$1);print $1}')
    [ "$h1" = "$h2" ] || { echo "MATE ORDER MISMATCH at record $N: $h1 vs $h2"; exit 1; }
    echo "[$(date +%T)] mate check OK ($h1)"
    (zcat ${RUN}_p1.gz 2>/dev/null || true) | head -n $((4*N)) | $PIGZ > ${RUN}_1.sub.fastq.gz
    (zcat ${RUN}_p2.gz 2>/dev/null || true) | head -n $((4*N)) | $PIGZ > ${RUN}_2.sub.fastq.gz
    rm -f ${RUN}_p1.gz ${RUN}_p2.gz
    R1=${RUN}_1.sub.fastq.gz; R2=${RUN}_2.sub.fastq.gz
fi
  fi
  $FASTP -i $R1 -I $R2 -o ${RUN}_R1_trimmed.fastq.gz -O ${RUN}_R2_trimmed.fastq.gz -j $RUN.fastp.json -h $RUN.fastp.html -w 5 -q 20 -l 50 --detect_adapter_for_pe --correction
  rm -f $R1 $R2
  bwa-mem2 mem -t $T -R "@RG\tID:$RUN\tSM:$ID\tLB:$ID\tPL:ILLUMINA" $REF ${RUN}_R1_trimmed.fastq.gz ${RUN}_R2_trimmed.fastq.gz | samtools sort -@4 -m 2G -T $W/tmp_$RUN -o $RUN.run.bam
  rm -f ${RUN}_R1_trimmed.fastq.gz ${RUN}_R2_trimmed.fastq.gz
done

n=$(ls *.run.bam | wc -l)
if [ $n -gt 1 ]; then samtools merge -f -@8 $ID.merged.bam *.run.bam; else mv *.run.bam $ID.merged.bam; fi
picard MarkDuplicates -Xmx16g I=$ID.merged.bam O=$ID.dedup.bam M=$ID.dup.txt REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT TMP_DIR=$W
samtools index -@8 $ID.dedup.bam
mosdepth -n -x -t 4 $ID $ID.dedup.bam
DP=$(awk '$1=="total"{print $4}' $ID.mosdepth.summary.txt)
F=$(awk -v d=$DP -v t=$TGT 'BEGIN{f=t/d; if(f>=1) print "1"; else printf "%.4f",f}')
if [ "$F" = 1 ]; then mv $ID.dedup.bam $ID.8x.bam; mv $ID.dedup.bam.bai $ID.8x.bam.bai
else samtools view -@8 -b -s $(echo "42+$F"|bc) $ID.dedup.bam -o $ID.8x.bam && samtools index $ID.8x.bam && rm $ID.dedup.bam*; fi
rm -f *.run.bam $ID.merged.bam
echo -e "$ID\t$DP\t$F\tprefix_frac=$FRAC" >> $BASE/depth_log.tsv
echo "[$(date +%T)] $ID finished: dedup depth=$DP downsample=$F"

#!/usr/bin/env bash
# 05_sra_fetch_align_one.sh <ID>
set -euo pipefail
ID=${1:-}
if [[ ! $ID =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then echo "invalid sample ID: refusing to run" >&2; exit 2; fi
T=${THREADS:-12}; REF=/data/db/reference/goat_ARS1.fna
TGT=${TARGET:-8}; RAW_X=${RAW_X:-11}; G=2.92e9
FASTP=$(command -v fastp || echo /opt/conda/envs/amr_pipeline/bin/fastp)
PIGZ=$(command -v pigz || echo "gzip -1")
PREFETCH=/opt/conda/envs/sra_tools/bin/prefetch
FQDUMP=/opt/conda/envs/sra_tools/bin/fasterq-dump
BASE=/data/bbg_comparative; RUNS=$BASE/runs_panel72.tsv
W=$BASE/public_wgs/$ID; mkdir -p "$W"; cd "$W"
SRACACHE=$BASE/sra_cache; mkdir -p $SRACACHE
[ -s "$ID.8x.bam.bai" ] && { echo "$ID already done"; exit 0; }

TOT=$(awk -F'\t' -v id=$ID '$1==id{s+=$6}END{print s}' $RUNS)
FRAC=$(awk -v b=$TOT -v x=$RAW_X -v g=$G 'BEGIN{f=x*g/b; if(f>0.9)f=1; printf "%.4f",f}')
echo "[$(date +%T)] $ID total=$TOT bases depth=$(awk -v b=$TOT -v g=$G 'BEGIN{printf "%.1f",b/g}')x fraction=$FRAC"

awk -F'\t' -v id="$ID" '$1==id' "$RUNS" | while IFS=$'\t' read -r _ GRP S RUN LAY BC FQ; do
  [ -s $RUN.run.bam ] && continue

  if [[ ! $RUN =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then echo "invalid run accession in $RUNS: $RUN" >&2; exit 2; fi
  SRADIR=$SRACACHE/$RUN
  if [ ! -s $SRADIR/$RUN.sra ]; then
    echo "[$(date +%T)] $RUN: prefetch starting"
    $PREFETCH $RUN --max-size 200G -O $SRACACHE
  fi

  R1=$W/${RUN}_1.fastq; R2=$W/${RUN}_2.fastq
  if [ ! -s $R1 ] || [ ! -s $R2 ]; then
    TMPFQ=$BASE/tmp_fasterq/$RUN; mkdir -p $TMPFQ
    echo "[$(date +%T)] $RUN: fasterq-dump starting"
    $FQDUMP --split-files -e $T -t $TMPFQ -O $W $SRADIR/$RUN.sra
    rm -rf -- "$TMPFQ"
  fi
  rm -rf -- "$SRADIR"

  if [ "$FRAC" != "1.0000" ]; then
    n1=$(( $(wc -l < $R1) / 4 ))
    N=$(awk -v n=$n1 -v f=$FRAC 'BEGIN{printf "%d", n*f}')
    echo "[$(date +%T)] $RUN: keeping $N of $n1 pairs (frac=$FRAC)"
    head -n $((4*N)) $R1 | $PIGZ > ${RUN}_1.sub.fastq.gz
    head -n $((4*N)) $R2 | $PIGZ > ${RUN}_2.sub.fastq.gz
    rm -f $R1 $R2
    RR1=${RUN}_1.sub.fastq.gz; RR2=${RUN}_2.sub.fastq.gz
  else
    $PIGZ $R1 & $PIGZ $R2 & wait
    RR1=${RUN}_1.fastq.gz; RR2=${RUN}_2.fastq.gz
  fi

  $FASTP -i $RR1 -I $RR2 -o ${RUN}_R1_trimmed.fastq.gz -O ${RUN}_R2_trimmed.fastq.gz -j $RUN.fastp.json -h $RUN.fastp.html -w 5 -q 20 -l 50 --detect_adapter_for_pe --correction
  rm -f $RR1 $RR2
  /opt/conda/envs/variants/bin/bwa-mem2 mem -t $T -R "@RG\tID:$RUN\tSM:$ID\tLB:$ID\tPL:ILLUMINA" $REF ${RUN}_R1_trimmed.fastq.gz ${RUN}_R2_trimmed.fastq.gz | /opt/conda/envs/variants/bin/samtools sort -@4 -m 2G -T $W/tmp_$RUN -o $RUN.run.bam
  rm -f ${RUN}_R1_trimmed.fastq.gz ${RUN}_R2_trimmed.fastq.gz
done

n=$(ls *.run.bam | wc -l)
if [ $n -gt 1 ]; then /opt/conda/envs/variants/bin/samtools merge -f -@8 $ID.merged.bam *.run.bam; else mv *.run.bam $ID.merged.bam; fi
/opt/conda/envs/variants/share/picard-3.0.0-0/picard MarkDuplicates -Xmx16g I=$ID.merged.bam O=$ID.dedup.bam M=$ID.dup.txt REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT TMP_DIR=$W
/opt/conda/envs/variants/bin/samtools index -@8 $ID.dedup.bam
/opt/conda/envs/variants/bin/mosdepth -n -x -t 4 $ID $ID.dedup.bam
DP=$(awk '$1=="total"{print $4}' $ID.mosdepth.summary.txt)
F=$(awk -v d=$DP -v t=$TGT 'BEGIN{f=t/d; if(f>=1) print "1"; else printf "%.4f",f}')
if [ "$F" = 1 ]; then mv $ID.dedup.bam $ID.8x.bam; mv $ID.dedup.bam.bai $ID.8x.bam.bai
else /opt/conda/envs/variants/bin/samtools view -@8 -b -s $(echo "42+$F"|bc) $ID.dedup.bam -o $ID.8x.bam && /opt/conda/envs/variants/bin/samtools index $ID.8x.bam && rm $ID.dedup.bam*; fi
rm -f *.run.bam $ID.merged.bam
echo -e "$ID\t$DP\t$F\tprefix_frac=$FRAC" >> $BASE/depth_log.tsv
echo "[$(date +%T)] $ID finished: dedup depth=$DP downsample=$F"

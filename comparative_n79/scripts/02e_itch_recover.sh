#!/usr/bin/env bash
set -euo pipefail
ID=ITCH-SA-0002; RUN=ERR405775; N=164000000
BASE=/data/bbg_comparative; cd $BASE/public_wgs/$ID
ARIA=/opt/conda/envs/variants/bin/aria2c
URL1=https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR405/ERR405775/ERR405775_1.fastq.gz
MD5_1=19ab4c1dbed3156d5be4ec92414afe08
PIGZ=$(command -v pigz || echo "gzip -1")
log(){ echo "[$(date +%T)] $*"; }
[ -s $ID.8x.bam.bai ] && { log "$ID already done"; exit 0; }

if [ ! -s ${RUN}_1.sub.fastq.gz ] || [ ! -s ${RUN}_2.sub.fastq.gz ]; then
  [ -e ${RUN}_p1.gz ] && mv ${RUN}_p1.gz ${RUN}_p1.DAMAGED.gz || true
  if [ ! -s ${RUN}_1.fastq.gz ] || [ -e ${RUN}_1.fastq.gz.aria2 ]; then
    log "downloading full mate1 (md5-verified)"
    $ARIA -c -x16 -s16 -k1M --file-allocation=none --auto-file-renaming=false --console-log-level=warn \
      --summary-interval=600 --max-tries=20 --retry-wait=30 --checksum=md5=$MD5_1 -o ${RUN}_1.fastq.gz "$URL1"
  fi
  [ -e ${RUN}_1.fastq.gz.aria2 ] && { log "mate1 incomplete"; exit 1; }
  log "md5sum check"; echo "$MD5_1  ${RUN}_1.fastq.gz" | md5sum -c -
  log "building ${N}-pair subsets"
  ( (zcat ${RUN}_1.fastq.gz 2>/dev/null || true) | head -n $((4*N)) | $PIGZ > ${RUN}_1.sub.tmp.gz ) &
  ( (zcat ${RUN}_p2.gz 2>/dev/null || true)      | head -n $((4*N)) | $PIGZ > ${RUN}_2.sub.tmp.gz ) &
  wait
  verify() { zcat "$1" | awk -v want=$N '
    NR%4==1 { k=(NR+3)/4; if ($1 != "@ERR405775." k) { print "BAD header line " NR ": " $0; bad=1; exit 1 } }
    NR%4==2 { l=length($0) }
    NR%4==3 { if (substr($0,1,1)!="+") { print "BAD plus line " NR; bad=1; exit 1 } }
    NR%4==0 { if (length($0)!=l) { print "BAD seq/qual length at line " NR; bad=1; exit 1 } }
    END { if (bad) exit 1; if (NR!=4*want) { print "BAD count " NR/4; exit 1 } print "OK records=" NR/4 }'; }
  log "verifying both subsets"
  verify ${RUN}_1.sub.tmp.gz & P1=$!
  verify ${RUN}_2.sub.tmp.gz & P2=$!
  wait $P1 || { log "mate1 subset FAILED verification"; exit 1; }
  wait $P2 || { log "mate2 subset FAILED verification"; exit 1; }
  mv ${RUN}_1.sub.tmp.gz ${RUN}_1.sub.fastq.gz; mv ${RUN}_2.sub.tmp.gz ${RUN}_2.sub.fastq.gz
  log "subsets verified"
fi
log "starting alignment pipeline"
bash $BASE/02d_fetch_align_skiptrim.sh $ID
log "RECOVERY DONE for $ID"

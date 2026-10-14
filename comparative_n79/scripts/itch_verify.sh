#!/usr/bin/env bash
cd /data/bbg_comparative/public_wgs/ITCH-SA-0002
F=ERR405775_1.fastq.gz
( md5sum $F > /data/bbg_comparative/logs/itch_md5.txt 2>&1 ) &
( gzip -t $F > /data/bbg_comparative/logs/itch_gzt.txt 2>&1; echo "gzip_t_exit=$?" >> /data/bbg_comparative/logs/itch_gzt.txt ) &
wait
echo done > /data/bbg_comparative/logs/itch_verify_done.txt

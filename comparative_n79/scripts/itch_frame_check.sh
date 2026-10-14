#!/usr/bin/env bash
cd /data/bbg_comparative/public_wgs/ITCH-SA-0002
chk() { zcat "$1" 2>/dev/null | awk -v tag="$2" '
  NR%4==1 { k=(NR+3)/4; if ($1 != "@ERR405775." k) { print tag": FIRST HEADER BREAK at line "NR" (record "k"): "$0; exit } }
  NR%4==3 && substr($0,1,1)!="+" { print tag": non-plus line at "NR": "$0; exit }
  NR%50000000==1 { print tag": ok through record "k }
  END { print tag": scanned lines="NR }'; }
chk ERR405775_p1.gz p1 > /data/bbg_comparative/logs/itch_frame_p1.txt 2>&1 &
chk ERR405775_p2.gz p2 > /data/bbg_comparative/logs/itch_frame_p2.txt 2>&1 &
wait
echo done > /data/bbg_comparative/logs/itch_frame_done.txt

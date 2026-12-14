#!/bin/bash
cd "$(dirname "$0")"
while pgrep -f run_cal.sh > /dev/null; do sleep 30; done
cat ../results/cal_queue2.txt | xargs -P 2 -L 1 sh -c \
  'mkdir -p ../results/$0; [ -f ../results/$0/$1.json ] || { z=""; [ "$2" != "-" ] && z=$2; CALIB=1 FS_MIN=$3 NSTEP=$4 python3 candidate_audit.py ../results/$0 $1 $z > ../results/$0/$1.log 2>&1; }'
echo CAL2_DONE

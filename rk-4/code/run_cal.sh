#!/bin/bash
# Calibrated-error reruns: each line of results/cal_queue.txt is "dir source_id ztf|- fs_min nstep".
cd "$(dirname "$0")"
cat ../results/cal_queue.txt | xargs -P ${NPROC:-4} -L 1 sh -c \
  'mkdir -p ../results/$0; [ -f ../results/$0/$1.json ] || { z=""; [ "$2" != "-" ] && z=$2; CALIB=1 FS_MIN=$3 NSTEP=$4 python3 candidate_audit.py ../results/$0 $1 $z > ../results/$0/$1.log 2>&1; }'
echo CAL_DONE

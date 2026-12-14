#!/bin/bash
# Unblended-mode (FS_MIN = 0.5) candidate audits, after the main queue finishes.
while pgrep -f run_candidates.sh > /dev/null; do sleep 30; done
OUT=../results/candidates_fs05; mkdir -p $OUT
printf "%s\n" "$@" | xargs -P 3 -I{} sh -c 'x={}; sid=${x%%:*}; z=""; [ "$x" != "$sid" ] && z=${x#*:}; [ -f '$OUT'/$sid.json ] || FS_MIN=0.5 python3 candidate_audit.py '$OUT' $sid $z > '$OUT'/$sid.log 2>&1'

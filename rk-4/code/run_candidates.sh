#!/bin/bash
# Candidate audits, 3 at a time. Arguments are "source_id[:ztf_file]".
OUT=../results/candidates
mkdir -p $OUT
printf "%s\n" "$@" | xargs -P 3 -I{} sh -c 'x={}; sid=${x%%:*}; z=""; [ "$x" != "$sid" ] && z=${x#*:}; [ -f '$OUT'/$sid.json ] || python3 candidate_audit.py '$OUT' $sid $z > '$OUT'/$sid.log 2>&1'

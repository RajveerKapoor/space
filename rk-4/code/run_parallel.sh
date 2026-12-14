#!/bin/bash
# usage: run_parallel.sh NPROC OUTDIR [--mcmc] id1 id2 ...  -> one CSV per event in OUTDIR
N=$1; OUT=$2; shift 2
MC=""; if [ "$1" == "--mcmc" ]; then MC="--mcmc"; shift; fi
mkdir -p $OUT
printf "%s\n" "$@" | xargs -P $N -I{} sh -c "[ -f $OUT/{}.csv ] || python3 event_audit.py $MC $OUT/{} {} > $OUT/{}.log 2>&1"

#!/bin/bash
# S1-prime runner (PLAN.md "S1′"): converged re-runs of the S1 models, 2 at a time, 2 threads each.
# usage: run_s1p.sh queue.txt [parallel=2]   (lines: tag t_exp v_star n Z T_inner)
PY=/tmp/claude-0/s/917648213917/scratchpad/mamba/tenv/bin/python
CD=/home/user/space/rk-5/code/snii/conv_diag.py
OUT=/home/user/space/rk-5/results/snii/models_s1p
LIVE=/tmp/claude-0/s/917648213917/scratchpad/live_logs
mkdir -p $OUT $LIVE
one() {
  tag=$1; t=$2; v=$3; n=$4; Z=$5; Tin=$6
  f=$OUT/${tag}_${Tin}.npz
  [ -e "$f" ] && return 0
  # lock so that a second runner on the same queue skips models already started
  mkdir "$OUT/.lock_${tag}_${Tin}" 2>/dev/null || return 0
  $PY $CD $t $v $n $Z $Tin $f 5e5 31 2e6 1 2 > $LIVE/s1p_${tag}_${Tin}.log 2>&1
  cp $LIVE/s1p_${tag}_${Tin}.log $OUT/${tag}_${Tin}.log
}
export -f one; export PY CD OUT LIVE
grep -v '^#' "$1" | grep -v '^\s*$' | xargs -P ${2:-2} -L 1 bash -c 'one "$@"' _

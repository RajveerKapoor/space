#!/bin/bash
# Kill test C1 (PREREG section 3): 3 starts x {no ladder, ladder}, run two at a time (2 OpenMP threads each).
cd /home/user/space/rk-5/attacks/B
export OMP_NUM_THREADS=2
for s in pub low high; do
  python mfede_fit.py configs/C1_L0_$s.json > results/C1_L0_$s.out 2>&1 &
  python mfede_fit.py configs/C1_L1_$s.json > results/C1_L1_$s.out 2>&1 &
  wait
done
python summarize.py

#!/bin/bash
while [ -e /proc/9600 ]; do sleep 20; done
cd /home/user/space/rk-5/results/snii/models
[ -f cs_e1_A.npz ] && mv cs_e1_A.npz cs_e1_9880.npz && mv cs_e1_A.yml cs_e1_9880.yml && mv cs_e1_A.log cs_e1_9880.log
/tmp/claude-0/s/917648213917/scratchpad/mamba/tenv/bin/python /home/user/space/rk-5/code/snii/drive_killtest.py /home/user/space/rk-5/results/snii/jobs_s1_cs.txt /home/user/space/rk-5/results/snii/models

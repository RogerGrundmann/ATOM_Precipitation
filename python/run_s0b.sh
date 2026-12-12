#!/bin/bash
# 2026-12-12 Stage 0b: s0_deep NaN'd at iter 19 -- HYD_A_H_BIHARM 1e19 (sized on the 200 m grid, 0.083 s/iter)
# gives a 2dx e-folding of 0.06 iterations at 2.5 s/iter. Arm: same as s0_deep with HYD_A_H_BIHARM=3.3e17
# (1e19 / 30, the L_hyd ratio = same damping per iteration as shallow). cli/hyd_s0, 300 from scratch, 8 threads.
# PRE-REGISTERED: passes iter 19; exit 0, zero NaN, max|u| bounded, no seam extremum at k=0/1.
set -u; cd "$(dirname "$0")"; rm -f S0B_DONE
echo "start $(date +%H:%M)  hyd_s0 $(md5sum < ../cli/hyd_s0 | cut -c1-8)"
env OMP_NUM_THREADS=8 HYD_A_H_BIHARM=3.3e17 ../cli/hyd_s0 config_s0_deepb.xml > s0_deepb.log 2>&1
echo "s0_deepb exit $?  NaN $(grep -c 'NaN/Inf DETECTED' s0_deepb.log)  $(date +%H:%M)"; touch S0B_DONE

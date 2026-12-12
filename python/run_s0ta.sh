#!/bin/bash
# 2026-12-12 Stage 0c: attribute the deep-mode warming (s0_deepb: +1.9 K mean ocean T over 300 iters).
# HYD_T_ATTRIB=1 (new, print-only), deep mode, HYD_A_H_BIHARM=3.3e17, cli/hyd_ta, 50 from scratch, 16 threads.
set -u; cd "$(dirname "$0")"
env OMP_NUM_THREADS=16 HYD_A_H_BIHARM=3.3e17 HYD_T_ATTRIB=1 ../cli/hyd_ta config_s0_ta.xml > s0_ta.log 2>&1
echo "s0_ta exit $?  NaN $(grep -c 'NaN/Inf DETECTED' s0_ta.log)"

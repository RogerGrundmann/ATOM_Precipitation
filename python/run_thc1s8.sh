#!/bin/bash
# 2026-12-12 the user's conveyor-belt currents SMOOTHED: as thc_1 (run_thc3.sh: deep, HYD_THC_IC=1, BIHARM 3.3e17,
# DAMP_T_MASS=1, DAMP_T_VERT_STRENGTH=0.0333, T_ATTRIB=1, 300 from scratch, checkpoint 50, all restarts kept) plus
# HYD_THC_IC_SMOOTH=8. cli/hyd_thc1s8 (-O2, working tree with the smoothing knob), 24 threads. Compare with thc_1.
set -u; cd "$(dirname "$0")"
until [ -e THC3_DONE ]; do sleep 20; done
echo "start $(date +%H:%M)  hyd_thc1s8 $(md5sum < ../cli/hyd_thc1s8 | cut -c1-8)"
env OMP_NUM_THREADS=20 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 \
    HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 ../cli/hyd_thc1s8 config_thc_1s8.xml > thc_1s8.log 2>&1
echo "thc_1s8 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_1s8.log)  $(date +%H:%M)"

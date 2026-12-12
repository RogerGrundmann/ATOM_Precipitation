#!/bin/bash
# 2026-12-12 first deep runs with the user's conveyor-belt currents (HYD_THC_IC, restored ThermoHalineConveyorBelt.h,
# v/w only, depth-mapped). Deep setup from today: HYD_A_H_BIHARM=3.3e17, HYD_DAMP_T_MASS=1,
# HYD_DAMP_T_VERT_STRENGTH=0.0333, HYD_T_ATTRIB=1. cli/hyd_thc3 (= cli/hyd_tas, 7ac5fcd source, -O2),
# 300 from scratch, 8 threads each, three arms concurrent, checkpoint 50, every restart kept (HYD_RESTART_KEEP=all).
#   thc_0 HYD_THC_IC=0 (control)   thc_1 =1 all depths (main arm)   thc_2 =2 below 200 m only
# Report: stability (exit, NaN, max|u|), current speed by depth over the run, the +0.06 K warming.
set -u; cd "$(dirname "$0")"; rm -f THC3_DONE
echo "start $(date +%H:%M)  hyd_thc3 $(md5sum < ../cli/hyd_thc3 | cut -c1-8)"
for m in 0 1 2; do
  ( env OMP_NUM_THREADS=8 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 \
        HYD_DAMP_T_VERT_STRENGTH=0.0333 HYD_THC_IC=$m ../cli/hyd_thc3 config_thc_$m.xml > thc_$m.log 2>&1
    echo "thc_$m exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_$m.log)  $(date +%H:%M)" ) &
done
wait; touch THC3_DONE

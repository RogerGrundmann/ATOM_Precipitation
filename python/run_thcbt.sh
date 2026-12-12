#!/bin/bash
# 2026-12-12 as thc_1s8ps (deep, THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0, BIHARM 3.3e17,
# DAMP_T_MASS=1, DAMP_T_VERT_STRENGTH=1/30, 300 from scratch, checkpoint 50, all restarts kept) plus HYD_THC_BT=1
# (the conveyor column mean added to the barotropic split's target) and HYD_KE_ATTRIB=1. cli/hyd_bt300, 18 threads.
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s); "holds" = KE levels off after the 120-iteration
# ramp, and the 3-6 km band loses clearly less than thc_1s8ps's 41 % between iterations 50 and 300.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_bt300 $(md5sum < ../cli/hyd_bt300 | cut -c1-8)"
env OMP_NUM_THREADS=18 HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 \
    ../cli/hyd_bt300 config_thc_bt.xml > thc_bt.log 2>&1
echo "thc_bt exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_bt.log)  $(date +%H:%M:%S)"

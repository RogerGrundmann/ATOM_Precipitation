#!/bin/bash
# 2026-12-12 the user's conveyor currents with a THERMAL-WIND temperature anomaly (HYD_THC_TW=1): as thc_1s8ps
# (deep, HYD_THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0, BIHARM 3.3e17, DAMP_T_MASS=1,
# DAMP_T_VERT_STRENGTH=1/30, T_ATTRIB=1, 300 from scratch, checkpoint 50, all restarts kept). cli/hyd_tw300, 18 threads.
# Setup print (smoke): balance 60 % of the Coriolis target (SOR stopped at 6000 sweeps), rms T' 4-7 K, max 158 K before
# the limiters; after 2 iterations |T'| median 1.1 K, p99 15.7 K, 724 cells >= 30 C.
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s); "balance holds the conveyor" = 3-6 km band loses
# clearly less than thc_1s8ps's 41 % between iterations 50 and 300.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_tw300 $(md5sum < ../cli/hyd_tw300 | cut -c1-8)"
env OMP_NUM_THREADS=18 HYD_RESTART_KEEP=all HYD_T_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_TW=1 \
    ../cli/hyd_tw300 config_thc_tw.xml > thc_tw.log 2>&1
echo "thc_tw exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_tw.log)  $(date +%H:%M:%S)"

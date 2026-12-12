#!/bin/bash
# 2026-12-12 HYD_KE_ATTRIB on the thc_1s8ps configuration (deep, THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1,
# BAROCLINIC_PGF=1.0, BIHARM 3.3e17, DAMP_T_MASS=1, DAMP_T_VERT_STRENGTH=1/30), 50 from scratch, checkpoint 25.
# HYD_THC_BT=1: the conveyor column mean added to the split target. Compare with ka50.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_bt $(md5sum < ../cli/hyd_bt | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_KE_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 \
    ../cli/hyd_bt config_bt50.xml > bt50.log 2>&1
echo "bt50 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' bt50.log)  $(date +%H:%M:%S)"

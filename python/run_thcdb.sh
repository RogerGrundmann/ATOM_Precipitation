#!/bin/bash
# 2026-12-13 THC-DEEP-PLACE: as thc_bt (deep, THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0,
# BIHARM 3.3e17, DAMP_T_MASS=1, DAMP_T_VERT_STRENGTH=1/30, HYD_THC_BT=1, 300 from scratch, checkpoint 50, all
# restarts kept) plus HYD_THC_IC_DEEP_BOTTOM=1 (IC_DeepWater in the 1500 m above the LOCAL seafloor).
# cli/hyd_db300 = -O2 build of 21cbf41 + the uncommitted switch, 16 threads (a byte check runs beside it).
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s); the switch reports ~34 600 shifted columns;
# near-seafloor flow appears in the ridge box 40-58N 38-26W along the deep-water branch (southward v) where thc_bt
# has none from IC_DeepWater, and it survives to iteration 300 at a fraction comparable to thc_bt's 3-6 km band
# (4.46 -> 4.08 cm/s). Compared against thc_bt at iterations 50 and 300 (thcprofile.py + the draft's seafloor layer).
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_db300 $(md5sum < ../cli/hyd_db300 | cut -c1-8)"
env OMP_NUM_THREADS=16 HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 \
    HYD_THC_IC_DEEP_BOTTOM=1 ../cli/hyd_db300 config_thc_db.xml > thc_db.log 2>&1
echo "thc_db exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_db.log)  $(date +%H:%M:%S)"

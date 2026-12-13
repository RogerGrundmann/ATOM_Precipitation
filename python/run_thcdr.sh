#!/bin/bash
# 2026-12-13 THC-DEEP-PLACE: as thc_db (deep, THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0,
# BIHARM 3.3e17, DAMP_T_MASS=1, VERT_STRENGTH=1/30, THC_BT=1, DEEP_BOTTOM=1, polar filter at 30 deg as shipped,
# 300 from scratch, checkpoint 50, all restarts kept) plus HYD_THC_IC_DEEP_RETURN=1 (user: return flow), with
# HYD_KE_ATTRIB=1 and the box 32,50,322,332,1500. cli/hyd_dr (-O2, working tree), 16 threads.
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s, no surface extremum above ~1 m/s -- thc_pf60 blew up
# with exit 0 and NaN 0); the box's project_velocity row much smaller than thc_kb's -1.99 cm/s at 50; box mean at
# 300 clearly above thc_db's 0.17 cm/s (aim: > 1 cm/s).
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_dr $(md5sum < ../cli/hyd_dr | cut -c1-8)"
env OMP_NUM_THREADS=16 HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_KE_ATTRIB_BOX=32,50,322,332,1500 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 \
    HYD_THC_IC_DEEP_BOTTOM=1 HYD_THC_IC_DEEP_RETURN=1 ../cli/hyd_dr config_thc_dr.xml > thc_dr.log 2>&1
echo "thc_dr exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_dr.log)  0-200 m rms cm/s per checkpoint: $(python3 thcprofile.py thc_dr | awk 'NR>2{printf "%s ", $2}')  $(date +%H:%M:%S)"

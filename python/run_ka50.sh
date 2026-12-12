#!/bin/bash
# 2026-12-12 HYD_KE_ATTRIB on the thc_1s8ps configuration (deep, THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1,
# BAROCLINIC_PGF=1.0, BIHARM 3.3e17, DAMP_T_MASS=1, DAMP_T_VERT_STRENGTH=1/30), 50 from scratch, checkpoint 25.
# Question: which loop stage removes the deep conveyor's kinetic energy (thc_1s8ps: 3-6 km rms speed -41 % over 50-300).
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_ka $(md5sum < ../cli/hyd_ka | cut -c1-8)"
env OMP_NUM_THREADS=12 HYD_KE_ATTRIB=1 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 \
    ../cli/hyd_ka config_ka50.xml > ka50.log 2>&1
echo "ka50 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' ka50.log)  $(date +%H:%M:%S)"

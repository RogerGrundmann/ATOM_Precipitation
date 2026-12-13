#!/bin/bash
# 2026-12-13 THC-DEEP-PLACE: as thc_db (deep, THC_IC=1 SMOOTH=8 SALT=0.3, PHYDRO_SALT=1, BAROCLINIC_PGF=1.0,
# BIHARM 3.3e17, DAMP_T_MASS=1, VERT_STRENGTH=1/30, THC_BT=1, DEEP_BOTTOM=1, 300 from scratch, checkpoint 50, all
# restarts kept) plus HYD_POLAR_FILTER_LAT=60 (user), with HYD_KE_ATTRIB=1 and the box 32,50,322,332,1500.
# cli/hyd_pf60 (-O2, working tree), 16 threads.
# PRE-REGISTERED: stable (exit 0, no NaN, radial max < 10 mm/s, no polar extremum growing -- the filter was installed
# for a North Pole blow-up at ~1500 iterations of the SHALLOW ocean, which 300 deep iterations cannot clear);
# the box's polar-filter row ~0 (thc_kb: -1.38 cm/s in 50); box mean at 300 clearly above thc_db's 0.17 cm/s;
# below 3 km 300/50 better than thc_db's 3.50/4.01.
set -u; cd "$(dirname "$0")"
echo "start $(date +%H:%M:%S)  hyd_pf60 $(md5sum < ../cli/hyd_pf60 | cut -c1-8)"
env OMP_NUM_THREADS=16 HYD_RESTART_KEEP=all HYD_KE_ATTRIB=1 HYD_KE_ATTRIB_BOX=32,50,322,332,1500 HYD_A_H_BIHARM=3.3e17 HYD_DAMP_T_MASS=1 HYD_DAMP_T_VERT_STRENGTH=0.0333 \
    HYD_PHYDRO_SALT=1 HYD_BAROCLINIC_PGF=1.0 HYD_THC_IC=1 HYD_THC_IC_SMOOTH=8 HYD_THC_IC_SALT=0.3 HYD_THC_BT=1 \
    HYD_THC_IC_DEEP_BOTTOM=1 HYD_POLAR_FILTER_LAT=60 ../cli/hyd_pf60 config_thc_pf60.xml > thc_pf60.log 2>&1
echo "thc_pf60 exit $?  NaN $(grep -c 'NaN/Inf DETECTED' thc_pf60.log)  $(date +%H:%M:%S)"
